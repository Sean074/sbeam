"""Cards of the dynamic aeroelastic response, SOL 146 (#16).

Layouts are MSC's (MSC Nastran 2024.1 Quick Reference Guide; printed pages are given
with each card).  Design note: ``docs/25_notes/dynamic_gust_sol146.md``.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from sbeam.types import FloatArray


@dataclass
class Gust:
    """GUST (QRG p. 1917): a gust that varies along the stream only.

    The gust angle at a point x is ``WG·T(t − (x − X0)/V)`` (remark 2), along +z of the
    aerodynamic coordinate system.
    """
    sid: int
    dload: int        # SID of the TLOAD1 or RLOAD1 that gives the time or frequency dependence
    wg: float         # gust velocity over flight speed
    x0: float         # streamwise station of the gust reference point, aerodynamic system
    v: float          # flight speed; must equal AERO VELOCITY (remark 5)


@dataclass
class Tload1:
    """TLOAD1 (QRG p. 2942): the time function of a discrete gust, ``F(t)`` of TABLED1 TID."""
    sid: int
    exciteid: int     # DAREA set; its scale factors are zero (case control DLOAD remark 3)
    tid: int


@dataclass
class Rload1:
    """RLOAD1 (QRG p. 2698): the frequency function ``C(f) + i·D(f)`` of a harmonic gust.

    Each part is a TABLED1 ID or a constant; a blank part is zero (remark 2).
    """
    sid: int
    exciteid: int
    tc: int | None = None
    rc: float = 0.0
    td: int | None = None
    rd: float = 0.0


@dataclass
class Darea:
    """DAREA (QRG p. 1554): the load set TLOAD1/RLOAD1 must name.

    With a gust the selected dynamic load is one "with zero load" (QRG, case control
    DLOAD, remark 3): every scale factor is zero, and the parser refuses any other value.
    """
    sid: int
    points: list[tuple[int, int]] = field(default_factory=list)   # (grid, component)


@dataclass
class Freq1:
    """FREQ1 (QRG p. 1843): ``f_i = F1 + DF·(i − 1)``, i = 1 … NDF + 1 (remark 3)."""
    sid: int
    f1: float
    df: float
    ndf: int = 1

    def frequencies(self) -> FloatArray:
        return self.f1 + self.df * np.arange(self.ndf + 1)


@dataclass
class Tstep:
    """TSTEP (QRG p. 2965): output times of the Fourier method (remark 4).

    Each row is N steps of DT, every NO-th kept; the times start at t = 0.
    """
    sid: int
    rows: list[tuple[int, float, int]] = field(default_factory=list)   # (N, DT, NO)

    def times(self) -> FloatArray:
        out = [0.0]
        t = 0.0
        for n, dt, no in self.rows:
            for i in range(1, n + 1):
                t += dt
                if i % no == 0:
                    out.append(t)
        return np.array(out)

    def end_time(self) -> float:
        return float(sum(n * dt for n, dt, _ in self.rows))


def _interp_linear(xs: list[float], ys: list[float], x: float) -> float:
    """Linear inside the table, and outside it along the first or last segment."""
    if len(xs) == 1:
        return ys[0]
    i = int(np.searchsorted(xs, x, side="right")) - 1
    i = min(max(i, 0), len(xs) - 2)
    t = (x - xs[i]) / (xs[i + 1] - xs[i])
    return ys[i] + t * (ys[i + 1] - ys[i])


@dataclass
class Tabdmp1:
    """TABDMP1 (QRG p. 2855–2857): modal damping against natural frequency.

    ``g = g_T(f)``, linear inside the table and extrapolated linearly outside it from the
    two end points (remark 7).  TYPE gives the unit: G (structural damping coefficient),
    CRIT (fraction of critical, C/C₀ = g/2) or Q (amplification, Q = 1/g) (remark 10).
    """
    tid: int
    dtype: str = "G"
    fs: list[float] = field(default_factory=list)
    gs: list[float] = field(default_factory=list)

    def g(self, f_hz: float) -> float:
        """Structural damping coefficient g at natural frequency ``f_hz``."""
        v = _interp_linear(self.fs, self.gs, f_hz)
        if self.dtype == "CRIT":
            return 2.0 * v
        if self.dtype == "Q":
            if v == 0.0:
                raise ValueError(f"TABDMP1 {self.tid}: Q = 0 at {f_hz:g} Hz; g = 1/Q is "
                                 "not defined")
            return 1.0 / v
        return v

    def extrapolated(self, f_hz: float) -> bool:
        return f_hz < min(self.fs) or f_hz > max(self.fs)


@dataclass
class Randps:
    """RANDPS (QRG p. 2655): ``S_jk(F) = (X + iY)·G(F)``; sbeam reads J = K, Y = 0."""
    sid: int
    j: int
    k: int
    x: float
    tid: int | None = None      # TABRNDG or TABRND1; blank means G(F) = 1 (remark 3)


#: TABRNDG TYPE → (p, k) (QRG p. 2894, remark 2)
_GUST_PSD = {1: (1.0 / 3.0, 1.339), 2: (0.5, 1.0)}


@dataclass
class Tabrndg:
    """TABRNDG (QRG p. 2894): von Kármán (TYPE 1) or Dryden (TYPE 2) gust spectrum.

    Remark 2, with ω = 2πf and τ = L/U:

        S(ω) = 2·WG²·τ · [1 + 2(p + 1)k²τ²ω²] / [1 + k²τ²ω²]^(p + 3/2)

    in velocity squared per unit frequency f.  Its integral over f from 0 to ∞ is WG².
    """
    tid: int
    ptype: int
    l_over_u: float
    wg: float

    def psd(self, f_hz: FloatArray) -> FloatArray:
        p, k = _GUST_PSD[self.ptype]
        a = (k * self.l_over_u * 2.0 * math.pi * np.asarray(f_hz, dtype=float)) ** 2
        return np.asarray(2.0 * self.wg ** 2 * self.l_over_u * (1.0 + 2.0 * (p + 1.0) * a)
                          / (1.0 + a) ** (p + 1.5))


@dataclass
class Tabrnd1:
    """TABRND1 (QRG p. 2891–2893): a spectrum as a table of frequency.

    Linear or logarithmic on either axis (remark 9); outside the table it carries on
    along the first or last segment (remark 6).
    """
    tid: int
    xaxis: str = "LINEAR"
    yaxis: str = "LINEAR"
    fs: list[float] = field(default_factory=list)
    gs: list[float] = field(default_factory=list)

    def psd(self, f_hz: FloatArray) -> FloatArray:
        fs = np.array(self.fs)
        gs = np.array(self.gs)
        x = np.log(fs) if self.xaxis == "LOG" else fs
        y = np.log(gs) if self.yaxis == "LOG" else gs
        out = np.empty(len(np.atleast_1d(f_hz)))
        for n, f in enumerate(np.atleast_1d(np.asarray(f_hz, dtype=float))):
            if self.xaxis == "LOG" and f <= 0.0:
                raise ValueError(f"TABRND1 {self.tid}: XAXIS = LOG has no value at "
                                 f"f = {f:g}")
            v = _interp_linear(list(x), list(y), math.log(f) if self.xaxis == "LOG" else f)
            out[n] = math.exp(v) if self.yaxis == "LOG" else v
        if np.any(out < 0.0):
            raise ValueError(f"TABRND1 {self.tid}: the spectrum is negative at "
                             f"f = {np.atleast_1d(f_hz)[int(np.argmin(out))]:g}; an auto "
                             "spectrum must be >= 0 (QRG p. 2892, remark 7)")
        return out
