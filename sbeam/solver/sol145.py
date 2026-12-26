"""SOL 145: flutter by the PK method (#149).

Design note: ``docs/25_notes/flutter_sol145_pk.md``.  Theory: ``docs/20_theory/
07_flutter_pk.md``.  Source: MSC Nastran Aeroelastic Analysis User's Guide
([MSC-AAUG-2021-3]), "The PK-Methods of Flutter Solution", p. 78 to 81.

The equation, on the subcase's normal modes (Eq. 2-172 p. 78), all terms real::

    [M p² + (B − ¼ρc̄V·Qᴵ/k) p + (K − ½ρV²·Qᴿ)] u = 0,      k = (c̄/2V)·Im p   (Eq. 2-173)

solved as the eigenvalues of the real matrix of Eq. 2-175 p. 79.  The real roots are those
of k = 0; each oscillatory root is iterated until the k its aerodynamics were taken at is
the k of the root (Eq. 2-177 to 2-182 p. 80 and 81).

Where sbeam differs from MSC (deviation register):

* Q is the doublet lattice at each iterated k; MSC interpolates over the MKAERO1 table
  (Eq. 2-158 to 2-161 p. 74).  ``pk_roots`` takes the aerodynamics as a function, so a
  test can give it MSC's interpolation of MSC's own matrices.
* every root is listed, the stable real roots included, and a table of crossings follows
  the summary.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field
from typing import Callable, Optional

import numpy as np

from sbeam.aero.aero_model import AeroModel
from sbeam.aero.unsteady import pressure_operator
from sbeam.assembly.load_vector import build_grid_index
from sbeam.model.bulk_data import BulkData
from sbeam.parser.case_control import CaseControl, SubcaseControl
from sbeam.solver.gaf import warn_k_limit
from sbeam.solver.sol103 import run_sol103
from sbeam.solver.sol144_util import AeroCache
from sbeam.solver.sol146 import modal_damping, rigid_modes
from sbeam.types import ComplexArray, FloatArray

#: Qᴵ/k at k = 0 is taken at this reduced frequency (the k of ``rfa.SLOPE_K``): the
#: imaginary part is linear in k there to seven figures on a lifting surface
K_SLOPE = 1.0e-3
#: A root with |p|·c̄/2V below this is a rigid-body root at zero: it is counted, not
#: listed.  A lattice with no in-plane force does not resolve a motion this slow
ZERO_ROOT = 1.0e-4
#: |Im p| ≤ this × |p|: the root is real
REAL_ROOT = 1.0e-8
#: Damping below this in magnitude is not a sign: a mode the air does not load
NEUTRAL_G = 1.0e-9
#: Iterations of one oscillatory root before the run is stopped; from half of them on,
#: the new estimate is averaged with the last
MAX_ITER = 50

#: ``Q(k)`` in the form the equation uses: real part Qᴿ(k), imaginary part Qᴵ(k)/k,
#: defined at k = 0
QForm = Callable[[float], ComplexArray]


@dataclass
class FlutterRoot:
    """One root at one speed, as a row of MSC's flutter summary."""
    kfreq: float            # k = ω·c̄/2V; 0 for a real root
    velocity: float
    damping: float          # g = 2·Re p/Im p; a real root: p·c̄/(ln 2·V)
    frequency: float        # Hz; 0 for a real root
    eigenvalue: complex     # p, rad/s
    branch: int = -1        # the curve this root belongs to (continuity over speed)

    @property
    def is_real(self) -> bool:
        return self.eigenvalue.imag == 0.0


@dataclass
class FlutterCrossing:
    """A speed at which a root's damping changes sign, between two listed speeds."""
    kind: str               # FLUTTER (oscillatory) or DIVERGENCE (real root)
    direction: str          # ONSET (stable below, unstable above) or END
    velocity: float
    frequency: float        # Hz at the crossing; 0 for divergence
    v_below: float
    v_above: float
    branch: int


@dataclass
class FlutterCurve:
    """Every root at every speed of one (density ratio, Mach) of the looping."""
    mach: float
    density_ratio: float
    density: float
    velocities: list[float]
    roots: list[list[FlutterRoot]]          # per speed, in summary order
    n_zero: list[int]                       # rigid-body roots at zero, per speed
    crossings: list[FlutterCrossing] = field(default_factory=list)
    #: (branch, speed) of each curve whose first listed root is already unstable
    born_unstable: list[tuple[int, float]] = field(default_factory=list)
    #: (speed, roots found − 2·modes) where the two differ: the real roots are those of
    #: k = 0 and each oscillatory root is at its own k, so a pair that is real with one
    #: set of aerodynamics and oscillatory with the other is counted twice or not at all
    miscount: list[tuple[float, int]] = field(default_factory=list)

    def point(self, n: int) -> list[FlutterRoot]:
        """POINT ``n`` (from 1) of the summary: the n-th root at each speed that has one."""
        return [r[n - 1] for r in self.roots if len(r) >= n]

    @property
    def n_points(self) -> int:
        return max((len(r) for r in self.roots), default=0)

    def branch(self, b: int) -> list[FlutterRoot]:
        return [x for r in self.roots for x in r if x.branch == b]

    @property
    def n_branches(self) -> int:
        return 1 + max((x.branch for r in self.roots for x in r), default=-1)


@dataclass
class Sol145Result:
    subcase_id: int
    flutter_sid: int
    method: str
    refc: float
    rhoref: float
    vref: float
    eps: float
    nvalue: Optional[int]
    mode_freqs: FloatArray
    damping_g: FloatArray
    n_rigid: int
    curves: list[FlutterCurve]
    notes: list[str] = field(default_factory=list)


# ---------------------------------------------------------------------------
# The request, checked before any solve
# ---------------------------------------------------------------------------

def subcase_faults(sc: SubcaseControl, bulk: BulkData) -> list[str]:
    """Every fault of one SOL 145 subcase against the bulk data, in words."""
    tag = f"Subcase {sc.subcase_id}"
    out: list[str] = []
    for name, value in (("METHOD", sc.method_sid), ("FMETHOD", sc.fmethod_sid)):
        if value is None:
            out.append(f"{tag}: no {name} selected; a SOL 145 subcase needs METHOD and "
                       "FMETHOD.")
    for name, value in (("LOAD", sc.load_sid), ("TRIM", sc.trim_sid),
                        ("DIVERG", sc.diverg_sid), ("MANVR", sc.mloads_sid),
                        ("GUSTLF", sc.gustlf_sid), (sc.mass_card, sc.massset_sid),
                        ("MODEXP", sc.modexp_set), ("GUST", sc.gust_sid),
                        ("DLOAD", sc.dload_sid), ("FREQUENCY", sc.freq_sid),
                        ("TSTEP", sc.tstep_sid), ("RANDOM", sc.random_sid)):
        if value is not None:
            out.append(f"{tag}: {name} = {value} is not acted on in SOL 145.")
    if bulk.aero is None:
        out.append("SOL 145 needs an AERO card (REFC, RHOREF).")
    if not bulk.caero1s:
        out.append("SOL 145 needs aerodynamic panels (CAERO1).")
    strips = sorted(c.eid for c in bulk.caero1s.values() if c.pid in bulk.pstrips)
    if strips:
        out.append(f"CAERO1 {strips[0]} is a PSTRIP strip body: sbeam has no unsteady "
                   "aerodynamics for strip panels, so SOL 145 cannot run this model.")
    if bulk.supports:
        out.append("SUPORT is not acted on in SOL 145: the rigid-body modes are those the "
                   "SPC set leaves free. Remove the card.")
    if sc.method_sid is not None and sc.method_sid not in bulk.eigrls:
        out.append(f"{tag}: METHOD = {sc.method_sid} names no EIGRL.")
    if sc.sdamp_sid is not None and sc.sdamp_sid not in bulk.tabdmp1s:
        out.append(f"{tag}: SDAMPING = {sc.sdamp_sid} names no TABDMP1.")
    if sc.fmethod_sid is None:
        return out
    card = bulk.flutters.get(sc.fmethod_sid)
    if card is None:
        out.append(f"{tag}: FMETHOD = {sc.fmethod_sid} names no FLUTTER card.")
        return out
    for name, sid, low, strict in (("DENS", card.dens, 0.0, True),
                                   ("MACH", card.mach, 0.0, False),
                                   ("VEL", card.vel, 0.0, True)):
        flfact = bulk.flfacts.get(sid)
        if flfact is None:
            out.append(f"FLUTTER {card.sid}: {name} = {sid} names no FLFACT.")
            continue
        for value in flfact.factors:
            if name == "VEL" and value < 0.0:
                out.append(f"FLFACT {sid}: the velocity {value:g} is negative, which asks "
                           "MSC for the flutter eigenvector at that speed (QRG p. 1818, "
                           "remark 5); sbeam writes none. Give the speed as positive.")
            elif value < low or (strict and value == low):
                out.append(f"FLFACT {sid}: {value:g} is not a valid "
                           f"{'density ratio' if name == 'DENS' else name.lower()} of "
                           f"FLUTTER {card.sid} (it must be "
                           f"{'> 0' if strict else '>= 0'}).")
            elif name == "MACH" and value >= 1.0:
                out.append(f"FLFACT {sid}: Mach {value:g} is not subsonic; sbeam's "
                           "doublet lattice is subsonic.")
        if len(set(flfact.factors)) != len(flfact.factors):
            out.append(f"FLFACT {sid}: a value is given twice; each combination of "
                       "density ratio, Mach and velocity is solved once.")
    return out


def case_faults(cc: CaseControl, bulk: BulkData) -> list[str]:
    """Faults of a SOL 145 deck, every subcase (``precheck.check_case_control``)."""
    out: list[str] = []
    for sc in cc.subcases:
        for fault in subcase_faults(sc, bulk):
            if fault not in out:
                out.append(fault)
    return out


# ---------------------------------------------------------------------------
# The PK solution at one speed
# ---------------------------------------------------------------------------

def _oscillatory(ev: ComplexArray, scale: float) -> ComplexArray:
    """The roots with Im p > 0, in order of frequency."""
    keep = (ev.imag > REAL_ROOT * np.abs(ev)) & (np.abs(ev) >= ZERO_ROOT * scale)
    osc = ev[keep]
    return osc[np.argsort(osc.imag)]


def pk_roots(mass: FloatArray, damp: FloatArray, stiff: FloatArray, q_form: QForm,
             refc: float, rho: float, velocity: float, eps: float = 1.0e-3,
             ) -> tuple[list[FlutterRoot], int]:
    """The roots of Eq. 2-172 at one density and speed, and the count of roots at zero.

    ``mass``, ``damp``, ``stiff`` are the modal matrices (n × n); ``q_form(k)`` returns
    Qᴿ(k) + i·Qᴵ(k)/k.  Real roots come from the k = 0 solution; each oscillatory root is
    iterated on k, the s-th in order of frequency taking its first estimate from the
    solution that converged the one below it (Eq. 2-178, 2-181 p. 80) and accepted when
    ``|k − k_est| < eps`` (``eps·k_est`` at k_est ≥ 1; Eq. 2-179, 2-182).

    The roots are returned real ones first, each group ascending (the order of MSC's
    summary).  Where the count of oscillatory roots changes between two estimates of k,
    the root nearest in frequency to the estimate is followed, and the next root sought
    is the one above it in that solution.

    Raises:
        ValueError: an oscillatory root that has not converged in ``MAX_ITER`` solutions.
    """
    n = mass.shape[0]
    m_inv = np.linalg.inv(mass)
    qdyn = 0.5 * rho * velocity ** 2
    scale = 2.0 * velocity / refc
    top = np.hstack([np.zeros((n, n)), np.eye(n)])

    def solve(k: float) -> ComplexArray:
        q = q_form(k)
        # Eq. 2-175 p. 79
        a = np.vstack([top, np.hstack([
            -m_inv @ (stiff - qdyn * q.real),
            -m_inv @ (damp - 0.25 * rho * refc * velocity * q.imag)])])
        return np.asarray(np.linalg.eigvals(a), dtype=np.complex128)

    ev0 = solve(0.0)
    zero = np.abs(ev0) < ZERO_ROOT * scale
    real = ~zero & (np.abs(ev0.imag) <= REAL_ROOT * np.abs(ev0))
    roots = [FlutterRoot(kfreq=0.0, velocity=velocity,
                         # Eq. 2-176 p. 79, in the form MSC's summary prints it
                         damping=float(p) * refc / (math.log(2.0) * velocity),
                         frequency=0.0, eigenvalue=complex(float(p), 0.0))
             for p in np.sort(ev0[real].real)]

    last = _oscillatory(ev0, scale)
    found: list[complex] = []
    idx = 0                    # place, in order of frequency, of the root being sought
    while idx < len(last):
        count = len(last)
        omega = float(last[idx].imag)
        k = omega / scale
        cand: Optional[complex] = None
        for it in range(MAX_ITER):
            osc = _oscillatory(solve(k), scale)
            if len(osc) == 0:
                # rule 9: the root exists at k = 0 and the fixed-point iteration has
                # lost it; returning the roots found so far would drop it and every
                # root above it without a word
                raise ValueError(
                    f"PK method: the oscillatory root near {omega / (2.0 * math.pi):.6g} "
                    f"Hz at V = {velocity:g} is lost: with the aerodynamics of its own "
                    f"reduced frequency (k = {k:.6g}) the equation has no oscillatory "
                    "root, so the iteration of [MSC-AAUG-2021-3] Eq. 2-177 cannot "
                    "continue; remove the speed from the FLFACT or change the modes")
            if len(osc) != count:
                # a root has become real, or two real roots an oscillation, at this
                # estimate of k: follow the root nearest in frequency
                idx = int(np.argmin(np.abs(osc.imag - omega)))
                count = len(osc)
            cand = complex(osc[idx])
            omega = cand.imag
            k_new = omega / scale
            last = osc
            if abs(k_new - k) < eps * max(1.0, k):
                break
            k = k_new if it < MAX_ITER // 2 else 0.5 * (k + k_new)
        else:
            raise ValueError(
                f"PK method: the oscillatory root near {omega / (2.0 * math.pi):.6g} Hz "
                f"has not converged at V = {velocity:g} after {MAX_ITER} solutions (last "
                f"k = {k:.6g}); change the speed list or EPS")
        assert cand is not None
        found.append(cand)
        idx += 1               # Eq. 2-181: the next root up, in the converged solution
    found.sort(key=lambda p: p.imag)
    for p in found:
        roots.append(FlutterRoot(kfreq=p.imag / scale, velocity=velocity,
                                 damping=2.0 * p.real / p.imag,
                                 frequency=p.imag / (2.0 * math.pi), eigenvalue=p))
    return roots, int(zero.sum())


# ---------------------------------------------------------------------------
# Curves over speed: continuity and crossings
# ---------------------------------------------------------------------------

def follow_branches(roots: list[list[FlutterRoot]]) -> None:
    """Number each root by the curve it continues from the speed before.

    Roots of two successive speeds are paired so that the sum of |Δp| is least; a root
    with no partner of its own kind (a pair of real roots that has become an
    oscillation, or the reverse) starts a new curve.  The summary's POINT numbers do not depend on this.
    """
    from scipy.optimize import linear_sum_assignment

    n_branch = 0
    prev: list[FlutterRoot] = []
    for now in roots:
        if prev and now:
            cost = np.abs(np.array([[a.eigenvalue - b.eigenvalue for b in now]
                                    for a in prev]))
            # a real root continues a real root, an oscillation an oscillation
            mixed = np.array([[a.is_real != b.is_real for b in now] for a in prev])
            cost = cost + mixed * (1.0 + 2.0 * cost.max())
            for i, j in zip(*linear_sum_assignment(cost)):
                if not mixed[i, j]:
                    now[j].branch = prev[i].branch
        for r in now:
            if r.branch < 0:
                r.branch = n_branch
                n_branch += 1
        prev = now


def find_crossings(curve: FlutterCurve) -> None:
    """Fill ``curve.crossings``: damping through zero between two listed speeds.

    Linear in the damping between the two speeds (as [MSC-AAUG-2021-3] reads the flutter
    speed off its summary, example HA145B).  A damping within ``NEUTRAL_G`` of zero is
    no sign.
    """
    curve.crossings = []
    curve.born_unstable = []
    for b in range(curve.n_branches):
        rows = curve.branch(b)
        if rows and rows[0].damping > NEUTRAL_G:
            curve.born_unstable.append((b, rows[0].velocity))
        # a speed at which the root is neutral has no sign: the crossing is between
        # the signed speeds on either side of it
        signed = [r for r in rows if abs(r.damping) > NEUTRAL_G]
        for lo, hi in zip(signed, signed[1:]):
            if (lo.damping > 0.0) == (hi.damping > 0.0):
                continue
            t = -lo.damping / (hi.damping - lo.damping)
            freq = lo.frequency + t * (hi.frequency - lo.frequency)
            curve.crossings.append(FlutterCrossing(
                kind="DIVERGENCE" if lo.is_real and hi.is_real else "FLUTTER",
                direction="ONSET" if hi.damping > 0.0 else "END",
                velocity=lo.velocity + t * (hi.velocity - lo.velocity),
                frequency=freq, v_below=lo.velocity, v_above=hi.velocity, branch=b))
    curve.crossings.sort(key=lambda c: c.velocity)


def solve_curve(mass: FloatArray, damp: FloatArray, stiff: FloatArray, q_form: QForm,
                refc: float, rho: float, velocities: list[float], eps: float = 1.0e-3,
                mach: float = 0.0, density_ratio: float = 1.0) -> FlutterCurve:
    """``pk_roots`` at each speed, the curves followed and their crossings found.

    The speeds are solved and listed in ascending order whatever the order given: a
    root is followed, and a crossing interpolated, between neighbouring speeds.
    """
    velocities = sorted(velocities)
    roots, n_zero = [], []
    for v in velocities:
        r, nz = pk_roots(mass, damp, stiff, q_form, refc, rho, v, eps)
        roots.append(r)
        n_zero.append(nz)
    follow_branches(roots)
    curve = FlutterCurve(mach=mach, density_ratio=density_ratio, density=rho,
                         velocities=list(velocities), roots=roots, n_zero=n_zero)
    order = 2 * int(np.asarray(mass).shape[0])
    for v, r, nz in zip(velocities, roots, n_zero):
        found = nz + sum(1 if x.is_real else 2 for x in r)
        if found != order:
            curve.miscount.append((v, found - order))
    find_crossings(curve)
    return curve


# ---------------------------------------------------------------------------
# The aerodynamics of the deck's own model
# ---------------------------------------------------------------------------

class ModalAero:
    """Q_hh(k) of one aerodynamic model on a set of modes, in the form of ``QForm``.

    Q_hh = Φᵀ G_loadᵀ S_kj · A*(M, k)⁻¹ D_jk · (G_slope − i(2k/c̄)·H) Φ, the chain of
    ``aero.unsteady``; k = 0 is the steady matrix.
    """

    def __init__(self, aero: AeroModel, phi_g: FloatArray, refc: float) -> None:
        self.aero, self.refc = aero, refc
        self._slope = aero.require_g_slope() @ phi_g
        self._plunge = aero.require_g_cp() @ phi_g
        self._w = (aero.require_g_load() @ phi_g).T @ aero.skj
        self._q0: Optional[ComplexArray] = None
        self._slope_imag: Optional[FloatArray] = None
        self.k_max = 0.0

    def q_hh(self, k: float) -> ComplexArray:
        cp = pressure_operator(self.aero, k, self.refc) \
            @ (self._slope - 1j * (2.0 * k / self.refc) * self._plunge)
        return np.asarray(self._w @ cp, dtype=np.complex128)

    def __call__(self, k: float) -> ComplexArray:
        self.k_max = max(self.k_max, k)
        if k < K_SLOPE:
            if self._q0 is None or self._slope_imag is None:
                self._q0 = self.q_hh(0.0)
                self._slope_imag = self.q_hh(K_SLOPE).imag / K_SLOPE
            return np.asarray(self._q0.real + 1j * self._slope_imag, dtype=np.complex128)
        q = self.q_hh(k)
        return np.asarray(q.real + 1j * q.imag / k, dtype=np.complex128)


def run_sol145(bulk: BulkData, sc: SubcaseControl,
               aero_cache: Optional[AeroCache] = None) -> Sol145Result:
    """Flutter of one subcase by the PK method: every (density ratio, Mach, velocity).

    The looping is MSC's ([MSC-AAUG-2021-3] Table 3-3 p. 135): density ratio outermost,
    then Mach, then velocity.
    """
    faults = subcase_faults(sc, bulk)
    if faults:
        raise ValueError("SOL 145: " + " ".join(faults))
    assert bulk.aero is not None and sc.fmethod_sid is not None
    asked = [name for flag, name in (
        (sc.displacement, "DISPLACEMENT"), (sc.spcforce, "SPCFORCES"), (sc.oload, "OLOAD"),
        (sc.force, "FORCE"), (sc.stress, "STRESS"), (sc.aerof, "AEROF"),
        (sc.apres, "APRESSURE")) if flag]
    if asked:
        warnings.warn(f"Subcase {sc.subcase_id}: {', '.join(asked)} requested; SOL 145 "
                      "prints the flutter summary and the crossings only",
                      UserWarning, stacklevel=2)
    card = bulk.flutters[sc.fmethod_sid]
    refc, rhoref = bulk.aero.refc, bulk.aero.rhoref
    grid_index = build_grid_index(bulk)
    modes = run_sol103(bulk, sc)
    n_all = len(modes.frequencies_hz)
    keep = n_all if bulk.param_lmodes is None else bulk.param_lmodes
    if keep > n_all:
        raise ValueError(f"PARAM,LMODES = {keep} asks for more modes than the {n_all} "
                         f"that EIGRL {sc.method_sid} gives")
    phi_g = np.asarray(modes.mode_shapes, dtype=float)[:, :keep]
    hz = np.asarray(modes.frequencies_hz, dtype=float)[:keep]
    lam = np.asarray(modes.eigenvalues, dtype=float)[:keep]
    m_h = np.asarray(modes.generalized_masses, dtype=float)[:keep]
    rigid = rigid_modes(bulk, grid_index, phi_g)
    lam = np.where(rigid, 0.0, lam)
    g_h, notes = modal_damping(bulk, sc, hz, rigid)
    mass, stiff = np.diag(m_h), np.diag(m_h * lam)
    damp = np.diag(g_h * np.sqrt(lam) * m_h)       # b = g·K/ω (QRG p. 2856, remark 10)

    cache = aero_cache if aero_cache is not None else AeroCache(bulk, grid_index)
    velocities = list(bulk.flfacts[card.vel].factors)
    curves: list[FlutterCurve] = []
    for ratio in bulk.flfacts[card.dens].factors:
        for mach in bulk.flfacts[card.mach].factors:
            q_form = ModalAero(cache.get(mach), phi_g, refc)
            curves.append(solve_curve(mass, damp, stiff, q_form, refc, ratio * rhoref,
                                      velocities, card.eps, mach=mach,
                                      density_ratio=ratio))
            warn_k_limit(bulk, q_form.aero, refc, k_max=q_form.k_max,
                         source=f"Subcase {sc.subcase_id}, FLUTTER {card.sid}, Mach "
                                f"{mach:g}")
    if bulk.mkaero1s:
        notes.append("MKAERO1 is not used: the aerodynamics are computed at each "
                     "iterated reduced frequency.")
    if keep < n_all:
        notes.append(f"PARAM,LMODES: the lowest {keep} of {n_all} modes are used.")
    return Sol145Result(
        subcase_id=sc.subcase_id, flutter_sid=card.sid, method=card.method, refc=refc,
        rhoref=rhoref, vref=bulk.param_vref or 1.0, eps=card.eps, nvalue=card.nvalue,
        mode_freqs=hz, damping_g=g_h, n_rigid=int(rigid.sum()), curves=curves,
        notes=notes)
