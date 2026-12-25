"""Doublet-lattice kernel: the oscillatory normalwash matrix of CAERO1 boxes (#14).

Design note: ``docs/25_notes/dlm_rfa_flutter_gust.md``.  This module holds the kernel
and its integral along the doublet line, and nothing else: no vortex lattice, no
correction, no spline.  ``aero/unsteady.py`` adds its result to the steady matrix.

Method (the one MSC NASTRAN uses by default, [MSC-AAUG-2021-3] p. 17):

- each box carries a pressure doublet line on its ¼-chord, from ``bound_a`` to
  ``bound_b``, and one control point at mid-span of its ¾-chord line (``colloc``);
- the kernel is Landahl's, ``K = e^{-iωx/U}(K₁T₁ + K₂T₂)/r₁²``
  ([WL-TR-92-3028] §XIII p. 79–92 prints the planar part);
- the integrals I₁ and I₂ use Laschka's 11-term exponential fit
  ([WL-TR-92-3028] p. 88–89, coefficients as printed there);
- the kernel numerator is a parabola through its values at the two ends and the middle
  of the line, integrated in closed form ([WL-TR-92-3028] p. 95–99).

The terms Blair does not print (T₂, K₂, I₂, the closed forms for a receiving point off
the plane of the sending box, and the limits at r₁ = 0) follow Rodden, Giesing and Kálmán
(1971) as [PANELAERO] ``DLM.py`` codes them, with that paper's equation numbers quoted
beside each line below as "R71 (n)".  They are checked element by element against that
program (``tests/compat/test_panelaero_dlm.py``) and against Blair's printed benchmark
(``tests/aero/test_dlm_kernel.py``).

Conventions:

- time factor e^{+iωt}; ``k_len`` = ω/U in 1/length (the caller converts from
  k = ω·REFC/(2U): ``k_len = 2k/REFC``);
- ``w = D @ dcp``: the normalwash along each receiving box's ``normal``, divided by U,
  per unit ΔCp on each sending box, ΔCp positive for a force along that box's ``normal``.
  The sign is the steady matrix's: ``kernel_matrix(..., k_len=0)`` approximates the
  vortex-lattice matrix in ΔCp units (a test holds it to that).
"""

from __future__ import annotations

import warnings

import numpy as np

from sbeam.aero.panel import AeroBox
from sbeam.types import ComplexArray, FloatArray

#: Laschka's coefficients of 1 − u/√(1+u²) ≈ Σ aₙ e^{−ncu} ([WL-TR-92-3028] p. 89).
_LASCHKA_A = (+0.24186198, -2.7918027, +24.991079, -111.59196, +271.43549, -305.75288,
              -41.183630, +545.98537, -644.78155, +328.72755, -64.279511)
_LASCHKA_C = 0.372

#: |z̄|/e at or below which a receiving point is in the plane of the sending box, and the
#: bounds of the two series ranges (values of NASTRAN's idf1/idf2, as [PANELAERO] records).
_PLANAR = 0.001
_NEAR = 0.3
_FAR = 0.1
#: A control point closer than this fraction of the semi-width to the streamwise line
#: through an end of a doublet line is refused (round-off coincidence) or warned of.
_EDGE_REFUSE = 1.0e-6
_EDGE_WARN = 0.05


def box_chords(boxes: list[AeroBox]) -> FloatArray:
    """Mean streamwise chord of each box: its area over its width normal to the stream.

    The length that turns a circulation into a ΔCp (ΔCp = 2Γ/chord) in the steady chain
    and that scales the doublet line here; one definition for both.
    """
    return np.array([
        b.area / max(float(np.hypot(b.bound_b[1] - b.bound_a[1],
                                    b.bound_b[2] - b.bound_a[2])), 1e-14)
        for b in boxes])


def _laschka(u1: FloatArray, k1: FloatArray) -> tuple[ComplexArray, ComplexArray]:
    """I₁ and I₂ for u₁ ≥ 0 (R71 (A.1), (A.6); I₂ here is the paper's divided by 3)."""
    i0 = np.zeros(u1.shape, dtype=complex)
    j0 = np.zeros(u1.shape, dtype=complex)
    for n, a in enumerate(_LASCHKA_A, start=1):
        nc = n * _LASCHKA_C
        den = nc * nc + k1 * k1
        ex = a * np.exp(-nc * u1)
        i0 += ex / den * (nc - 1j * k1)                                  # R71 (A.4)
        j0 += ex / den ** 2 * (nc * nc - k1 * k1 + nc * u1 * den
                               - 1j * k1 * (2.0 * nc + u1 * den))        # R71 (A.8)
    root = np.sqrt(1.0 + u1 * u1)
    ejku = np.exp(-1j * k1 * u1)
    i1 = (1.0 - u1 / root - 1j * k1 * i0) * ejku
    i2 = ((2.0 + 1j * k1 * u1) * (1.0 - u1 / root) - u1 / root ** 3
          - 1j * k1 * i0 + k1 * k1 * j0) * ejku / 3.0
    return np.asarray(i1, dtype=complex), np.asarray(i2, dtype=complex)


def _integrals(u1: FloatArray, k1: FloatArray) -> tuple[ComplexArray, ComplexArray]:
    """I₁, I₂ for any u₁: the fit for u₁ ≥ 0, reflected for u₁ < 0
    ([WL-TR-92-3028] Eq. 275 for I₁; R71 (A.5), (A.9))."""
    neg = u1 < 0.0
    i1, i2 = _laschka(np.abs(u1), k1)
    if np.any(neg):
        z1, z2 = _laschka(np.zeros_like(u1[neg]), k1[neg])
        i1[neg] = 2.0 * z1.real - i1[neg].real + 1j * i1[neg].imag
        i2[neg] = 2.0 * z2.real - i2[neg].real + 1j * i2[neg].imag
    return i1, i2


def _numerators(x: FloatArray, ybar: FloatArray, zbar: FloatArray, gamma_sr: FloatArray,
                tan_sweep: FloatArray, eta: FloatArray | float, k_len: float, mach: float,
                remove_steady: bool) -> tuple[ComplexArray, ComplexArray]:
    """The kernel numerators P₁ and P₂ at the point ``eta`` along each sending line.

    ``eta`` is the distance from the middle of the line in its own span direction (−e,
    0 or +e).  With ``remove_steady`` the k = 0 kernel is subtracted (R71 (27b), (36b)),
    so the result is the increment over the steady flow.
    """
    x0 = x - eta * tan_sweep
    y0 = ybar - eta
    r1 = np.sqrt(y0 * y0 + zbar * zbar)                                  # R71 (4)
    beta2 = 1.0 - mach * mach
    big_r = np.sqrt(x0 * x0 + beta2 * r1 * r1)                           # R71 (10)
    u1 = (mach * big_r - x0) / (beta2 * r1)                              # R71 (11)
    k1 = k_len * r1                                                      # R71 (12)
    ejku = np.exp(-1j * k1 * u1)
    t1 = np.cos(gamma_sr)                                                # R71 (5)
    t2 = zbar * (zbar * np.cos(gamma_sr) + y0 * np.sin(gamma_sr))        # R71 (21a) × r₁²

    i1, i2 = _integrals(u1, k1)
    root = np.sqrt(1.0 + u1 * u1)
    mr = mach * r1 / big_r
    k_1 = -i1 - ejku * mr / root                                         # R71 (7)
    k_2 = (3.0 * i2 + 1j * k1 * ejku * mr * mr / root
           + ejku * mr * ((1.0 + u1 * u1) * beta2 * r1 * r1 / big_r ** 2 + 2.0
                          + mr * u1) / root ** 3)                        # R71 (8)
    # On the axis of the line (r₁ = 0) the kernel has these limits
    on_axis = r1 == 0.0
    k_1[on_axis] = np.where(x0[on_axis] >= 0.0, -2.0, 0.0)
    k_2[on_axis] = np.where(x0[on_axis] >= 0.0, +4.0, 0.0)

    phase = np.exp(-1j * k_len * x0)
    p1 = k_1 * phase
    p2 = k_2 * phase
    if remove_steady:
        with np.errstate(invalid="ignore", divide="ignore"):
            k10 = -1.0 - x0 / big_r                                      # R71 (15)
            k20 = 2.0 + x0 * (2.0 + beta2 * r1 * r1 / big_r ** 2) / big_r  # R71 (16)
        k10[on_axis] = np.where(x0[on_axis] >= 0.0, -2.0, 0.0)
        k20[on_axis] = np.where(x0[on_axis] >= 0.0, +4.0, 0.0)
        p1 = p1 - k10
        p2 = p2 - k20
    return -p1 * t1, -p2 * t2


def _refuse_edge_line(boxes: list[AeroBox], ybar: FloatArray, zbar: FloatArray,
                      e: FloatArray) -> None:
    """Refuse, or warn of, a control point behind the end of another box's doublet line.

    In the plane of a sending box the line integral has the factor 1/(ȳ² − e²): it does
    not exist for a control point on the streamwise line through an end of the doublet
    line, and near that line the result is large and meaningless.  Within a panel, and
    between panels whose strip edges are aligned, control points sit at strip centres
    and never come near it.
    """
    gap = np.abs(np.abs(ybar) - e) / e
    in_plane = np.abs(zbar) / e <= _PLANAR
    if np.any(in_plane & (gap <= _EDGE_REFUSE)):
        r, s = (int(v[0]) for v in np.nonzero(in_plane & (gap <= _EDGE_REFUSE)))
        raise ValueError(
            "kernel_matrix: the control point of CAERO1 "
            f"{boxes[r].caero_eid} strip {boxes[r].i_span + 1} lies on the edge line of "
            f"CAERO1 {boxes[s].caero_eid} strip {boxes[s].i_span + 1}; the doublet-line "
            "integral does not exist there. Align the strip edges of the two panels, or "
            "move one so that no strip centre is behind another panel's strip edge")
    close = in_plane & (gap <= _EDGE_WARN)
    if np.any(close):
        r, s = (int(v[0]) for v in np.nonzero(close))
        warnings.warn(
            f"CAERO1 {boxes[r].caero_eid} strip {boxes[r].i_span + 1} has its control "
            f"point within {100.0 * _EDGE_WARN:g} % of a strip half-width of the edge line "
            f"of CAERO1 {boxes[s].caero_eid} strip {boxes[s].i_span + 1} "
            f"({int(close.sum())} box pairs in all): the aerodynamic matrix is sensitive "
            "to that distance. Align the strip edges of the two panels",
            UserWarning, stacklevel=3)


def kernel_matrix(boxes: list[AeroBox], mach: float, k_len: float,
                  remove_steady: bool = False) -> ComplexArray:
    """The doublet-line normalwash matrix ``D`` of ``boxes``: ``w = D @ dcp``.

    Args:
        boxes: the lifting-surface boxes, in the order of the matrix.
        mach: 0 ≤ M < 1.
        k_len: ω/U in 1/length, ≥ 0.
        remove_steady: return ``D(M, k) − D(M, 0)``, the increment that is added to the
            vortex-lattice matrix.  The two terms are subtracted inside the kernel, so
            the result is exactly zero at ``k_len = 0``.

    Raises:
        ValueError: a Mach or frequency out of range, a box of zero width, or a control
            point on the edge line of another box (``_refuse_edge_line``); the message
            names the boxes.
    """
    if not 0.0 <= mach < 1.0:
        raise ValueError(f"kernel_matrix: Mach {mach} is outside 0 ≤ M < 1")
    if k_len < 0.0:
        raise ValueError(f"kernel_matrix: ω/U = {k_len} is negative")
    n = len(boxes)
    if n == 0 or (remove_steady and k_len == 0.0):
        return np.zeros((n, n), dtype=complex)
    recv = np.array([b.colloc for b in boxes], dtype=float)
    mid = np.array([b.force_point for b in boxes], dtype=float)
    end_a = np.array([b.bound_a for b in boxes], dtype=float)
    end_b = np.array([b.bound_b for b in boxes], dtype=float)
    normal = np.array([b.normal for b in boxes], dtype=float)
    # The line runs so that x̂ × (line) is the box normal: +y for a wing with normal +z.
    line = end_b - end_a
    flip = (np.cross(np.array([1.0, 0.0, 0.0]), line) * normal).sum(axis=1) < 0.0
    line[flip] *= -1.0
    half = 0.5 * np.hypot(line[:, 1], line[:, 2])                        # e, the semiwidth
    if np.any(half <= 0.0):
        bad = boxes[int(np.argmin(half))]
        raise ValueError(f"kernel_matrix: CAERO1 {bad.caero_eid} has a box of zero width "
                         f"(strip {bad.i_span + 1}, chordwise {bad.j_chord + 1})")
    cos_g = line[:, 1] / (2.0 * half)
    sin_g = line[:, 2] / (2.0 * half)
    tan_sweep = (line[:, 0] / (2.0 * half))[np.newaxis, :]
    gamma = np.arctan2(sin_g, cos_g)
    gamma_sr = gamma[np.newaxis, :] - gamma[:, np.newaxis]              # sender − receiver
    chord = box_chords(boxes)[np.newaxis, :]
    e = half[np.newaxis, :]

    d = recv[:, np.newaxis, :] - mid[np.newaxis, :, :]                   # receiver − sender
    x = d[:, :, 0]
    ybar = d[:, :, 1] * cos_g + d[:, :, 2] * sin_g
    zbar = d[:, :, 2] * cos_g - d[:, :, 1] * sin_g
    y2, z2, e2 = ybar * ybar, zbar * zbar, e * e
    _refuse_edge_line(boxes, ybar, zbar, e)

    with np.errstate(divide="ignore", invalid="ignore"):
        args = (x, ybar, zbar, gamma_sr, tan_sweep)
        p1m, p2m = _numerators(*args, -e, k_len, mach, remove_steady)
        p1s, p2s = _numerators(*args, 0.0, k_len, mach, remove_steady)
        p1p, p2p = _numerators(*args, +e, k_len, mach, remove_steady)
        a1 = (p1m - 2.0 * p1s + p1p) / (2.0 * e2)                        # R71 (28)
        b1 = (p1p - p1m) / (2.0 * e)                                     # R71 (29)
        c1 = p1s                                                         # R71 (30)
        a2 = (p2m - 2.0 * p2s + p2p) / (2.0 * e2)                        # R71 (37)
        b2 = (p2p - p2m) / (2.0 * e)                                     # R71 (38)
        c2 = p2s                                                         # R71 (39)

        den = y2 + z2 - e2
        ratio = 2.0 * e * np.abs(zbar) / den
        off_plane = np.abs(zbar) / e > _PLANAR
        planar = ~off_plane
        near = off_plane & (np.abs(ratio) <= _NEAR)
        far = off_plane & (np.abs(ratio) > _NEAR)
        series = sum((-1.0) ** m / (2.0 * m - 1.0) * ratio ** (2.0 * m - 4.0)
                     for m in range(2, 8))
        alpha = np.zeros((n, n))
        alpha[near] = (4.0 * e2 * e2 / den ** 2 * series)[near]           # R71 (33)
        f = np.zeros((n, n))
        f[planar] = (2.0 * e / (y2 - e2))[planar]
        f[near] = (2.0 * e / den * (1.0 - alpha * z2 / e2))[near]         # R71 (32)
        f[far] = (np.arctan2(2.0 * e * np.abs(zbar), den) / np.abs(zbar))[far]  # R71 (31b)
        log = np.log(((ybar - e) ** 2 + z2) / ((ybar + e) ** 2 + z2))

        # in-plane part, R71 (34)
        d1 = chord / (8.0 * np.pi) * (((y2 - z2) * a1 + ybar * b1 + c1) * f
                                      + (0.5 * b1 + ybar * a1) * log + 2.0 * e * a1)

        # out-of-plane part, R71 (40) and (41)
        d2 = np.zeros((n, n), dtype=complex)
        rp = (ybar + e) ** 2 + z2
        rm = (ybar - e) ** 2 + z2
        r2 = y2 + z2
        wide = off_plane & (np.abs(1.0 / ratio) <= _FAR)
        d2_wide = chord / (16.0 * np.pi * z2) * (
            (r2 * a2 + ybar * b2 + c2) * f
            + ((r2 * ybar + (y2 - z2) * e) * a2 + (r2 + ybar * e) * b2
               + (ybar + e) * c2) / rp
            - ((r2 * ybar - (y2 - z2) * e) * a2 + (r2 - ybar * e) * b2
               + (ybar - e) * c2) / rm)
        d2[wide] = d2_wide[wide]
        rest = off_plane & (np.abs(1.0 / ratio) > _FAR)
        alpha[far] = ((1.0 - f * den / (2.0 * e)) / z2 * e2)[far]         # from R71 (32)
        d2_rest = chord * e / (8.0 * np.pi * den) * (
            (2.0 * (r2 + e2) * (e2 * a2 + c2) + 4.0 * ybar * e2 * b2) / (rp * rm)
            - alpha / e2 * (r2 * a2 + ybar * b2 + c2))
        d2[rest] = d2_rest[rest]

    return d1 + d2
