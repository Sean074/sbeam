"""Unsteady aerodynamic matrix on the structure: Q_gg(M, k) for k > 0 (#14).

Design note: ``docs/25_notes/dlm_rfa_flutter_gust.md``.  The steady chain of
``coupling.build_qaa`` is

    Q_gg(M, 0) = G_loadᵀ  S_kj  A*(M, 0)⁻¹  D_jk  G_slope

and this module changes two of its factors:

- the influence matrix.  In ΔCp units the steady, uncorrected matrix is
  ``A₀ = β · ajj · diag(c/2)`` (``ajj`` is in circulation units on the compressed
  geometry, ``aero_model._assemble_vlm_operator``); the doublet lattice adds its
  increment over the steady flow, ``A(k) = A₀ + ΔD(M, k)`` (note D2).  The corrected
  inverse follows without knowing what the corrections are (note D6):

      A*(k)⁻¹ = A*(0)⁻¹ · A₀ · A(k)⁻¹ = ajj_inv_corr · (I + ΔD · A₀⁻¹)⁻¹

  so a WKK or AECORR acts at every k exactly as it does in SOL 144, and at k = 0 the
  factor in brackets is the identity;

- the downwash.  ``w = (D¹ + ik·D²)u`` ([MSC-AAUG-2021-3] Eq. 2-2 p. 16): to the
  incidence of ``G_slope`` is added the plunge velocity of the control point over the
  flight speed.  A box moving along its normal at ḣ sees its incidence reduced by ḣ/U,
  so the incidence that drives ``D_jk`` is ``α − i(ω/U)·h``, with ``h`` the displacement
  along the box normal at the ¾-chord control point.  sbeam's splines carry a chord as a
  rigid line, so ``h`` is the ¼-chord displacement of ``G_disp`` less the incidence times
  the distance from the ¼-chord point to the control point (note D5).

k is MSC's reduced frequency ω·REFC/(2U); the kernel takes ω/U = 2k/REFC.
"""

from __future__ import annotations

import math

import numpy as np

from sbeam.aero.aero_model import AeroModel
from sbeam.aero.dlm import box_chords, kernel_matrix
from sbeam.types import ComplexArray, FloatArray


def control_point_displacement(aero: AeroModel) -> FloatArray:
    """``H``, shape (n_box, n_g): structural motion → displacement of each box's ¾-chord
    control point along the box normal (the ``D²`` operator before its 2/REFC).

    A box with no spline row moves nothing and gets a zero row.

    The ¾-chord displacement is the ¼-chord one less the slope times the distance
    between them.  That is exact for rigid motion and for a spline axis normal to the
    stream; on a swept axis the two points are at different stations of the axis and the
    difference is the change of the mode between them (1.6e-3 of a Q_hh column at k = 0.5
    for the first elastic mode of HA144A, whose axis is swept 30°).
    """
    n = len(aero.boxes)
    g_disp = aero.require_g_disp()
    g_slope = aero.require_g_slope()
    normal = np.array([b.normal for b in aero.boxes], dtype=float)
    h_quarter = np.einsum("bc,bcg->bg", normal, g_disp.reshape(n, 3, -1))
    aft = np.array([b.colloc[0] - b.force_point[0] for b in aero.boxes])
    return h_quarter - aft[:, np.newaxis] * g_slope


def corrected_inverse(aero: AeroModel, k: float, refc: float) -> ComplexArray:
    """``A*(M, k)⁻¹``: downwash → ΔCp, corrections included, at the Mach of ``aero``."""
    if any(b.is_strip for b in aero.boxes):
        eid = next(b.caero_eid for b in aero.boxes if b.is_strip)
        raise ValueError(
            f"CAERO1 {eid} is a PSTRIP strip body: sbeam has no unsteady aerodynamics "
            "for strip panels, so MKAERO1 with k > 0 cannot be computed for this model")
    n = len(aero.boxes)
    beta = math.sqrt(1.0 - aero.mach ** 2)
    delta = kernel_matrix(aero.boxes, aero.mach, 2.0 * k / refc, remove_steady=True)
    # A₀⁻¹ = diag(2/c) · ajj⁻¹ / β
    a0_inv = np.linalg.solve(aero.ajj, np.eye(n)) * (2.0 / box_chords(aero.boxes))[:, None] / beta
    return aero.ajj_inv_corr @ np.linalg.inv(np.eye(n) + delta @ a0_inv)


def build_qgg_unsteady(aero: AeroModel, k: float, refc: float) -> ComplexArray:
    """Q_gg(M, k) on the g-set for k > 0; q·Q_gg·u is the aerodynamic load of motion u.

    Raises:
        ValueError: k ≤ 0 (the steady matrix is ``coupling.build_qaa``), a strip panel,
            or a control point on another box's edge line (``dlm.kernel_matrix``).
    """
    if not k > 0.0:
        raise ValueError(f"build_qgg_unsteady: k = {k} must be > 0; k = 0 is build_qaa")
    if not refc > 0.0:
        raise ValueError(f"build_qgg_unsteady: REFC = {refc} must be > 0")
    incidence = aero.require_g_slope() - 1j * (2.0 * k / refc) * control_point_displacement(aero)
    cp = corrected_inverse(aero, k, refc) @ (aero.djk @ incidence)
    return aero.require_g_load().T @ (aero.skj @ cp)
