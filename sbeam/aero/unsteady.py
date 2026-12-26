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

    It is the spline evaluated at the control point (``spline.SplineOperators.g_cp``):
    a ``SPLINE2`` box takes the deflection of its beam spline there, a ``BODYATT`` box
    moves rigidly with its grid, and a box with no spline row moves nothing.
    """
    return aero.require_g_cp()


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


def pressure_operator(aero: AeroModel, k: float, refc: float) -> ComplexArray:
    """Incidence at the control points → ΔCp, at reduced frequency ``k`` ≥ 0.

    ``A*(M, k)⁻¹·D_jk``: at k = 0 it is the steady chain of ``coupling.build_qaa``.
    """
    if k < 0.0:
        raise ValueError(f"pressure_operator: k = {k} must be >= 0")
    if k == 0.0:
        return np.asarray(aero.ajj_inv_corr @ aero.djk, dtype=np.complex128)
    return corrected_inverse(aero, k, refc) @ aero.djk


def motion_incidence(aero: AeroModel, k: float, refc: float) -> ComplexArray:
    """Structural motion (g-set) → incidence at the control points, (n_box, n_g).

    ``G_slope − i(2k/REFC)·H`` (the module docstring): the slope of the surface less the
    plunge velocity of the control point over the flight speed.
    """
    return aero.require_g_slope() - 1j * (2.0 * k / refc) * control_point_displacement(aero)


def gust_incidence(aero: AeroModel, omega_over_v: float, direction: FloatArray,
                   x0: float) -> ComplexArray:
    """Incidence at each control point of a unit gust angle, (n_box,).

    [MSC-AAUG-2021-3] Eq. 2-184 p. 83: ``w_j = cos γ_j · e^{−iω(x_j − x_0)/V}``, a gust
    that varies along the stream only.  ``cos γ_j`` is the component of the gust direction
    along the box normal: air moving along the normal loads the box as an incidence
    does.  ``x_j`` is the ¾-chord control point, where the kernel takes its downwash.
    ``direction`` is a unit vector in basic axes; ``x0`` is the basic x of the gust
    reference point; the gust angle is the gust velocity over the flight speed.
    """
    d = np.asarray(direction, dtype=float)
    if d.shape != (3,) or abs(float(np.linalg.norm(d)) - 1.0) > 1.0e-9:
        raise ValueError(f"gust_incidence: direction {direction} is not a unit 3-vector")
    if abs(float(d[0])) > 1.0e-9:
        raise ValueError("gust_incidence: the gust direction has a component along the "
                         "stream (basic x); a one-dimensional gust is normal to it")
    normals = np.array([b.normal for b in aero.boxes])
    x = np.array([b.colloc[0] for b in aero.boxes])
    return (normals @ d) * np.exp(-1j * omega_over_v * (x - x0))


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
    cp = pressure_operator(aero, k, refc) @ motion_incidence(aero, k, refc)
    return aero.require_g_load().T @ (aero.skj @ cp)
