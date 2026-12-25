"""Structure-to-aero spline operators — Phase B.

Builds g_slope (n_box × n_g) and g_disp (3·n_box × n_g) from the BDF spline
cards SPLINE2, BODYATT (Step 47), and LOADINJ (Step 47).  These operators feed
directly into coupling.build_qaa and coupling.build_fg.

SPLINE2 — NASTRAN infinite beam (linear) spline (AC7/AE14 rewrite, 2026-07-05)
------------------------------------------------------------------------------
Implements the MSC formulation exactly (MSC Aeroelastic Analysis User's Guide,
"Theory of Infinite Beam Splines" + "Summary of Matrices for Infinite Surface
and Beam Spline Interpolation", Eqs. 2-48…2-63):

  * Spline axis = the **CID y-axis projected onto the plane of the panel** (MSC
    Nastran 2024.1 QRG p.2849, SPLINE2 remark 2), so only the y-axis of CID is
    read (#74).  ẑ = the panel normal (deflection and box-force direction),
    ŝ = CID y less its component along ẑ, normalised (axis), ĉ = ŝ × ẑ (chord /
    rigid-arm direction).  A CID with its y-axis in the panel plane and its
    z-axis on the normal gives the same frame as before #74; CID 0 on a
    dihedral panel used to take basic z as the deflection direction, which
    dropped the side force of every box.
  * Each SET1 grid attaches its DEFLECTION w_g = u·ẑ at axis station
    t = (r−origin)·ŝ with rigid chord arm χ = (r−origin)·ĉ.  Off-axis grids
    are legal — the rigid arm converts their deflection into twist information
    (the pre-AC7 Hermite collinearity restriction is gone).
  * The interpolant is an infinite beam on point supports: bending kernels
    |Δt|³/12EI (force) and −Δt|Δt|/4EI (moment), torsion kernel −|Δt|/2GJ,
    plus the rigid part a₀ + a₁·t − a₂·χ, closed by the equilibrium rows
    Rᵀq = 0 with R_i = [1, tᵢ, −χᵢ; 0,1,0; 0,0,1].
  * `DTOR = EI/GJ` (only the ratio matters; EI ≡ 1, GJ ≡ 1/DTOR).
  * `DZ` / `DTHX` / `DTHY` are ATTACHMENT FLEXIBILITIES added to the A-matrix
    diagonal: 0 → rigid attachment, > 0 → spring, negative (−1 conventionally)
    → DOF not attached.  DTHX attaches the grid rotation about ĉ (bending
    slope dw/dt); DTHY attaches the rotation about ŝ (torsion).
  * Deformed surface height at a box point: z(t, χ) = w(t) − χ·φ(t).
    g_slope row (streamwise incidence, nose-up positive)
        = −∂z/∂x = −[ ŝ[0]·(w′ − χ·φ′) − ĉ[0]·φ ]
    evaluated at the ¾-chord collocation point; g_disp rows carry z·ẑ at the
    ¼-chord force point (AE6), so force transfer is virtual-work paired.

All structural DOFs are in global CID 0 (d = 0…5 = Tx Ty Tz Rx Ry Rz).

Rigid-body exactness: any rigid motion gives grid data w = c₀ + c₁t + c₂χ
with matching attached rotations, which the rigid part (a₀, a₁, a₂) fits with
zero point loads — all six global rigid-body modes are reproduced to machine
precision by construction.
"""

import warnings

from dataclasses import dataclass
from typing import Optional

import numpy as np

from sbeam.model.bulk_data import BulkData
from sbeam.model.aero import Spline2, Spline0, Attach
from sbeam.assembly.coord_transform import get_transform
from sbeam.types import FloatArray
from sbeam.aero.panel import AeroBox, build_box_id_map


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

# ``nchord_per_caero`` / ``build_box_id_map`` live in ``aero.panel`` (F1) so that
# this module, ``integration``, ``sol144`` and ``monitor_points`` share one
# derivation of the NASTRAN box-ID convention — and one collision check.


def _covered_gk_for_range(
    caero_eid: int,
    id1: int,
    id2: int,
    boxes: list[AeroBox],
    id_to_k: dict[int, int],
) -> list[int]:
    """Return sorted list of global box indices (k) in the NASTRAN ID range."""
    result = []
    for nastran_id, gk in id_to_k.items():
        if boxes[gk].caero_eid == caero_eid and id1 <= nastran_id <= id2:
            result.append(gk)
    return sorted(result)


# ---------------------------------------------------------------------------
# SPLINE2 block builder
# ---------------------------------------------------------------------------

# Boxes of one CAERO1 share a plane; normals further apart than this are not one panel
_PLANE_TOL = 1e-6
# sin of the smallest angle between CID y and the panel normal that still defines an axis
_AXIS_TOL = 1e-6


def _spline2_frame(
    sp: Spline2, bulk: BulkData, panel_boxes: list[AeroBox]
) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray]:
    """Return (origin, ĉ, ŝ, ẑ) of the spline: the panel plane and the axis in it.

    MSC Nastran 2024.1 QRG p.2849, SPLINE2 remark 2: "The spline axis for panels is
    the projection of the y-axis of coordinate system CID, projected onto the plane
    of the panel."  ẑ is the panel normal, ŝ the projected axis and ĉ = ŝ × ẑ.  The
    origin is the CID origin; a point's distance from the panel plane does not enter
    the spline, which reads only its ŝ and ĉ coordinates.
    """
    origin, R_cid = get_transform(sp.cid, bulk.cord2rs)
    normals = np.array([b.normal for b in panel_boxes])
    z_hat = normals.mean(axis=0)
    z_hat /= np.linalg.norm(z_hat)
    if np.abs(normals - z_hat).max() > _PLANE_TOL:
        raise ValueError(
            f"SPLINE2 {sp.eid}: boxes {sp.id1}-{sp.id2} of CAERO1 {sp.caero} do not lie "
            "in one plane, so the spline axis has no single panel plane to be projected "
            "onto (QRG p.2849 remark 2)"
        )
    y_cid = R_cid[:, 1]
    s_vec = y_cid - (y_cid @ z_hat) * z_hat
    s_len = float(np.linalg.norm(s_vec))
    if s_len < _AXIS_TOL:
        raise ValueError(
            f"SPLINE2 {sp.eid}: the y-axis of CID {sp.cid} is normal to the panel "
            f"(CAERO1 {sp.caero}), so it has no projection onto the panel plane to act "
            "as the spline axis (QRG p.2849 remark 2)"
        )
    s_hat = s_vec / s_len
    c_hat = np.cross(s_hat, z_hat)
    return origin, c_hat, s_hat, z_hat


def _build_spline2_block(
    sp: Spline2,
    bulk: BulkData,
    boxes: list[AeroBox],
    grid_index: dict[int, int],
    id_to_k: dict[int, int],
    covered: list[bool],
    g_slope: FloatArray,
    g_disp: FloatArray,
    g_cp: FloatArray,
) -> None:
    """Fill g_slope, g_disp and g_cp rows for all boxes covered by *sp*.

    g_cp is the spline's deflection at the ¾-chord control point, along the box normal
    (the plunge of the downwash point, used for k > 0; #144).

    AE4 fix — corrected sweep projection, nodal-slope sign, and DTHX semantics.
    AE6 fix — g_disp evaluated at box.force_point (¼-chord), not box.colloc (¾-chord).
    """

    # Identify covered boxes
    covered_gk = _covered_gk_for_range(sp.caero, sp.id1, sp.id2, boxes, id_to_k)
    if not covered_gk:
        warnings.warn(
            f"SPLINE2 {sp.eid}: no boxes found in ID range "
            f"[{sp.id1}, {sp.id2}] for CAERO1 {sp.caero}",
            UserWarning,
            stacklevel=3,
        )
        return

    for gk in covered_gk:
        if covered[gk]:
            raise ValueError(
                f"SPLINE2 {sp.eid}: box k={gk} is already covered by another spline"
            )
        covered[gk] = True

    origin, c_hat, s_hat, z_hat = _spline2_frame(sp, bulk, [boxes[gk] for gk in covered_gk])

    # --- SET1 grid stations and rigid-arm offsets ---
    set1 = bulk.set1s[sp.setg]
    if len(set1.grids) < 2:
        raise ValueError(
            f"SPLINE2 {sp.eid}: SET1 {sp.setg} has fewer than 2 grids; spline is singular"
        )
    gids = list(set1.grids)
    t_g = np.empty(len(gids))
    chi_g = np.empty(len(gids))
    for idx, gid in enumerate(gids):
        g = bulk.grids[gid]
        r = np.array([g.x, g.y, g.z]) - origin
        t_g[idx] = r @ s_hat
        chi_g[idx] = r @ c_hat

    # --- Attachment flexibilities (QRG SPLINE2 remark 3) ---
    #   0 → rigid, > 0 → spring flexibility, negative → not attached.
    # The parser refuses DZ < 0 and DTOR <= 0 (#75); these guard a card built in memory
    if sp.dz < 0.0:
        raise ValueError(f"SPLINE2 {sp.eid}: DZ={sp.dz} must be >= 0.0")
    dz_flex = sp.dz
    dthx_attached = sp.dthx >= 0.0    # bending-slope rotation about c_hat
    dthy_attached = sp.dthy >= 0.0    # torsion rotation about s_hat

    # DTOR = EI/GJ (torsional flexibility ratio; only the ratio matters)
    dtor = sp.dtor
    if dtor <= 0.0:
        raise ValueError(f"SPLINE2 {sp.eid}: DTOR={sp.dtor} must be > 0.0")
    EI = 1.0
    GJ = 1.0 / dtor

    # Extrapolation warning (>10% of the station range)
    t_range = t_g.max() - t_g.min()
    if t_range > 1e-12:
        for gk in covered_gk:
            tj = float((boxes[gk].colloc - origin) @ s_hat)
            if tj < t_g.min() - 0.1 * t_range or tj > t_g.max() + 0.1 * t_range:
                warnings.warn(
                    f"SPLINE2 {sp.eid}: a box extrapolates >10% beyond SET1 span",
                    UserWarning,
                    stacklevel=3,
                )
                break

    # ------------------------------------------------------------------ #
    # Attached-DOF bookkeeping.
    #   Each entry: (kind, grid_list_idx) with kind ∈ {"w", "thx", "thy"}.
    #   w   — grid deflection u·ẑ            (load: point force  P)
    #   thx — grid rotation ω·ĉ (bend slope) (load: bending moment M)
    #   thy — grid rotation ω·ŝ (torsion)    (load: torque        T)
    # ------------------------------------------------------------------ #
    dofs = [("w", i) for i in range(len(gids))]
    if dthx_attached:
        dofs += [("thx", i) for i in range(len(gids))]
    if dthy_attached:
        dofs += [("thy", i) for i in range(len(gids))]
    m = len(dofs)

    def _flex(kind: str) -> float:
        if kind == "w":
            return dz_flex
        if kind == "thx":
            return max(sp.dthx, 0.0)
        return max(sp.dthy, 0.0)

    # ------------------------------------------------------------------ #
    # Spline system  [[0, Rᵀ], [R, A + diag(flex)]] · [a; q] = [0; u]
    # (MSC Eqs. 2-54 / 2-58 / 2-59…2-63 with rigid arms.)
    #
    # Flexibility kernels between attached DOFs (Δ = t_d − t_e, D = |Δ|):
    #   (w, w)     :  D³/12EI − χ_d·χ_e·D/2GJ
    #   (w, thx)   : −Δ·D/4EI              (w at d due to unit moment at e)
    #   (thx, w)   : +Δ·D/4EI
    #   (thx, thx) : −D/2EI
    #   (w, thy)   : +χ_d·D/2GJ            (z = w − χφ; φ from unit torque = −D/2GJ)
    #   (thy, w)   : +χ_e·D/2GJ            (φ at d from arm torque −χ_e·P_e)
    #   (thy, thy) : −D/2GJ
    #   (thx, thy) :  0
    # A force P_e on a rigid arm χ_e applies axis loads (P_e, torque −χ_e·P_e).
    # ------------------------------------------------------------------ #
    n_sys = 3 + m
    sys_mat = np.zeros((n_sys, n_sys))
    for a_idx, (kd, i) in enumerate(dofs):
        # R row (rigid part): w = a0 + a1·t − a2·χ ; thx = a1 ; thy = a2
        if kd == "w":
            R_row = (1.0, t_g[i], -chi_g[i])
        elif kd == "thx":
            R_row = (0.0, 1.0, 0.0)
        else:
            R_row = (0.0, 0.0, 1.0)
        sys_mat[3 + a_idx, 0:3] = R_row
        sys_mat[0:3, 3 + a_idx] = R_row

        for b_idx, (ke, j) in enumerate(dofs):
            dt = t_g[i] - t_g[j]
            D = abs(dt)
            if kd == "w" and ke == "w":
                val = D**3 / (12.0 * EI) - chi_g[i] * chi_g[j] * D / (2.0 * GJ)
            elif kd == "w" and ke == "thx":
                val = -dt * D / (4.0 * EI)
            elif kd == "thx" and ke == "w":
                val = +dt * D / (4.0 * EI)
            elif kd == "thx" and ke == "thx":
                val = -D / (2.0 * EI)
            elif kd == "w" and ke == "thy":
                val = +chi_g[i] * D / (2.0 * GJ)
            elif kd == "thy" and ke == "w":
                val = +chi_g[j] * D / (2.0 * GJ)
            elif kd == "thy" and ke == "thy":
                val = -D / (2.0 * GJ)
            else:   # thx ↔ thy uncoupled
                val = 0.0
            sys_mat[3 + a_idx, 3 + b_idx] = val
        sys_mat[3 + a_idx, 3 + a_idx] += _flex(kd)

    # Scale-aware singularity guard: an EA-only SET1 (all arms ≈ 0) with
    # DTHY detached leaves the rigid twist a₂ unconstrained, which shows up
    # as a (near-)singular system rather than an exception from inv().
    if np.linalg.cond(sys_mat) > 1e12:
        raise ValueError(
            f"SPLINE2 {sp.eid}: singular beam-spline system (SET1 {sp.setg}). "
            "Common causes: all grids on the spline axis (no chord arms) with "
            "torsion detached (DTHY < 0) — attach torsion with DTHY ≥ 0 or add "
            "off-axis grids; all grids at one axis station with bending "
            "rotations detached (DTHX < 0). See MSC Aeroelastic UG "
            "'Attachment of Splines with Elastic Springs'."
        )
    sys_inv = np.linalg.inv(sys_mat)

    # ------------------------------------------------------------------ #
    # Structural-DOF → attached-DOF value matrix B  (m × 6·n_grid columns
    # touched).  w = u·ẑ (translations), thx = ω·ĉ, thy = ω·ŝ (rotations).
    # ------------------------------------------------------------------ #
    # Solution operator: [a; q] = sys_inv @ [0; u_dof] — only the last m
    # columns of sys_inv matter:
    sol_op = sys_inv[:, 3:]                       # (n_sys, m)

    # ------------------------------------------------------------------ #
    # Box evaluation rows.
    #   z(t, χ)      = a0 + a1·t − a2·χ + Σ_e K_z(e)·q_e
    #   ∂z/∂x_basic  = ŝ[0]·(w′ − χ·φ′) − ĉ[0]·φ
    # with per-load kernels (Δ = t − t_e, D = |Δ|, sg = sign(Δ)):
    #   w:  P → D³/12EI ; M → −Δ·D/4EI ; T → 0
    #   w′: P → Δ·D/4EI ; M → −D/2EI   ; T → 0
    #   φ:  P → +χ_e·D/2GJ ; T → −D/2GJ ; M → 0
    #   φ′: P → +χ_e·sg/2GJ ; T → −sg/2GJ ; M → 0
    # ------------------------------------------------------------------ #
    def _eval_rows(pt: FloatArray) -> tuple[FloatArray, FloatArray]:
        r = pt - origin
        t = float(r @ s_hat)
        chi = float(r @ c_hat)
        E_z = np.zeros(n_sys)
        E_dzdx = np.zeros(n_sys)
        # rigid part
        E_z[0:3] = (1.0, t, -chi)
        E_dzdx[0:3] = (0.0, s_hat[0], -c_hat[0])
        for b_idx, (ke, j) in enumerate(dofs):
            dt = t - t_g[j]
            D = abs(dt)
            sg = np.sign(dt)
            if ke == "w":
                w_v, wp = D**3 / (12.0 * EI), dt * D / (4.0 * EI)
                ph, php = chi_g[j] * D / (2.0 * GJ), chi_g[j] * sg / (2.0 * GJ)
            elif ke == "thx":
                w_v, wp = -dt * D / (4.0 * EI), -D / (2.0 * EI)
                ph, php = 0.0, 0.0
            else:   # thy
                w_v, wp = 0.0, 0.0
                ph, php = -D / (2.0 * GJ), -sg / (2.0 * GJ)
            E_z[3 + b_idx] = w_v - chi * ph
            E_dzdx[3 + b_idx] = s_hat[0] * (wp - chi * php) - c_hat[0] * ph
        return E_z, E_dzdx

    # Weight rows through the solution operator once per box, then scatter
    # into the global g_slope / g_disp columns per structural DOF.
    for gk in covered_gk:
        box = boxes[gk]
        E_zc, E_dzdx = _eval_rows(box.colloc)
        E_zf, _ = _eval_rows(box.force_point)
        w_slope = -(E_dzdx @ sol_op)              # (m,) incidence weights
        w_force = E_zf @ sol_op                   # (m,) deflection weights
        w_cp = (E_zc @ sol_op) * float(z_hat @ box.normal)   # (m,) control-point plunge
        for a_idx, (kd, i) in enumerate(dofs):
            base = 6 * grid_index[gids[i]]
            if kd == "w":
                vecs = z_hat
                col0 = base
            elif kd == "thx":
                vecs = c_hat
                col0 = base + 3
            else:
                vecs = s_hat
                col0 = base + 3
            for d in range(3):
                if abs(vecs[d]) < 1e-15:
                    continue
                g_slope[gk, col0 + d] += vecs[d] * w_slope[a_idx]
                g_cp[gk, col0 + d] += vecs[d] * w_cp[a_idx]
                for comp in range(3):
                    if abs(z_hat[comp]) < 1e-15:
                        continue
                    g_disp[3 * gk + comp, col0 + d] += (
                        vecs[d] * z_hat[comp] * w_force[a_idx]
                    )


def _register_spline0(
    sp: Spline0,
    boxes: list[AeroBox],
    id_to_k: dict[int, int],
    covered: list[bool],
) -> list[int]:
    """Mark LOADINJ boxes as covered (displacement/slope rows stay zero).

    Returns the covered box indices so the caller can inject their aerodynamic
    force at the card's master grid (Step 64); an empty list means the card
    matched no boxes.
    """
    covered_gk = _covered_gk_for_range(sp.caero, sp.id1, sp.id2, boxes, id_to_k)
    if not covered_gk:
        warnings.warn(
            f"LOADINJ {sp.eid}: no boxes found in ID range "
            f"[{sp.id1}, {sp.id2}] for CAERO1 {sp.caero}",
            UserWarning,
            stacklevel=3,
        )
        return []
    for gk in covered_gk:
        if covered[gk]:
            raise ValueError(
                f"LOADINJ {sp.eid}: box k={gk} is already covered by another spline"
            )
        covered[gk] = True
    return covered_gk


def _build_attach_rows(
    attach: Attach,
    bulk: BulkData,
    boxes: list[AeroBox],
    grid_index: dict[int, int],
    id_to_k: dict[int, int],
    covered: list[bool],
    g_slope: FloatArray,
    g_disp: FloatArray,
) -> None:
    """Fill g_slope and g_disp rows for boxes rigidly attached to a master GRID.

    Rigid-body kinematics (CID=0, global frame):
      lever r = box.force_point − master_pos  (¼-chord; AE6 fix)

    g_slope (streamwise incidence, nose-up positive — same sense as SPLINE2 and
    the ANGLEA column; build_djk = −I turns it into normalwash).  For a rigid
    rotation ω the surface displacement is u = ω×r, so

        ∂u/∂x = ω × x̂ = (0, ω_z, −ω_y)
        α = −(∂u/∂x)·n̂ = ω_y·n_z − ω_z·n_y

    giving, per box normal n̂ (DEF-H1, 2026-07-31):
      Tx/Ty/Tz: zero (uniform translation → zero slope)
      Rx: zero (roll about the streamwise axis induces no streamwise slope)
      Ry: +n_z  (pitch; +1 for a z-normal box — nose-up ⇒ nose-up incidence)
      Rz: −n_y  (yaw; drives incidence on fins and other y-normal boxes)

    g_disp (full rigid-body displacement u = t + ω×r at force_point, DEF-M11):

        u_x = Tx + ω_y·rz − ω_z·ry
        u_y = Ty + ω_z·rx − ω_x·rz
        u_z = Tz + ω_x·ry − ω_y·rx

    i.e. a translation identity plus skew(ω)·r, all three rows filled.  All three
    rows matter: transposed, ``g_dispᵀ f`` is the exact rigid force transfer
    ``F = Σ f_j``, ``M = Σ r_j × f_j``, which needs the in-plane Fx/Fy of a
    canted or vertical (fin) panel as well as Fz.  This also completes the
    virtual-work pairing with ``g_slope``, general in the box normal since
    DEF-H1.  For a z-normal panel the box force is pure Fz, so the added rows
    multiply by zero and the operator is bit-identical to the pre-DEF-M11
    z-row-only form.
    """
    if attach.cid != 0:
        raise NotImplementedError(
            f"BODYATT {attach.eid}: CID={attach.cid} != 0 not supported; use CID=0"
        )
    if attach.grid not in bulk.grids or attach.grid not in grid_index:
        raise ValueError(
            f"BODYATT {attach.eid}: master GRID {attach.grid} not found in structural model"
        )

    covered_gk = _covered_gk_for_range(attach.caero, attach.id1, attach.id2, boxes, id_to_k)
    if not covered_gk:
        warnings.warn(
            f"BODYATT {attach.eid}: no boxes found in ID range "
            f"[{attach.id1}, {attach.id2}] for CAERO1 {attach.caero}",
            UserWarning,
            stacklevel=3,
        )
        return

    for gk in covered_gk:
        if covered[gk]:
            raise ValueError(
                f"BODYATT {attach.eid}: box k={gk} is already covered by another spline"
            )
        covered[gk] = True

    g = bulk.grids[attach.grid]
    master_pos = np.array([g.x, g.y, g.z])
    col_base = 6 * grid_index[attach.grid]
    covered_arr = np.array(covered_gk, dtype=int)

    # Lever arm from master to ¼-chord force point (AE6: was box.colloc)
    force_pts = np.array([boxes[gk].force_point for gk in covered_gk])
    r = force_pts - master_pos      # (n_cov, 3)
    rx = r[:, 0]                    # streamwise lever
    ry = r[:, 1]                    # spanwise lever
    rz = r[:, 2]                    # vertical lever

    # g_slope: rigid-rotation incidence α = ω_y·n_z − ω_z·n_y (DEF-H1).
    # The Rx column stays zero — roll induces no streamwise slope.
    normals = np.array([boxes[gk].normal for gk in covered_gk])   # (n_cov, 3)
    g_slope[covered_arr, col_base + 4] = normals[:, 2]    # Ry: +n_z
    g_slope[covered_arr, col_base + 5] = -normals[:, 1]   # Rz: −n_y

    # g_disp: full rigid-body transform u = t + ω×r (DEF-M11).  Transposed this
    # is the exact force transfer F = Σ f_j, M = Σ r_j × f_j; the x/y rows carry
    # the in-plane Fx/Fy of a canted or vertical panel, which the earlier
    # z-row-only form dropped.  Bit-identical for a z-normal panel (Fx = Fy = 0).
    row = 3 * covered_arr
    for comp in range(3):                        # translation identity
        g_disp[row + comp, col_base + comp] = 1.0
    g_disp[row + 0, col_base + 4] = rz    # Ry: (ω×r)_x = +rz
    g_disp[row + 0, col_base + 5] = -ry   # Rz: (ω×r)_x = −ry
    g_disp[row + 1, col_base + 3] = -rz   # Rx: (ω×r)_y = −rz
    g_disp[row + 1, col_base + 5] = rx    # Rz: (ω×r)_y = +rx
    g_disp[row + 2, col_base + 3] = ry    # Rx: (ω×r)_z = +ry
    g_disp[row + 2, col_base + 4] = -rx   # Ry: (ω×r)_z = −rx


# ---------------------------------------------------------------------------
# Load injection for boxes without structural coupling (Step 64 / DEF-M1)
# ---------------------------------------------------------------------------

@dataclass
class LoadInjection:
    """One group of structurally-uncoupled boxes injected at a master grid.

    Diagnostic record of what ``g_load`` adds on top of ``g_disp``: the boxes'
    aerodynamic force is applied to the structure as a rigid load (net force
    plus the moment of the box forces about the master grid).
    """
    master_grid: int        # structural GRID ID carrying the injected load
    boxes:       list[int]  # global box indices (k)
    source:      str        # 'LOADINJ <eid>' or 'UNSPLINED'


def _resolve_default_master(
    bulk: BulkData,
    grid_index: dict[int, int],
) -> Optional[int]:
    """Return the default injection master grid — the first usable SUPORT grid.

    Returns None when the model has no SUPORT grid present in the structural
    model (e.g. a SOL 101 deck carrying body panels), in which case the caller
    warns and leaves the rows zero.
    """
    usable = [s.gid for s in bulk.supports
              if s.gid in bulk.grids and s.gid in grid_index]
    if not usable:
        return None
    if len({s.gid for s in bulk.supports}) > 1:
        warnings.warn(
            f"Aero load injection: several SUPORT grids "
            f"({sorted({s.gid for s in bulk.supports})}); using GRID {usable[0]}. "
            "Name the intended grid in the LOADINJ GRID field to be explicit.",
            UserWarning,
            stacklevel=3,
        )
    return usable[0]


def _build_injection_rows(
    box_ks: list[int],
    master_gid: int,
    bulk: BulkData,
    boxes: list[AeroBox],
    grid_index: dict[int, int],
    g_load: FloatArray,
    source: str,
) -> None:
    """Add rigid-load rows for *box_ks* at *master_gid* into ``g_load``.

    Rigid-body kinematics (CID 0), lever r = box.force_point − master_pos:

        g_load[3k:3k+3, Tx:Tz] = I₃
        g_load[3k:3k+3, Rx:Rz] = −skew(r)

    so that ``g_loadᵀ f`` delivers Σ F_k at the master grid's translation DOFs
    and Σ r_k × F_k at its rotation DOFs — the exact 6-component resultant of
    the box forces, all three force components carried (a fin/body panel's Fy
    matters as much as a wing panel's Fz).

    Read forward the same rows are the rigid-body displacement interpolation
    u_k = u_m + θ_m × r_k, so injection and transfer are a virtual-work pair.
    """
    if master_gid not in bulk.grids or master_gid not in grid_index:
        raise ValueError(
            f"{source}: master GRID {master_gid} not found in structural model"
        )

    g = bulk.grids[master_gid]
    master_pos = np.array([g.x, g.y, g.z])
    col_base = 6 * grid_index[master_gid]

    for gk in box_ks:
        r = boxes[gk].force_point - master_pos
        rows = slice(3 * gk, 3 * gk + 3)
        g_load[rows, col_base + 0:col_base + 3] += np.eye(3)
        # −skew(r): moment row block, (r × F) = −skew(r) @ F  … with
        # skew(r) @ F = r × F, so the transposed product gives Σ r × F.
        g_load[rows, col_base + 3:col_base + 6] += np.array([
            [0.0,  r[2], -r[1]],
            [-r[2], 0.0,  r[0]],
            [r[1], -r[0], 0.0],
        ])


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

@dataclass
class SplineOperators:
    """The three spline operators plus the load-injection bookkeeping.

    g_slope : (n_box, n_g)     g-DOF → streamwise incidence (downwash feedback)
    g_cp    : (n_box, n_g)     g-DOF → displacement of the ¾-chord control point along
                               the box normal (the plunge term of the downwash, k > 0)
    g_disp  : (3n_box, n_g)    g-DOF → 3-D box displacement (kinematics only)
    g_load  : (3n_box, n_g)    force-transfer operator = g_disp + rigid injection
                               rows for boxes with no structural coupling
    """
    g_slope:    FloatArray
    g_disp:     FloatArray
    g_load:     FloatArray
    g_cp:       FloatArray
    covered:    list[bool]
    injections: list[LoadInjection]


def build_spline_operators(
    bulk: BulkData,
    boxes: list[AeroBox],
    grid_index: dict[int, int],
    id_to_k: Optional[dict[int, int]] = None,
) -> Optional[SplineOperators]:
    """Build g_slope / g_disp / g_load from the BDF spline cards.

    ``g_disp`` is the pure kinematic interpolation: boxes with no structural
    coupling (LOADINJ-declared or uncovered) keep zero rows, so displacement
    recovery never invents motion the deck did not declare.  ``g_load`` is the
    operator every force transfer uses; it adds rigid-load rows for exactly
    those boxes at a master grid (LOADINJ field 5, else the SUPORT grid), so
    their aerodynamic force reaches the trim force balance and the load export
    instead of vanishing (Step 64 / DEF-M1).

    ``g_slope`` deliberately stays zero for injected boxes: they load the
    structure but take no downwash from it — the LOADINJ contract.

    Returns None when no spline cards are present.

    Raises ValueError if:
      - A box is covered by more than one spline
      - A SPLINE2 SET1 has fewer than 2 grids
      - A SPLINE2 has DZ < 0 or DTOR <= 0 (refused at parse, #75), its CID y-axis is
        normal to the panel, or its boxes are not in one plane (#74)
      - A named injection master GRID is not in the structural model
    Issues UserWarning if:
      - A SPLINE2 / LOADINJ / BODYATT box range contains no boxes
      - Any box has no spline coverage (g_slope / g_disp rows will be zero)
      - Injection has no master grid (no LOADINJ GRID field and no SUPORT) —
        those box forces stay dropped
      - The model has several SUPORT grids (the first is used)
      - A box collocation point extrapolates >10% beyond the SET1 span range
    """
    has_splines = bool(bulk.spline2s or bulk.attaches or bulk.spline0s)
    if not has_splines:
        return None

    n_k = len(boxes)
    n_g = 6 * len(grid_index)
    g_slope = np.zeros((n_k, n_g))
    g_disp  = np.zeros((3 * n_k, n_g))
    g_cp    = np.zeros((n_k, n_g))
    covered = [False] * n_k

    # ``build_aero_model`` passes the map it already built and validated; the
    # default keeps standalone callers (and tests) working.
    if id_to_k is None:
        id_to_k = build_box_id_map(boxes)

    for sp in bulk.spline2s.values():
        _build_spline2_block(sp, bulk, boxes, grid_index, id_to_k, covered, g_slope, g_disp,
                             g_cp)
    on_spline2 = np.array(covered, dtype=bool)

    for attach in bulk.attaches.values():
        _build_attach_rows(attach, bulk, boxes, grid_index, id_to_k, covered, g_slope, g_disp)

    # LOADINJ boxes, grouped by the master grid that carries their load
    pending: list[tuple[list[int], int, str]] = []   # (box_ks, requested_gid, source)
    for sp0 in bulk.spline0s.values():
        gks = _register_spline0(sp0, boxes, id_to_k, covered)
        if gks:
            pending.append((gks, sp0.grid, f"LOADINJ {sp0.eid}"))

    # Warn on un-splined boxes; they are injected on the default master too
    unsplined = [gk for gk, is_covered in enumerate(covered) if not is_covered]
    for gk in unsplined:
        box = boxes[gk]
        warnings.warn(
            f"Box k={gk} (CAERO1 {box.caero_eid}, "
            f"i_span={box.i_span}, j_chord={box.j_chord}) "
            f"has no spline coverage — g_slope / g_disp rows are zero",
            UserWarning,
            stacklevel=2,
        )
    if unsplined:
        pending.append((unsplined, 0, "UNSPLINED"))

    # Control-point plunge of the boxes no SPLINE2 carries: they move as rigid bodies
    # (BODYATT) or not at all, so it is the ¼-chord displacement along the normal less the
    # incidence times the distance from the ¼-chord point to the control point.
    rigid = np.flatnonzero(~on_spline2)
    if rigid.size:
        normal = np.array([boxes[k].normal for k in rigid], dtype=float)
        aft = np.array([boxes[k].colloc[0] - boxes[k].force_point[0] for k in rigid])
        quarter = np.einsum("bc,bcg->bg", normal, g_disp.reshape(len(boxes), 3, -1)[rigid])
        g_cp[rigid] = quarter - aft[:, np.newaxis] * g_slope[rigid]

    g_load = g_disp.copy()
    injections: list[LoadInjection] = []
    default_master: Optional[int] = None
    default_resolved = False

    for box_ks, requested_gid, source in pending:
        master_gid = requested_gid
        if not master_gid:
            if not default_resolved:
                default_master = _resolve_default_master(bulk, grid_index)
                default_resolved = True
            if default_master is None:
                warnings.warn(
                    f"{source}: no master grid for load injection (no GRID field "
                    "and no SUPORT grid) — the aerodynamic force of "
                    f"{len(box_ks)} box(es) is dropped from the structural load "
                    "path.  Name a GRID on the LOADINJ card or add a SUPORT.",
                    UserWarning,
                    stacklevel=2,
                )
                continue
            master_gid = default_master
        _build_injection_rows(
            box_ks, master_gid, bulk, boxes, grid_index, g_load, source
        )
        injections.append(
            LoadInjection(master_grid=master_gid, boxes=list(box_ks), source=source)
        )

    return SplineOperators(
        g_slope=g_slope,
        g_disp=g_disp,
        g_load=g_load,
        g_cp=g_cp,
        covered=covered,
        injections=injections,
    )


def build_g_spline(
    bulk: BulkData,
    boxes: list[AeroBox],
    grid_index: dict[int, int],
) -> tuple[Optional[FloatArray], Optional[FloatArray]]:
    """Kinematic spline operators only — see ``build_spline_operators``.

    Returns (g_slope, g_disp), or (None, None) when no spline cards are
    present.  Force transfer must use ``SplineOperators.g_load`` instead of
    ``g_disp`` (Step 64): this wrapper drops the load-injection rows and is
    kept for callers that only need the kinematics.
    """
    ops = build_spline_operators(bulk, boxes, grid_index)
    if ops is None:
        return None, None
    return ops.g_slope, ops.g_disp
