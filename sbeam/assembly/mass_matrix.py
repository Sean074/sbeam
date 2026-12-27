"""Consistent mass matrix assembly for Euler-Bernoulli beam elements."""

from typing import Optional

import numpy as np
import scipy.sparse

from sbeam.model.element import Cbar
from sbeam.model.property import Pbar
from sbeam.model.material import Mat1
from sbeam.model.bulk_data import BulkData
from sbeam.model.grid import Grid
from sbeam.assembly.stiffness import transform_matrix, node_dofs, released_local_stiffness
from sbeam.types import FloatArray, SparseMatrix
from sbeam.assembly.coord_transform import build_transform


def local_mass(pbar: Pbar, mat1: Mat1, L: float) -> FloatArray:
    """12x12 consistent mass matrix for a CBAR element in local coordinates.

    Local DOF order per node: [Tx, Ty, Tz, Rx, Ry, Rz]
    Node A = indices 0-5, Node B = indices 6-11.
    """
    m_lin = mat1.rho * pbar.A + pbar.nsm  # mass per unit length
    c = m_lin * L / 420.0

    M = np.zeros((12, 12))

    # Axial [0, 6]
    M[0, 0] = 140 * c;  M[6, 6] = 140 * c
    M[0, 6] = 70 * c;   M[6, 0] = 70 * c

    # Bending xy-plane [v=1, θz=5, v=7, θz=11] — uses θz = dv/dx convention
    idx1 = [1, 5, 7, 11]
    M_b1 = c * np.array([
        [ 156,    22*L,    54,   -13*L],
        [ 22*L,  4*L**2,  13*L,  -3*L**2],
        [ 54,    13*L,   156,   -22*L],
        [-13*L,  -3*L**2, -22*L,  4*L**2],
    ])
    for ii, ri in enumerate(idx1):
        for jj, ci in enumerate(idx1):
            M[ri, ci] += M_b1[ii, jj]

    # Bending xz-plane [w=2, θy=4, w=8, θy=10] — uses θy = -dw/dx convention
    idx2 = [2, 4, 8, 10]
    M_b2 = c * np.array([
        [ 156,   -22*L,   54,    13*L],
        [-22*L,  4*L**2, -13*L,  -3*L**2],
        [ 54,   -13*L,  156,    22*L],
        [ 13*L,  -3*L**2, 22*L,  4*L**2],
    ])
    for ii, ri in enumerate(idx2):
        for jj, ci in enumerate(idx2):
            M[ri, ci] += M_b2[ii, jj]

    # Torsion [θx=3, θx=9] — rotational inertia from polar area moment
    I_polar = pbar.I1 + pbar.I2
    if I_polar > 0:
        c_rot = mat1.rho * I_polar * L / 6.0
        M[3, 3] = 2 * c_rot;  M[9, 9] = 2 * c_rot
        M[3, 9] = c_rot;      M[9, 3] = c_rot

    return M


def element_mass_global(
    cbar: Cbar,
    grids: dict[int, Grid],
    pbars: dict[int, Pbar],
    mat1s: dict[int, Mat1],
) -> FloatArray:
    """12x12 element mass matrix in global coordinates: T.T @ M_local @ T."""
    pbar = pbars[cbar.pid]
    mat1 = mat1s[pbar.mid]

    ga = grids[cbar.ga]
    gb = grids[cbar.gb]
    dx = np.array([gb.x - ga.x, gb.y - ga.y, gb.z - ga.z])
    L = float(np.linalg.norm(dx))

    M_local = local_mass(pbar, mat1, L)
    if cbar.pa or cbar.pb:
        # Congruent condensation with the stiffness transform (NASTRAN-95 bard.f):
        # the released DOF follows the static deflected shape.
        _, T_rel = released_local_stiffness(pbar, mat1, L, cbar.pa, cbar.pb)
        M_local = T_rel.T @ M_local @ T_rel
    T = transform_matrix(cbar, grids)

    return T.T @ M_local @ T


def assemble_global_mass(
    bulk: BulkData,
    massset_sid: Optional[int],
) -> SparseMatrix:
    """Assemble the (6N x 6N) global consistent mass matrix.

    Includes every line element (CBAR consistent mass; CROD/CONROD consistent
    translational mass, #38) and CONM2 point masses.
    CONM2 contributes the full 6x6 symmetric block: translational mass,
    offset-induced translation-rotation coupling, parallel-axis rotational
    inertia, and CM inertia tensor (I11-I33).

    ``massset_sid`` has no default: every caller states the mass case of its subcase
    (``SubcaseControl.massset_sid``), or ``None`` where it means the base mass (#157).

    ``massset_sid`` (Step 60) selects a MASSCASE payload / mass case: the
    baseline mass is scaled by the card's SCALE and the effective CONM2 set is
    the baseline set with the ADD / REPLACE / DELETE ops applied.  ``None``
    gives the baseline configuration, unchanged from pre-Step-60 behaviour.
    """
    from sbeam.model.mass_overlay import resolve_mass_case
    case = resolve_mass_case(bulk, massset_sid)

    grid_index = {gid: i for i, gid in enumerate(sorted(bulk.grids.keys()))}
    n = 6 * len(grid_index)
    rows, cols, data = [], [], []

    # Local import: elements.py builds on this module's CBAR helper.
    from sbeam.assembly.elements import iter_line_elements, line_element_mass_global

    for elem in iter_line_elements(bulk):
        M_e = line_element_mass_global(elem, bulk)
        if case.scale != 1.0:
            M_e = case.scale * M_e   # SCALE applies to the baseline structural mass
        dofs = node_dofs(elem.ga, grid_index) + node_dofs(elem.gb, grid_index)
        ii, jj = np.meshgrid(dofs, dofs, indexing="ij")
        rows.extend(ii.ravel())
        cols.extend(jj.ravel())
        data.extend(M_e.ravel())

    for conm2 in case.conm2s.values():
        if conm2.gid not in grid_index:
            continue
        idx = grid_index[conm2.gid]
        base = 6 * idx
        m = conm2.m

        # Offset vector and inertia tensor in CONM2 CID frame.  The fields are the
        # products of inertia themselves, I21 = ∫ρ x1 x2 dV, and enter the matrix
        # negated: "The negative signs for the off-diagonal terms are supplied
        # automatically" (MSC Nastran 2024.1 QRG PDF p.1449-1450, CONM2 remark 5).
        # sbeam used them unnegated until #66.
        r_cid = np.array([conm2.x1, conm2.x2, conm2.x3])
        I_cid = np.array([
            [conm2.i11, -conm2.i21, -conm2.i31],
            [-conm2.i21, conm2.i22, -conm2.i32],
            [-conm2.i31, -conm2.i32, conm2.i33],
        ])

        # Rotate to global frame when CID != 0
        if conm2.cid != 0:
            R = build_transform(conm2.cid, bulk.cord2rs)
            r = R @ r_cid
            I = R @ I_cid @ R.T
        else:
            r = r_cid
            I = I_cid

        # Build the 6×6 CONM2 block then scatter via COO
        M_c = np.zeros((6, 6))
        M_c[:3, :3] += m * np.eye(3)
        if np.linalg.norm(r) > 0.0:
            M_tr = -m * np.array([
                [0.0,   -r[2],  r[1]],
                [r[2],   0.0,  -r[0]],
                [-r[1],  r[0],  0.0],
            ])
            M_c[:3, 3:] += M_tr
            M_c[3:, :3] += M_tr.T
            # m (r.r I - r r^T), its diagonal without the cancellation of r.r - x^2 (#159)
            x, y, z = r
            M_c[3:, 3:] += m * np.array([
                [y * y + z * z, -x * y, -x * z],
                [-x * y, x * x + z * z, -y * z],
                [-x * z, -y * z, x * x + y * y],
            ])
        M_c[3:, 3:] += I

        dofs = list(range(base, base + 6))
        ii, jj = np.meshgrid(dofs, dofs, indexing="ij")
        rows.extend(ii.ravel())
        cols.extend(jj.ravel())
        data.extend(M_c.ravel())

    return scipy.sparse.coo_matrix(
        (np.array(data, dtype=float), (np.array(rows), np.array(cols))),
        shape=(n, n),
    ).tocsr()
