"""SOL 103 normal modes solver."""

import warnings

from typing import Optional, Union, cast

import numpy as np
import scipy.linalg
import scipy.sparse
import scipy.sparse.linalg

from sbeam.model.bulk_data import BulkData
from sbeam.parser.case_control import SubcaseControl
from sbeam.assembly.stiffness import (
    assemble_global_stiffness,
    check_spc_enforced_displacements,
)
from sbeam.assembly.mass_matrix import assemble_global_mass
from sbeam.assembly.load_vector import build_grid_index
from sbeam.assembly.reduction import reduce_to_aset
from sbeam.results.results import Sol103Result
from sbeam.types import BoolArray, FloatArray, IntArray, SparseMatrix
from sbeam.model.load import Eigrl


_DENSE_THRESHOLD = 1200  # n_free <= this → use dense eigh (200 elements × 6 DOFs)
_NEG_EIGENVALUE_TOL = -1.0  # rad²/s²; eigenvalues below this suggest a mechanism

# A DOF is massless (and statically condensed out before the eigensolve) when
# its mass diagonal and row are this small relative to the largest mass diagonal.
_MASSLESS_TOL = 1e-12
# The massless stiffness partition K_oo holds a mechanism when its smallest
# eigenvalue is this small relative to its largest.
_MECHANISM_REL_TOL = 1e-12


class MasslessMechanismError(ValueError):
    """The massless DOFs include a mechanism: no mass and no stiffness.

    ``local_dofs`` are the offending indices into the matrices given to
    ``condense_massless``; the caller that knows the DOF map names the grids
    (``name_dofs``).
    """

    def __init__(self, local_dofs: list[int]) -> None:
        self.local_dofs = local_dofs
        super().__init__(
            f"{len(local_dofs)} massless DOF(s) have no stiffness either (a mechanism "
            f"with no mass): matrix indices {local_dofs}. Add mass or constrain them.")


def name_dofs(local_dofs: list[int], free_dofs: list[int], grid_index: dict[int, int]) -> str:
    """'GRID 6 component 4, ...' for a-set indices, through the a-set → g-set map."""
    gid_of = {idx: gid for gid, idx in grid_index.items()}
    return ", ".join(
        f"GRID {gid_of[free_dofs[i] // 6]} component {free_dofs[i] % 6 + 1}"
        for i in local_dofs)


def _massless_mask(M: Union[FloatArray, SparseMatrix]) -> BoolArray:
    """True for each DOF whose mass diagonal and whole row are zero to _MASSLESS_TOL."""
    if isinstance(M, np.ndarray):
        diag = np.abs(np.diag(M))
        row_norm = np.abs(M).max(axis=1) if M.size else diag
    else:
        diag = np.abs(M.diagonal())
        row_norm = np.asarray(abs(M).max(axis=1).todense()).ravel() if M.shape[0] else diag
    max_diag = float(diag.max()) if diag.size else 0.0
    if max_diag <= 0.0:
        raise ValueError(
            "The mass matrix of the free DOFs is entirely zero: the model has no mass.")
    tol = _MASSLESS_TOL * max_diag
    return (diag <= tol) & (row_norm <= tol)


def condense_massless(K: FloatArray, M: FloatArray) -> tuple[FloatArray, IntArray]:
    """Static (Guyan) condensation of the massless DOFs: the single owner (#94).

    A model whose mass is all in CONM2s (no CBAR ``rho``, no rotary inertia)
    leaves DOFs with no mass at all, so M is singular.  Giving those DOFs a tiny
    mass instead creates artificial modes whose eigenvalues are ~1e12 times the
    stiffness-to-mass ratio of the model, and a dense eigensolve resolves an
    eigenvalue only to machine precision times the largest one: the lowest
    physical modes are then lost in round-off (0.26 Hz printed for a 0.356 Hz
    cantilever; a free plunge mode at 0.06 Hz).  The eigenvectors also carry
    ``O(1/sqrt(eps))`` amplitudes on the massless DOFs.

    Condensing is exact, not an approximation: with no mass on those DOFs their
    equations are purely static, ``u_o = -K_oo^-1 K_om u_m``, at every
    frequency.  The transformation contains the rigid-body vectors exactly
    (they are strain-free, so ``K u_r = 0`` implies the same static relation).

    Returns:
        (T_cond, m_dofs) — ``T_cond`` is (n, n_m) mapping the retained
        mass-carrying DOFs to all DOFs; identity when nothing is massless.

    Raises:
        MasslessMechanismError: K_oo is singular.
        ValueError: the mass matrix is entirely zero.
    """
    n = K.shape[0]
    massless = _massless_mask(M)
    m_dofs = np.where(~massless)[0]
    o_dofs = np.where(massless)[0]
    if o_dofs.size == 0:
        return np.eye(n), m_dofs

    K_oo = K[np.ix_(o_dofs, o_dofs)]
    K_om = K[np.ix_(o_dofs, m_dofs)]
    lam, vec = scipy.linalg.eigh(0.5 * (K_oo + K_oo.T))
    null = lam <= _MECHANISM_REL_TOL * max(float(lam[-1]), 0.0)
    if null.any():
        weight = np.abs(vec[:, null]).max(axis=1)
        raise MasslessMechanismError(
            [int(d) for d in o_dofs[weight > 1e-6 * weight.max()]])
    G = -np.linalg.solve(K_oo, K_om)

    T_cond = np.zeros((n, m_dofs.size))
    T_cond[m_dofs, :] = np.eye(m_dofs.size)
    T_cond[o_dofs, :] = G
    return T_cond, m_dofs


def solve_modes(
    K_free: Union[FloatArray, SparseMatrix], M_free: Union[FloatArray, SparseMatrix],
    eigrl: Optional[Eigrl], force_dense: bool = False,
) -> tuple[FloatArray, FloatArray]:
    """Solve generalised eigenvalue problem K phi = lambda M phi.

    Returns (frequencies_hz, eigenvectors) where eigenvectors has shape
    (n_free_dofs, n_modes) normalised according to eigrl.norm.

    K_free and M_free may be sparse CSR matrices or dense ndarrays.
    force_dense=True bypasses eigsh (required for free-free models where K is
    singular and the shift-invert factorisation would fail).

    Massless DOFs are statically condensed out before the eigensolve
    (``condense_massless``) and the shapes expanded back, so the eigenvectors
    keep all n_free rows.  A model has only as many modes as it has
    mass-carrying DOFs: when ND asks for more, the modes that exist are
    returned with a warning.
    """
    n = K_free.shape[0]
    if _massless_mask(M_free).any():
        return _solve_modes_condensed(K_free, M_free, eigrl)
    # No EIGRL card (an internal all-modes basis solve): every mode, MASS-normalised.
    nd = n if eigrl is None or eigrl.nd is None else eigrl.nd
    nd = min(nd, n)
    norm = "MASS" if eigrl is None else eigrl.norm

    if eigrl is not None and (eigrl.v1 is not None or eigrl.v2 is not None):
        # The parser refuses V1/V2 (#70); this covers an Eigrl built in memory
        raise ValueError(
            f"EIGRL {eigrl.sid}: V1/V2 frequency bounds are not supported; sbeam returns "
            "the lowest ND modes")

    # Use sparse eigsh only when the model is large enough to benefit and K is
    # well-conditioned (SPCs applied). Models at or below the old 200-element
    # limit always use the dense path for zero regression risk.
    use_dense = (
        force_dense
        or isinstance(K_free, np.ndarray)
        or n <= _DENSE_THRESHOLD
        or nd >= n  # eigsh requires k < n; fall back to eigh for all modes
    )

    if use_dense:
        K_arr = K_free if isinstance(K_free, np.ndarray) else K_free.toarray()
        M_arr = M_free if isinstance(M_free, np.ndarray) else M_free.toarray()
        return _solve_modes_dense(K_arr, M_arr, nd, norm)
    else:
        # cast: use_dense is True whenever K_free is dense, so this branch is
        # only reached with sparse operands (M_free follows K_free by construction).
        return _solve_modes_sparse(
            cast(SparseMatrix, K_free), cast(SparseMatrix, M_free), nd, n, norm)


def _solve_modes_condensed(
    K_free: Union[FloatArray, SparseMatrix], M_free: Union[FloatArray, SparseMatrix],
    eigrl: Optional[Eigrl],
) -> tuple[FloatArray, FloatArray]:
    """Eigensolve on the mass-carrying DOFs; shapes expanded to every free DOF."""
    K_arr = K_free if isinstance(K_free, np.ndarray) else K_free.toarray()
    M_arr = M_free if isinstance(M_free, np.ndarray) else M_free.toarray()
    T_cond, _m_dofs = condense_massless(K_arr, M_arr)
    n, n_m = T_cond.shape
    K_red = T_cond.T @ K_arr @ T_cond
    M_red = T_cond.T @ M_arr @ T_cond
    K_red = 0.5 * (K_red + K_red.T)
    M_red = 0.5 * (M_red + M_red.T)

    nd = n_m if eigrl is None or eigrl.nd is None else eigrl.nd
    if nd > n_m:
        assert eigrl is not None
        warnings.warn(
            f"EIGRL {eigrl.sid}: ND = {nd} modes requested, but the model has only "
            f"{n_m} mass-carrying free DOFs ({n - n_m} massless DOFs are statically "
            f"condensed); {n_m} modes are returned.",
            stacklevel=3,
        )
        nd = n_m
    # MASS here; MAX is applied below on the expanded shape, whose largest
    # component may sit on a massless DOF.
    freqs_hz, phi_red = _solve_modes_dense(K_red, M_red, nd, "MASS")
    phi = T_cond @ phi_red
    if eigrl is not None and eigrl.norm == "MAX":
        _normalise_max(phi)
    return freqs_hz, phi


def _solve_modes_dense(
    K_arr: FloatArray, M_arr: FloatArray, nd: int, norm: str
) -> tuple[FloatArray, FloatArray]:
    """Dense generalised eigensolver (scipy.linalg.eigh).

    scipy.linalg.eigh solves K x = lambda M x, returning eigenvalues in ascending order.
    With b=M_arr the returned eigenvectors are M-normalised: phi^T M phi = I.
    M_arr is positive definite: ``solve_modes`` condenses massless DOFs out first.
    """
    eigenvalues, eigenvectors = scipy.linalg.eigh(K_arr, b=M_arr)

    eigenvalues = eigenvalues[:nd]
    eigenvectors = eigenvectors[:, :nd]
    return _postprocess_modes(eigenvalues, eigenvectors, norm)


def _solve_modes_sparse(
    K_csr: SparseMatrix, M_csr: SparseMatrix, nd: int, n: int, norm: str
) -> tuple[FloatArray, FloatArray]:
    """Sparse generalised eigensolver (scipy.sparse.linalg.eigsh, shift-invert σ=0).

    Falls back to dense eigh on ArpackNoConvergence.  M_csr is positive
    definite: ``solve_modes`` sends a model with massless DOFs to the condensed
    dense path.
    """
    k = min(nd, n - 1)  # eigsh requires k < n
    try:
        eigenvalues, eigenvectors = scipy.sparse.linalg.eigsh(
            K_csr, k=k, M=M_csr, sigma=0.0, which="LM"
        )
        sort_idx = np.argsort(eigenvalues)
        eigenvalues = eigenvalues[sort_idx]
        eigenvectors = eigenvectors[:, sort_idx]
    except scipy.sparse.linalg.ArpackNoConvergence:
        warnings.warn("eigsh failed to converge; falling back to dense eigh for this model")
        return _solve_modes_dense(K_csr.toarray(), M_csr.toarray(), nd, norm)

    return _postprocess_modes(eigenvalues, eigenvectors, norm)


def _postprocess_modes(
    eigenvalues: FloatArray, eigenvectors: FloatArray, norm: str
) -> tuple[FloatArray, FloatArray]:
    """Convert eigenvalues to Hz and apply MAX normalisation if requested."""
    neg_mask = eigenvalues < _NEG_EIGENVALUE_TOL
    if neg_mask.any():
        n_neg = int(neg_mask.sum())
        warnings.warn(
            f"{n_neg} eigenvalue(s) below {_NEG_EIGENVALUE_TOL} rad²/s² before clipping; "
            "model may have a mechanism or missing constraint — check SPC cards and connectivity.",
            stacklevel=2,
        )
    freqs_hz = np.sqrt(np.maximum(eigenvalues, 0.0)) / (2.0 * np.pi)
    if norm == "MAX":
        _normalise_max(eigenvectors)
    return freqs_hz, eigenvectors


def _normalise_max(eigenvectors: FloatArray) -> None:
    """Scale each column in place so its largest component is 1."""
    for i in range(eigenvectors.shape[1]):
        max_val = np.max(np.abs(eigenvectors[:, i]))
        if max_val > 0.0:
            eigenvectors[:, i] /= max_val


def run_sol103(bulk: BulkData, subcase: SubcaseControl) -> Sol103Result:
    """Run SOL 103 normal modes analysis for a single subcase.

    Returns a Sol103Result with frequencies, full-DOF mode shapes, and eigenvalues.
    """
    grid_index = build_grid_index(bulk)
    n_dofs = 6 * len(grid_index)

    K = assemble_global_stiffness(bulk)
    M = assemble_global_mass(bulk, subcase.massset_sid)

    spc_sid = subcase.spc_sid
    method_sid = subcase.method_sid

    if spc_sid is not None:
        check_spc_enforced_displacements(bulk, spc_sid)

    if method_sid is None:
        raise ValueError("SOL 103 subcase requires a METHOD (EIGRL) card")

    eigrl = bulk.eigrls[method_sid]

    # Free-free models (no SPC) have a singular K; eigsh shift-invert would fail
    # trying to factorise it. Force the dense path in that case.
    force_dense = spc_sid is None

    # RBE3/RBAR-then-SPC reduction to the free a-set (shared path, Step 59).
    # With dependent DOFs T.T @ K_csr @ T densifies (NumPy @ semantics) and
    # solve_modes dispatches to the dense path; without them K stays sparse.
    red = reduce_to_aset(bulk, grid_index, spc_sid)
    K_free = red.reduce_matrix(K)
    M_free = red.reduce_matrix(M)
    try:
        freqs_hz, phi_free = solve_modes(K_free, M_free, eigrl, force_dense=force_dense)
    except MasslessMechanismError as exc:
        raise ValueError(
            "SOL 103: these DOFs have neither mass nor stiffness (a mechanism with no "
            f"mass): {name_dofs(exc.local_dofs, red.free_dofs, grid_index)}. "
            "Add mass or constrain them.") from exc
    n_modes = len(freqs_hz)
    gen_masses = np.array([
        float((M_free @ phi_free[:, i]) @ phi_free[:, i]) for i in range(n_modes)
    ])
    if red.dep_dofs:
        # Expand through T so RBAR/RBE3 slave DOFs follow their masters.
        phi_red = np.zeros((red.n_red, n_modes))
        phi_red[red.free_local, :] = phi_free
        full_phi = red.T @ phi_red
    else:
        full_phi = np.zeros((n_dofs, n_modes))
        full_phi[red.free_dofs, :] = phi_free

    eigenvalues = (2.0 * np.pi * freqs_hz) ** 2

    return Sol103Result(
        frequencies_hz=freqs_hz,
        mode_shapes=full_phi,
        eigenvalues=eigenvalues,
        generalized_masses=gen_masses,
        phi_free=phi_free,
        free_dofs=red.free_dofs,
        K_free=K_free,
        M_free=M_free,
        massset_sid=subcase.massset_sid,
    )
