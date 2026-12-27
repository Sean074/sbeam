"""SOL 103 normal modes solver."""

import warnings

from typing import Any, Optional, Union, cast

import numpy as np
from numpy.typing import NDArray
import scipy.linalg
import scipy.sparse
import scipy.sparse.csgraph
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
from sbeam.types import FloatArray, SparseMatrix
from sbeam.model.load import Eigrl


_DENSE_THRESHOLD = 1200  # n_free <= this → use dense eigh (200 elements × 6 DOFs)
_NEG_EIGENVALUE_TOL = -1.0  # rad²/s²; eigenvalues below this suggest a mechanism

# A direction is massless (and statically condensed out before the eigensolve) when its
# eigenvalue is below this in its mass block scaled by ``AsetReduction.mass_scale``, where
# a mass is of order one and round-off is ~1e-14 whatever the units.  An eigenvalue below
# minus this is a negative mass, which is refused.
_NULL_DIRECTION_TOL = 1e-12
# A block too large for the dense check is screened by its sparse LU pivots; one this
# small sends it to the dense check, so a false alarm costs time and nothing else.
_PIVOT_SCREEN_TOL = 1e-9
# The stiffness of the massless directions holds a mechanism when it has an eigenvalue
# below this, scaled as in ``_condense``: a stiffness is of order one, round-off ~1e-16.
_MECHANISM_REL_TOL = 1e-12


class MassMatrixError(ValueError):
    """The mass matrix has a direction no eigensolve can use.

    ``local_dofs`` are the offending indices into the matrices given to the solver;
    the caller that knows the DOF map names the grids (``named``).
    """

    problem = ""
    advice = ""

    def __init__(self, local_dofs: list[int]) -> None:
        self.local_dofs = local_dofs
        super().__init__(f"{self.problem}: matrix indices {local_dofs}. {self.advice}")

    def named(self, where: str, free_dofs: list[int], grid_index: dict[int, int]) -> ValueError:
        """The same error with grids and components in place of matrix indices."""
        return ValueError(
            f"{where}: {self.problem}: "
            f"{name_dofs(self.local_dofs, free_dofs, grid_index)}. {self.advice}")


class MasslessMechanismError(MassMatrixError):
    """A massless motion has no stiffness either: a mechanism with no mass."""

    problem = ("these DOFs have a motion with neither mass nor stiffness (a mechanism "
               "with no mass)")
    advice = "Add mass or constrain them."


class NegativeMassError(MassMatrixError):
    """The mass matrix is negative along some direction, which no body's is."""

    problem = "the mass matrix is negative for a motion of these DOFs"
    advice = "Check the masses and the products of inertia of the CONM2s there."


def name_dofs(local_dofs: list[int], free_dofs: list[int], grid_index: dict[int, int]) -> str:
    """'GRID 6 component 4, ...' for a-set indices, through the a-set → g-set map."""
    gid_of = {idx: gid for gid, idx in grid_index.items()}
    return ", ".join(
        f"GRID {gid_of[free_dofs[i] // 6]} component {free_dofs[i] % 6 + 1}"
        for i in local_dofs)


def _block_is_regular(block: SparseMatrix) -> bool:
    """Whether a large scaled mass block is positive definite, from its LU pivots.

    With no pivoting the pivots are those of LDL^T, whose signs are the inertia of the
    block.  False means "look closer", not "singular".
    """
    try:
        lu = scipy.sparse.linalg.splu(
            block.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
            options={"SymmetricMode": True})
    except RuntimeError:   # "Factor is exactly singular"
        return False
    return float(lu.U.diagonal().min()) > _PIVOT_SCREEN_TOL


def mass_directions(
    M: Union[FloatArray, SparseMatrix], mass_scale: Optional[FloatArray] = None,
) -> Optional[tuple[FloatArray, FloatArray]]:
    """The directions with mass and those without: (R, N), or None when M is regular.

    M is singular along a DOF that carries no mass at all (a zero row, #94), and along
    a direction that is no single DOF (#158): an offset CONM2 with no rotary inertia is
    a point mass, and the three rotations about that point, each a rotation of the grid
    with a translation, move no mass.  The grid's six mass diagonals are then not zero.

    ``M N = 0``, and the columns of [R | N] are a basis of all motions.  M is taken
    apart into its connected blocks, so a null direction names only the grids it moves.
    Each block is scaled by ``mass_scale`` before its rank is read, which makes the
    answer independent of the length and mass units.  A regular block keeps the unit
    vectors of its DOFs.

    Args:
        M:          mass matrix of the free DOFs.
        mass_scale: ``AsetReduction.mass_scale`` of the same reduction.  None takes M's
                    own diagonal, which is right only for a matrix with no small
                    diagonal left by cancellation: a small offset component leaves one,
                    and scaling it to one makes its round-off look like mass (#159).

    Raises:
        NegativeMassError: M has a negative eigenvalue.
        ValueError: M is entirely zero.
    """
    size = np.abs(M.diagonal()) if mass_scale is None else mass_scale
    is_null = size <= 0.0
    if is_null.all():
        raise ValueError(
            "The mass matrix of the free DOFs is entirely zero: the model has no mass.")
    m_dofs = np.where(~is_null)[0]
    M_csr = scipy.sparse.csr_matrix(M)
    # A product of inertia beside a zero moment: no body, and not a massless DOF either.
    coupled = np.asarray(abs(M_csr).sum(axis=1)).ravel() > 0.0
    if (is_null & coupled).any():
        raise NegativeMassError([int(d) for d in np.where(is_null & coupled)[0]])
    scale = 1.0 / np.sqrt(size[m_dofs])
    S = scipy.sparse.diags(scale)
    M_unit = (S @ M_csr[m_dofs, :][:, m_dofs] @ S).tocsr()
    M_unit.eliminate_zeros()

    n_blocks, label = scipy.sparse.csgraph.connected_components(M_unit, directed=False)
    order = np.argsort(label, kind="stable")
    singular_blocks = []
    for local in np.split(order, np.cumsum(np.bincount(label, minlength=n_blocks))[:-1]):
        block = M_unit[local, :][:, local]
        if local.size > _DENSE_THRESHOLD and _block_is_regular(block):
            continue
        lam, vec = scipy.linalg.eigh(block.toarray())
        tol = _NULL_DIRECTION_TOL * max(float(lam[-1]), 1.0)
        negative = lam < -tol
        if negative.any():
            raise NegativeMassError(_moving_dofs(vec[:, negative], m_dofs[local]))
        n_null = int((lam <= tol).sum())
        if n_null:
            shapes = scale[local][:, None] * vec
            singular_blocks.append((m_dofs[local], n_null, shapes / np.abs(shapes).max(axis=0)))

    if not singular_blocks and not is_null.any():
        return None
    basis = np.eye(M.shape[0])
    for dofs, n_null, shapes in singular_blocks:
        basis[np.ix_(dofs, dofs)] = shapes       # ascending eigenvalue: null ones first
        is_null[dofs[:n_null]] = True
    return basis[:, ~is_null], basis[:, is_null]


def _moving_dofs(shapes: FloatArray, dofs: NDArray[Any]) -> list[int]:
    """The DOFs that take part in any of the columns of ``shapes``."""
    weight = np.abs(shapes).max(axis=1)
    return [int(d) for d in dofs[weight > 1e-6 * weight.max()]]


def condense_massless(
    K: FloatArray, M: FloatArray, mass_scale: Optional[FloatArray] = None,
) -> FloatArray:
    """Static condensation of the massless directions: the single owner (#94, #158).

    A model whose mass is all in CONM2s (no CBAR ``rho``, no rotary inertia)
    leaves motions with no mass at all (``mass_directions``), so M is singular.
    Giving them a tiny mass instead creates artificial modes whose eigenvalues are
    ~1e12 times the stiffness-to-mass ratio of the model, and a dense eigensolve
    resolves an eigenvalue only to machine precision times the largest one: the lowest
    physical modes are then lost in round-off (0.26 Hz printed for a 0.356 Hz
    cantilever; a free plunge mode at 0.06 Hz).  The eigenvectors also carry
    ``O(1/sqrt(eps))`` amplitudes on the massless DOFs.

    Condensing is exact, not an approximation.  With u = R a + N b and M N = 0, the
    equations along N are purely static, ``b = -(N^T K N)^-1 N^T K R a``, at every
    frequency (04_modal_model.md Eq. 6).  The transformation contains the rigid-body
    vectors exactly (they are strain-free, so ``K u_r = 0`` implies the same static
    relation).

    Returns:
        T_cond, (n, n_m): maps the n_m mass-carrying coordinates to all DOFs; identity
        when nothing is massless.

    Raises:
        MasslessMechanismError: a massless motion has no stiffness.
        NegativeMassError: M has a negative eigenvalue.
        ValueError: the mass matrix is entirely zero.
    """
    directions = mass_directions(M, mass_scale)
    if directions is None:
        return np.eye(K.shape[0])
    return _condense(K, *directions)


def _condense(K: FloatArray, R: FloatArray, N: FloatArray) -> FloatArray:
    """R - N (N^T K N)^-1 N^T K R, for the directions of ``mass_directions``.

    N^T K N is scaled by ``diag(|N|^T |K| |N|)``, the stiffness of each direction before
    its terms cancel.  A mechanism is a cancellation, so it is small against that number,
    and the ratio does not depend on the units (#159).
    """
    K_n = N.T @ K
    K_nn = K_n @ N
    N_abs = np.abs(N)
    size = ((np.abs(K) @ N_abs) * N_abs).sum(axis=0)
    s = 1.0 / np.sqrt(np.where(size > 0.0, size, 1.0))
    K_unit = s[:, None] * (0.5 * (K_nn + K_nn.T)) * s
    lam, vec = scipy.linalg.eigh(K_unit)
    null = lam <= _MECHANISM_REL_TOL * max(float(lam[-1]), 1.0)
    if null.any():
        raise MasslessMechanismError(
            _moving_dofs(N @ (s[:, None] * vec[:, null]), np.arange(K.shape[0])))
    # Twice, the standard re-orthogonalization: for an offset near round-off a column of
    # R is almost a column of N, and one pass leaves the few digits that did not cancel.
    T_cond = R
    for _ in range(2):
        T_cond = T_cond - N @ (s[:, None] * np.linalg.solve(K_unit, s[:, None] * (K_n @ T_cond)))
    return T_cond


def solve_modes(
    K_free: Union[FloatArray, SparseMatrix], M_free: Union[FloatArray, SparseMatrix],
    eigrl: Optional[Eigrl], force_dense: bool = False,
    mass_scale: Optional[FloatArray] = None,
) -> tuple[FloatArray, FloatArray]:
    """Solve generalised eigenvalue problem K phi = lambda M phi.

    Returns (frequencies_hz, eigenvectors) where eigenvectors has shape
    (n_free_dofs, n_modes) normalised according to eigrl.norm.

    K_free and M_free may be sparse CSR matrices or dense ndarrays.
    force_dense=True bypasses eigsh (required for free-free models where K is
    singular and the shift-invert factorisation would fail).

    mass_scale is ``AsetReduction.mass_scale`` of the reduction that made M_free; leave
    it out only for matrices that do not come from grids (``mass_directions``).

    Massless directions are statically condensed out before the eigensolve
    (``condense_massless``) and the shapes expanded back, so the eigenvectors
    keep all n_free rows.  A model has only as many modes as M has rank: when ND
    asks for more, the modes that exist are returned with a warning.
    """
    n = K_free.shape[0]
    directions = mass_directions(M_free, mass_scale)
    if directions is not None:
        return _solve_modes_condensed(K_free, M_free, eigrl, *directions)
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
    eigrl: Optional[Eigrl], R: FloatArray, N: FloatArray,
) -> tuple[FloatArray, FloatArray]:
    """Eigensolve on the mass-carrying directions R; shapes expanded to every free DOF."""
    K_arr = K_free if isinstance(K_free, np.ndarray) else K_free.toarray()
    M_arr = M_free if isinstance(M_free, np.ndarray) else M_free.toarray()
    T_cond = _condense(K_arr, R, N)
    n, n_m = T_cond.shape
    K_red = T_cond.T @ K_arr @ T_cond
    M_red = R.T @ M_arr @ R      # M N = 0: what T_cond adds to R would add only round-off
    K_red = 0.5 * (K_red + K_red.T)
    M_red = 0.5 * (M_red + M_red.T)

    nd = n_m if eigrl is None or eigrl.nd is None else eigrl.nd
    if nd > n_m:
        assert eigrl is not None
        warnings.warn(
            f"EIGRL {eigrl.sid}: ND = {nd} modes requested, but the model has only "
            f"{n_m} mass-carrying free DOFs or directions ({n - n_m} massless ones are "
            f"statically condensed); {n_m} modes are returned.",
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
    M_arr is positive definite: ``solve_modes`` condenses massless directions out first.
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
    definite: ``solve_modes`` sends a model with massless directions to the condensed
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
        freqs_hz, phi_free = solve_modes(
            K_free, M_free, eigrl, force_dense=force_dense, mass_scale=red.mass_scale(M))
    except MassMatrixError as exc:
        raise exc.named("SOL 103", red.free_dofs, grid_index) from exc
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
