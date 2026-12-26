"""Tests for Step 15: SOL 103 eigenvalue solver."""

import math
import warnings

import numpy as np
import pytest

from sbeam.model.grid import Grid
from sbeam.model.element import Cbar
from sbeam.model.property import Pbar
from sbeam.model.material import Mat1
from sbeam.model.mass import Conm2
from sbeam.model.load import Eigrl
from sbeam.model.bulk_data import BulkData
from sbeam.parser.case_control import CaseControl, SubcaseControl
from sbeam.assembly.stiffness import assemble_global_stiffness, get_spc_dofs, apply_spcs
from sbeam.assembly.mass_matrix import assemble_global_mass
from sbeam.assembly.load_vector import build_grid_index
from sbeam.model.element import Rbe3
import scipy.sparse.linalg

from sbeam.solver.sol103 import (
    solve_modes,
    run_sol103,
    _postprocess_modes,
    _solve_modes_dense,
    _solve_modes_sparse,
    _NEG_EIGENVALUE_TOL,
)


# ---- Model parameters -------------------------------------------------------

E = 2.0e11
G = 7.692e10
rho = 7850.0
A = 0.05
I = 8.333e-4   # I1 = I2 = I
J = 1.406e-3
N_ELEM = 10
L_TOTAL = 1.0
le = L_TOTAL / N_ELEM   # element length

# Analytical frequencies
_sqrt_EI_rhoA = np.sqrt(E * I / (rho * A))
F1_CANTILEVER = (1.87510 ** 2) / (2 * np.pi) * _sqrt_EI_rhoA / L_TOTAL ** 2
F1_SS = (np.pi ** 2) / (2 * np.pi * L_TOTAL ** 2) * _sqrt_EI_rhoA


# ---- Helpers ----------------------------------------------------------------

def _make_bulk(n_elem=N_ELEM, le=le):
    """Create a straight beam BulkData with n_elem CBAR elements along x-axis."""
    bulk = BulkData()
    for i in range(n_elem + 1):
        gid = i + 1
        bulk.grids[gid] = Grid(gid=gid, x=i * le, y=0.0, z=0.0)
    bulk.pbars[10] = Pbar(pid=10, mid=100, A=A, I1=I, I2=I, J=J)
    bulk.mat1s[100] = Mat1(mid=100, E=E, G=G, nu=0.3, rho=rho)
    for eid in range(1, n_elem + 1):
        bulk.cbars[eid] = Cbar(eid=eid, pid=10, ga=eid, gb=eid + 1,
                               x1=0.0, x2=1.0, x3=0.0)
    return bulk


def _cantilever_cc(eigrl_sid=20, spc_sid=10):
    bulk = _make_bulk()
    bulk.eigrls[eigrl_sid] = Eigrl(sid=eigrl_sid, nd=4, norm="MASS")
    bulk.spc1s[spc_sid] = [
        _make_spc1(spc_sid, "123456", [1])
    ]
    cc = CaseControl(
        sol=103,
        subcases=[SubcaseControl(subcase_id=1, spc_sid=spc_sid, method_sid=eigrl_sid)],
    )
    return bulk, cc


def _make_spc1(sid, dofs, grids):
    from sbeam.model.constraint import Spc1
    return Spc1(sid=sid, c=dofs, grids=grids)


# ---- Step 15 acceptance tests -----------------------------------------------

class TestCantileverFrequency:
    def test_first_mode_within_1pct(self):
        bulk, cc = _cantilever_cc()
        result = run_sol103(bulk, cc.subcases[0])
        assert result.frequencies_hz[0] == pytest.approx(F1_CANTILEVER, rel=0.01)

    def test_mode_shapes_shape(self):
        bulk, cc = _cantilever_cc()
        result = run_sol103(bulk, cc.subcases[0])
        n_dofs = 6 * (N_ELEM + 1)
        n_modes = len(result.frequencies_hz)
        assert result.mode_shapes.shape == (n_dofs, n_modes)

    def test_eigenvalues_positive(self):
        bulk, cc = _cantilever_cc()
        result = run_sol103(bulk, cc.subcases[0])
        assert np.all(result.eigenvalues >= -1e-6)

    def test_mass_normalisation(self):
        """phi^T M_free phi == I within tolerance (MASS norm from eigh)."""
        bulk, cc = _cantilever_cc()
        grid_index = build_grid_index(bulk)
        n_dofs = 6 * len(grid_index)
        K = assemble_global_stiffness(bulk)
        M = assemble_global_mass(bulk, None)
        spc_dofs = get_spc_dofs(bulk, 10, grid_index)
        K_free, _, free_dofs = apply_spcs(K, np.zeros(n_dofs), spc_dofs)
        M_free = M[free_dofs, :][:, free_dofs]

        eigrl = bulk.eigrls[20]
        _, phi_free = solve_modes(K_free, M_free, eigrl)

        # phi^T M phi should be identity
        MPhi = M_free @ phi_free
        identity_check = phi_free.T @ MPhi
        assert np.allclose(identity_check, np.eye(phi_free.shape[1]), atol=1e-8)


class TestFreeFreeBeam:
    def test_first_six_rigid_body_modes(self):
        """Free-free beam: first 6 modes << first elastic mode (numerical rigid body)."""
        bulk = _make_bulk()
        bulk.eigrls[20] = Eigrl(sid=20, nd=10, norm="MASS")
        cc = CaseControl(
            sol=103,
            subcases=[SubcaseControl(subcase_id=1, spc_sid=None, method_sid=20)],
        )
        result = run_sol103(bulk, cc.subcases[0])
        # Rigid body modes should be < 0.1 Hz; elastic first mode is >1000 Hz for free-free
        assert np.all(result.frequencies_hz[:6] < 0.1)

    def test_seventh_mode_is_elastic(self):
        """First elastic mode (7th) must be > 1 Hz."""
        bulk = _make_bulk()
        bulk.eigrls[20] = Eigrl(sid=20, nd=10, norm="MASS")
        cc = CaseControl(
            sol=103,
            subcases=[SubcaseControl(subcase_id=1, spc_sid=None, method_sid=20)],
        )
        result = run_sol103(bulk, cc.subcases[0])
        assert result.frequencies_hz[6] > 1.0


class TestSimplySupportedFrequency:
    def test_first_mode_within_1pct(self):
        """Simply supported beam f1 = pi/(2L²) * sqrt(EI/rhoA) ± 1%."""
        bulk = _make_bulk()
        bulk.eigrls[20] = Eigrl(sid=20, nd=4, norm="MASS")
        # Left: fix Tx, Ty, Tz, Rx (DOFs 1234)
        # Right: fix Ty, Tz, Rx (DOFs 234)
        bulk.spc1s[10] = [
            _make_spc1(10, "1234", [1]),
            _make_spc1(10, "234", [N_ELEM + 1]),
        ]
        cc = CaseControl(
            sol=103,
            subcases=[SubcaseControl(subcase_id=1, spc_sid=10, method_sid=20)],
        )
        result = run_sol103(bulk, cc.subcases[0])
        assert result.frequencies_hz[0] == pytest.approx(F1_SS, rel=0.01)


class TestConm2FrequencyVerification:
    """Step 35 verification: off-axis CONM2 eigenfrequency matches analytical value.

    Model: massless single-element cantilever, length L=1.0.
    Root (GID 1): SPC 123456.
    Tip  (GID 2): SPC 12345 → only Rz (DOF 6) is free.

    With Ty_tip also fixed by SPC, the stiffness for the isolated Rz DOF is
    the direct diagonal entry from the beam stiffness matrix:
        K_Rz = K[Rz_B, Rz_B] = 4EI/L

    Mass for Rz:
        M_Rz = i33 + m * x1²    (CM inertia + parallel-axis for x-offset)

    Expected frequency:
        f = (1/2π) * sqrt(4EI / (M_Rz * L))
    """

    _E = 2.0e11
    _G = 7.692e10
    _I = 8.333e-4
    _L = 1.0

    def _bulk(self, conm2: Conm2) -> BulkData:
        bulk = BulkData()
        bulk.grids[1] = Grid(gid=1, x=0.0, y=0.0, z=0.0)
        bulk.grids[2] = Grid(gid=2, x=self._L, y=0.0, z=0.0)
        bulk.mat1s[100] = Mat1(mid=100, E=self._E, G=self._G, nu=0.3, rho=0.0)
        bulk.pbars[10] = Pbar(pid=10, mid=100, A=1e-3, I1=self._I, I2=self._I, J=1e-3)
        bulk.cbars[1] = Cbar(eid=1, pid=10, ga=1, gb=2, x1=0.0, x2=1.0, x3=0.0)
        bulk.eigrls[20] = Eigrl(sid=20, nd=1, norm="MASS")
        bulk.spc1s[10] = [
            _make_spc1(10, "123456", [1]),
            _make_spc1(10, "12345", [2]),   # tip: only Rz (DOF 6) free
        ]
        bulk.conm2s[1] = conm2
        return bulk

    def _run(self, conm2: Conm2) -> float:
        bulk = self._bulk(conm2)
        cc = CaseControl(
            sol=103,
            subcases=[SubcaseControl(subcase_id=1, spc_sid=10, method_sid=20)],
        )
        result = run_sol103(bulk, cc.subcases[0])
        return result.frequencies_hz[0]

    def test_cm_inertia_rotational_frequency(self):
        """CONM2 i33 alone: f = (1/2π) * sqrt(4EI / (J * L))."""
        J_cm = 5.0
        f = self._run(Conm2(eid=1, gid=2, cid=0, m=0.0, i33=J_cm))
        f_expected = (1.0 / (2 * np.pi)) * np.sqrt(4 * self._E * self._I / (J_cm * self._L))
        assert f == pytest.approx(f_expected, rel=0.01)

    def test_offset_parallel_axis_lowers_frequency(self):
        """x-offset adds m*d² to Rz inertia: f = (1/2π) * sqrt(4EI / ((J + m*d²) * L))."""
        J_cm = 5.0
        m = 10.0
        d = 0.5   # x1 offset along beam axis
        f_no_offset = self._run(Conm2(eid=1, gid=2, cid=0, m=m, i33=J_cm))
        f_with_offset = self._run(Conm2(eid=1, gid=2, cid=0, m=m, i33=J_cm, x1=d))
        J_total = J_cm + m * d ** 2
        f_expected = (1.0 / (2 * np.pi)) * np.sqrt(4 * self._E * self._I / (J_total * self._L))
        assert f_with_offset == pytest.approx(f_expected, rel=0.01)
        assert f_with_offset < f_no_offset


class TestSol103Errors:
    def test_missing_method_raises(self):
        """method_sid=None must raise ValueError (no EIGRL card)."""
        bulk, _ = _cantilever_cc()
        sc = SubcaseControl(subcase_id=1, spc_sid=10, method_sid=None)
        with pytest.raises(ValueError, match="METHOD"):
            run_sol103(bulk, sc)


class TestSol103WithRbe3:
    def test_rbe3_path_executes(self):
        """Exercises the dep_dofs branch (lines 82-95) in run_sol103."""
        bulk = _make_bulk()
        # RBE3: GID 2 Ty depends on GID 3 Ty — creates one dep_dof
        bulk.rbe3s[99] = Rbe3(eid=99, refgrid=2, refc="2", wt_gc=[(1.0, "2", [3])])
        bulk.eigrls[20] = Eigrl(sid=20, nd=3, norm="MASS")
        bulk.spc1s[10] = [_make_spc1(10, "123456", [1])]
        cc = CaseControl(
            sol=103,
            subcases=[SubcaseControl(subcase_id=1, spc_sid=10, method_sid=20)],
        )
        result = run_sol103(bulk, cc.subcases[0])
        assert len(result.frequencies_hz) == 3
        assert result.frequencies_hz[0] > 0.0
        assert result.mode_shapes.shape[0] == 6 * (N_ELEM + 1)


class TestMaxNormalisation:
    def test_max_component_equals_one(self):
        """MAX normalisation: each mode's maximum absolute component = 1.0."""
        bulk = _make_bulk()
        bulk.eigrls[20] = Eigrl(sid=20, nd=4, norm="MAX")
        bulk.spc1s[10] = [_make_spc1(10, "123456", [1])]
        cc = CaseControl(
            sol=103,
            subcases=[SubcaseControl(subcase_id=1, spc_sid=10, method_sid=20)],
        )
        result = run_sol103(bulk, cc.subcases[0])
        for mode in range(result.mode_shapes.shape[1]):
            phi = result.mode_shapes[:, mode]
            # max over free DOFs
            max_abs = np.max(np.abs(phi))
            assert max_abs == pytest.approx(1.0, abs=1e-10)


class TestNegativeEigenvalueWarning:
    def test_significantly_negative_eigenvalue_warns(self):
        """Eigenvalue well below threshold triggers a UserWarning."""
        eigenvalues = np.array([-50.0, 100.0, 400.0])
        eigenvectors = np.eye(3)
        with pytest.warns(UserWarning, match="mechanism"):
            freqs, _ = _postprocess_modes(eigenvalues, eigenvectors, "MASS")
        assert freqs[0] == pytest.approx(0.0)
        assert freqs[1] == pytest.approx(np.sqrt(100.0) / (2.0 * np.pi))

    def test_negative_eigenvalue_count_in_message(self):
        """Warning message reports the correct count of offending eigenvalues."""
        eigenvalues = np.array([-10.0, -5.0, 200.0])
        eigenvectors = np.eye(3)
        with pytest.warns(UserWarning, match="2 eigenvalue"):
            _postprocess_modes(eigenvalues, eigenvectors, "MASS")

    def test_small_noise_below_threshold_no_warning(self):
        """Eigenvalues between _NEG_EIGENVALUE_TOL and 0 are clipped silently."""
        eigenvalues = np.array([_NEG_EIGENVALUE_TOL + 0.5, 0.0, 100.0])
        eigenvectors = np.eye(3)
        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            freqs, _ = _postprocess_modes(eigenvalues, eigenvectors, "MASS")
        assert freqs[0] == pytest.approx(0.0)
        assert freqs[1] == pytest.approx(0.0)


class TestSparseEigshPath:
    """R8: Cover _solve_modes_sparse (eigsh σ=0, ArpackNoConvergence fallback).

    _DENSE_THRESHOLD is patched to 0 so every model with at least one free DOF
    takes the sparse branch regardless of its size.
    """

    def test_sparse_frequencies_match_dense(self, monkeypatch):
        """Sparse eigsh frequencies are within 1e-6 relative of dense eigh on the same K/M."""
        import sbeam.solver.sol103 as sol103_mod

        bulk, cc = _cantilever_cc()
        grid_index = build_grid_index(bulk)
        n_dofs = 6 * len(grid_index)
        K = assemble_global_stiffness(bulk)
        M = assemble_global_mass(bulk, None)
        spc_dofs = get_spc_dofs(bulk, 10, grid_index)
        K_free, _, free_dofs = apply_spcs(K, np.zeros(n_dofs), spc_dofs)
        M_free = M[free_dofs, :][:, free_dofs]
        eigrl = bulk.eigrls[20]

        freqs_dense, _ = _solve_modes_dense(
            K_free.toarray(), M_free.toarray(), eigrl.nd, eigrl.norm
        )

        monkeypatch.setattr(sol103_mod, "_DENSE_THRESHOLD", 0)
        freqs_sparse, _ = solve_modes(K_free, M_free, eigrl)

        assert freqs_sparse == pytest.approx(freqs_dense, rel=1e-6)

    def test_sparse_cantilever_analytical_frequency(self, monkeypatch):
        """Sparse path via run_sol103: cantilever first mode within 1% of analytical."""
        import sbeam.solver.sol103 as sol103_mod

        monkeypatch.setattr(sol103_mod, "_DENSE_THRESHOLD", 0)
        bulk, cc = _cantilever_cc()
        result = run_sol103(bulk, cc.subcases[0])
        assert result.frequencies_hz[0] == pytest.approx(F1_CANTILEVER, rel=0.01)

    def test_massless_dofs_leave_the_sparse_path(self, monkeypatch):
        """rho=0 beam + CONM2: the model is condensed and solved dense, whatever its size."""
        import sbeam.solver.sol103 as sol103_mod

        monkeypatch.setattr(sol103_mod, "_DENSE_THRESHOLD", 0)

        def _no_eigsh(*_args, **_kwargs):
            raise AssertionError("eigsh was called on a singular mass matrix")

        monkeypatch.setattr(scipy.sparse.linalg, "eigsh", _no_eigsh)
        bulk, cc = _tip_mass_cc(nd=2)
        result = run_sol103(bulk, cc.subcases[0])
        assert result.frequencies_hz[0] == pytest.approx(_f_tip_mass(), rel=1e-9)

    def test_sparse_arpack_no_convergence_falls_back_to_dense(self, monkeypatch):
        """ArpackNoConvergence triggers a UserWarning and falls back to dense eigh."""
        bulk, cc = _cantilever_cc()
        grid_index = build_grid_index(bulk)
        n_dofs = 6 * len(grid_index)
        K = assemble_global_stiffness(bulk)
        M = assemble_global_mass(bulk, None)
        spc_dofs = get_spc_dofs(bulk, 10, grid_index)
        K_free, _, free_dofs = apply_spcs(K, np.zeros(n_dofs), spc_dofs)
        M_free = M[free_dofs, :][:, free_dofs]
        eigrl = bulk.eigrls[20]
        n = K_free.shape[0]

        def _raise_arpack(*_args, **_kwargs):
            raise scipy.sparse.linalg.ArpackNoConvergence("test", np.array([]), np.array([]))

        monkeypatch.setattr(scipy.sparse.linalg, "eigsh", _raise_arpack)

        with pytest.warns(UserWarning, match="eigsh failed"):
            freqs, _ = _solve_modes_sparse(K_free, M_free, eigrl.nd, n, eigrl.norm)

        assert len(freqs) > 0
        assert freqs[0] == pytest.approx(F1_CANTILEVER, rel=0.01)


# ---------------------------------------------------------------------------
# Massless DOFs are statically condensed before the eigensolve (#94)
# ---------------------------------------------------------------------------

M_TIP = 10.0


def _tip_mass_cc(nd=3, norm="MASS", spc="123456"):
    """The cantilever of _make_bulk with rho = 0 and one CONM2 (no inertia) on the tip."""
    bulk = _make_bulk()
    bulk.mat1s[100] = Mat1(mid=100, E=E, G=G, nu=0.3, rho=0.0)
    bulk.conm2s[1] = Conm2(eid=1, gid=N_ELEM + 1, cid=0, m=M_TIP)
    bulk.eigrls[20] = Eigrl(sid=20, nd=nd, norm=norm)
    bulk.spc1s[10] = [_make_spc1(10, spc, [1])]
    cc = CaseControl(
        sol=103,
        subcases=[SubcaseControl(subcase_id=1, spc_sid=10, method_sid=20)],
    )
    return bulk, cc


def _f_tip_mass():
    """Massless cantilever, tip mass m: f = sqrt(3EI/(m L^3)) / 2 pi (exact: the beam
    has no mass, so the tip stiffness 3EI/L^3 and m are a single-DOF oscillator)."""
    return math.sqrt(3.0 * E * I / (M_TIP * L_TOTAL ** 3)) / (2.0 * math.pi)


class TestMasslessDofsCondensed:
    """A tiny mass on the massless DOFs (the method before #94) made artificial modes
    ~1e17 rad²/s² above the physical ones, and the dense eigensolve lost the lowest
    modes in round-off: sample/beam/beam_vib.bdf printed 0.2608 Hz for 0.3559 Hz."""

    def test_bending_pair_is_the_closed_form(self):
        bulk, cc = _tip_mass_cc()
        result = run_sol103(bulk, cc.subcases[0])
        assert result.frequencies_hz[:2] == pytest.approx(_f_tip_mass(), rel=1e-9)

    def test_axial_mode_is_the_closed_form(self):
        bulk, cc = _tip_mass_cc()
        result = run_sol103(bulk, cc.subcases[0])
        f_axial = math.sqrt(E * A / (M_TIP * L_TOTAL)) / (2.0 * math.pi)
        assert result.frequencies_hz[2] == pytest.approx(f_axial, rel=1e-9)

    def test_only_the_modes_that_exist_are_returned(self):
        """Three mass-carrying DOFs (tip T1, T2, T3) are three modes, whatever ND asks."""
        bulk, cc = _tip_mass_cc(nd=5)
        with pytest.warns(UserWarning, match=r"EIGRL 20: ND = 5 .* only 3 mass-carrying"):
            result = run_sol103(bulk, cc.subcases[0])
        assert len(result.frequencies_hz) == 3
        assert result.mode_shapes.shape[1] == 3

    def test_no_warning_when_nd_is_within_the_mass_dofs(self):
        bulk, cc = _tip_mass_cc(nd=3)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            run_sol103(bulk, cc.subcases[0])

    def test_every_mode_is_a_physical_mode(self):
        """Guard: unit generalized mass against the true M, and phi^T K phi = lambda.
        Before #94 beam_vib printed eigenvalue 2.685 beside generalized stiffness 4.9998,
        and modes with generalized mass 5e-31."""
        bulk, cc = _tip_mass_cc()
        result = run_sol103(bulk, cc.subcases[0])
        phi, K_free = result.phi_free, result.K_free
        assert phi is not None and K_free is not None
        assert result.generalized_masses == pytest.approx(1.0, rel=1e-9)
        k_gen = np.array([float((K_free @ phi[:, i]) @ phi[:, i]) for i in range(phi.shape[1])])
        assert k_gen == pytest.approx(result.eigenvalues, rel=1e-9)

    def test_massless_dofs_carry_their_static_shape(self):
        """The bending mode at mid-span follows the static cantilever curve under a tip
        load, w(x)/w(L) = (3 x^2 L - x^3) / (2 L^3): the massless DOFs are expanded,
        not left at zero."""
        bulk, cc = _tip_mass_cc()
        result = run_sol103(bulk, cc.subcases[0])
        grid_index = build_grid_index(bulk)
        tip, mid = 6 * grid_index[N_ELEM + 1], 6 * grid_index[N_ELEM // 2 + 1]
        phi = result.mode_shapes[:, 0]
        comp = 1 if abs(phi[tip + 1]) > abs(phi[tip + 2]) else 2
        x = bulk.grids[N_ELEM // 2 + 1].x
        expected = (3.0 * x ** 2 * L_TOTAL - x ** 3) / (2.0 * L_TOTAL ** 3)
        # 1e-6: modes 1-2 are a repeated root, so each carries ~1e-9 of the other plane.
        assert phi[mid + comp] / phi[tip + comp] == pytest.approx(expected, rel=1e-6)

    def test_max_normalisation_is_over_the_whole_shape(self):
        bulk, cc = _tip_mass_cc(norm="MAX")
        result = run_sol103(bulk, cc.subcases[0])
        assert np.abs(result.mode_shapes).max(axis=0) == pytest.approx(1.0, rel=1e-12)

    def test_a_massless_mechanism_is_refused_by_name(self):
        """Root torsion left free: R1 has no mass anywhere and no restraint."""
        bulk, cc = _tip_mass_cc(spc="12356")
        with pytest.raises(ValueError, match=r"neither mass nor stiffness.*GRID \d+ component 4"):
            run_sol103(bulk, cc.subcases[0])

    def test_a_model_with_no_mass_is_refused(self):
        with pytest.raises(ValueError, match="entirely zero"):
            solve_modes(np.eye(2), np.zeros((2, 2)), None)

    def test_condense_massless_is_identity_without_massless_dofs(self):
        from sbeam.solver.sol103 import condense_massless

        T_cond, m_dofs = condense_massless(np.diag([2.0, 3.0]), np.diag([1.0, 4.0]))
        assert np.array_equal(T_cond, np.eye(2))
        assert list(m_dofs) == [0, 1]
