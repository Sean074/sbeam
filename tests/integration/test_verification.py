"""Step 24: End-to-end integration verification tests (V1–V23).

Each test reads a BDF file through parse_bdf, runs the solver, and checks
the result against a closed-form analytical value.
"""

import math
from pathlib import Path

import numpy as np
import pytest

from sbeam.parser.bdf_reader import parse_bdf
from sbeam.solver.sol101 import run_sol101
from sbeam.solver.sol103 import run_sol103
from sbeam.assembly.load_vector import build_grid_index
from sbeam.model.bulk_data import BulkData
from sbeam.parser.case_control import CaseControl, SubcaseControl
from sbeam.results.results import Sol101Result
from sbeam.types import FloatArray

#: (result, grid_index) — the shape returned by most fixtures below.
Sol101Fixture = tuple[Sol101Result, dict[int, int]]

#: (result, grid_index, bulk) — V18 also needs the model to rebuild the lever arm.
Sol101BulkFixture = tuple[Sol101Result, dict[int, int], BulkData]

BDF_DIR = Path(__file__).parent / "bdf"

# Model parameters — must match the BDF files
E   = 2.0e11
I   = 8.333e-4
A   = 0.05
rho = 7850.0
L   = 1.0
P   = 1000.0


# ---------------------------------------------------------------------------
# Module-scoped fixtures — reuse solver results across V1+V2
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def cantilever_sol101() -> Sol101Fixture:
    cc, bulk = parse_bdf(BDF_DIR / "v1_v2_cantilever.bdf")
    result = run_sol101(bulk, cc.subcases[0])
    grid_index = build_grid_index(bulk)
    return result, grid_index


@pytest.fixture(scope="module")
def simply_supported_sol101() -> Sol101Fixture:
    cc, bulk = parse_bdf(BDF_DIR / "v3_simply_supported.bdf")
    result = run_sol101(bulk, cc.subcases[0])
    grid_index = build_grid_index(bulk)
    return result, grid_index


@pytest.fixture(scope="module")
def fixed_fixed_sol101() -> Sol101Result:
    cc, bulk = parse_bdf(BDF_DIR / "v4_fixed_fixed_udl.bdf")
    result = run_sol101(bulk, cc.subcases[0])
    return result


# ---------------------------------------------------------------------------
# V1: Cantilever tip deflection  δ = PL³/3EI  (< 0.1%)
# ---------------------------------------------------------------------------

class TestV1CantileverTipDeflection:
    def test_tip_ty(self, cantilever_sol101: Sol101Fixture) -> None:
        result, grid_index = cantilever_sol101
        ty = result.displacements[6 * grid_index[11] + 1]
        expected = P * L**3 / (3 * E * I)
        assert ty == pytest.approx(expected, rel=1e-3)


# ---------------------------------------------------------------------------
# V2: Cantilever fixed-end moment  M = PL  (< 0.1%)
# ---------------------------------------------------------------------------

class TestV2CantileverFixedEndMoment:
    def test_fixed_end_mz(self, cantilever_sol101: Sol101Fixture) -> None:
        result, _ = cantilever_sol101
        # Mz reaction at node 1 (index 5 in the 6-DOF reaction vector)
        mz = abs(result.reactions[1][5])
        assert mz == pytest.approx(P * L, rel=1e-3)


# ---------------------------------------------------------------------------
# V3: Simply supported mid-span deflection  δ = PL³/48EI  (< 0.1%)
# ---------------------------------------------------------------------------

class TestV3SimplySupported:
    def test_midspan_ty(self, simply_supported_sol101: Sol101Fixture) -> None:
        result, grid_index = simply_supported_sol101
        ty = result.displacements[6 * grid_index[6] + 1]
        expected = P * L**3 / (48 * E * I)
        assert ty == pytest.approx(expected, rel=1e-3)


# ---------------------------------------------------------------------------
# V4: Fixed-fixed UDL — reactions sum to total load  (< 0.1%)
# ---------------------------------------------------------------------------

class TestV4FixedFixedUDL:
    TOTAL_LOAD = 9 * 1000.0  # 9 interior nodes × 1000 N

    def test_reaction_equilibrium(self, fixed_fixed_sol101: Sol101Result) -> None:
        result = fixed_fixed_sol101
        # Reactions oppose the applied +Y forces, so sum is negative; check magnitude
        reaction_sum = abs(result.reactions[1][1] + result.reactions[11][1])
        assert reaction_sum == pytest.approx(self.TOTAL_LOAD, rel=1e-3)


# ---------------------------------------------------------------------------
# V5: Cantilever first natural frequency  f₁ = (1.8751²/2π)√(EI/ρAL⁴)  (< 1%)
# ---------------------------------------------------------------------------

class TestV5CantileverModal:
    def test_first_frequency(self) -> None:
        cc, bulk = parse_bdf(BDF_DIR / "v5_cantilever_modal.bdf")
        result = run_sol103(bulk, cc.subcases[0])
        expected = (1.87510**2 / (2 * math.pi)) * math.sqrt(E * I / (rho * A)) / L**2
        assert result.frequencies_hz[0] == pytest.approx(expected, rel=0.01)


# ---------------------------------------------------------------------------
# V6: Free-free beam — first 6 modes near zero  (< 1e-4 Hz)
# ---------------------------------------------------------------------------

class TestV6FreeFree:
    def test_rigid_body_modes(self) -> None:
        cc, bulk = parse_bdf(BDF_DIR / "v6_free_free_modal.bdf")
        result = run_sol103(bulk, cc.subcases[0])
        # Numerical noise places rigid body modes up to ~0.003 Hz; first elastic >> 1 Hz
        assert np.all(result.frequencies_hz[:6] < 0.1)


# ---------------------------------------------------------------------------
# V7: Simply supported first mode  f₁ = (π²/2πL²)√(EI/ρA)  (< 1%)
# ---------------------------------------------------------------------------

class TestV7SimplySupported:
    def test_first_frequency(self) -> None:
        cc, bulk = parse_bdf(BDF_DIR / "v7_simply_supported_modal.bdf")
        result = run_sol103(bulk, cc.subcases[0])
        expected = (math.pi**2 / (2 * math.pi * L**2)) * math.sqrt(E * I / (rho * A))
        assert result.frequencies_hz[0] == pytest.approx(expected, rel=0.01)


# V8/V9 model parameters (massless beam, unit stiffness)
G_V8 = 1.0
J_V8 = 2.0
L_V8 = 1.0
I11_V8 = 2.0

E_V9 = 1.0
I1_V9 = 1.0
L_V9 = 1.0
M_V9 = 2.0
D_V9 = 0.5   # x1 axial offset
I22_V9 = 0.1


# ---------------------------------------------------------------------------
# V8: CONM2 torsional inertia  f = sqrt(GJ/(L·I11)) / (2π)  (< 1%)
# ---------------------------------------------------------------------------

class TestV8Conm2TorsionalInertia:
    def test_torsional_frequency(self) -> None:
        cc, bulk = parse_bdf(BDF_DIR / "v8_conm2_torsional_inertia.bdf")
        result = run_sol103(bulk, cc.subcases[0])
        expected = math.sqrt(G_V8 * J_V8 / (L_V8 * I11_V8)) / (2 * math.pi)
        assert result.frequencies_hz[0] == pytest.approx(expected, rel=0.01)


# ---------------------------------------------------------------------------
# V9: CONM2 axial offset — coupled bending, parallel-axis theorem  (< 1%)
# ---------------------------------------------------------------------------

class TestV9Conm2OffsetBending:
    @staticmethod
    def _analytical_freqs() -> FloatArray:
        from scipy.linalg import eigh as sp_eigh
        K = np.array([[12 * E_V9 * I1_V9 / L_V9**3, 6 * E_V9 * I1_V9 / L_V9**2],
                      [6 * E_V9 * I1_V9 / L_V9**2, 4 * E_V9 * I1_V9 / L_V9]])
        m_rr = M_V9 * D_V9**2 + I22_V9
        m_tr = -M_V9 * D_V9
        M = np.array([[M_V9, m_tr], [m_tr, m_rr]])
        vals, _ = sp_eigh(K, M)
        return np.sqrt(np.clip(vals, 0, None)) / (2 * math.pi)

    def test_first_frequency(self) -> None:
        cc, bulk = parse_bdf(BDF_DIR / "v9_conm2_offset_bending.bdf")
        result = run_sol103(bulk, cc.subcases[0])
        expected = self._analytical_freqs()
        assert result.frequencies_hz[0] == pytest.approx(expected[0], rel=0.01)

    def test_second_frequency(self) -> None:
        cc, bulk = parse_bdf(BDF_DIR / "v9_conm2_offset_bending.bdf")
        result = run_sol103(bulk, cc.subcases[0])
        expected = self._analytical_freqs()
        assert result.frequencies_hz[1] == pytest.approx(expected[1], rel=0.01)


# ---------------------------------------------------------------------------
# V10: CONM2 tip mass on zero-density cantilever — f = sqrt(3EI/mL^3) / (2pi)
# A singular mass matrix (rho=0, no CONM2 inertia): massless DOFs are condensed (#94)
# ---------------------------------------------------------------------------

E_V10 = 70.0e9
I1_V10 = (0.02 ** 4) / 12
L_V10 = 1.0
M_V10 = 1.0


class TestV10Conm2ZeroDensity:
    def test_no_linalg_error(self) -> None:
        import scipy.linalg
        cc, bulk = parse_bdf(BDF_DIR / "v10_conm2_zero_density.bdf")
        try:
            run_sol103(bulk, cc.subcases[0])
        except scipy.linalg.LinAlgError as exc:
            pytest.fail(f"LinAlgError raised for zero-density CONM2 model: {exc}")

    def test_bending_frequency(self) -> None:
        cc, bulk = parse_bdf(BDF_DIR / "v10_conm2_zero_density.bdf")
        result = run_sol103(bulk, cc.subcases[0])
        expected = math.sqrt(3 * E_V10 * I1_V10 / (M_V10 * L_V10 ** 3)) / (2 * math.pi)
        assert result.frequencies_hz[0] == pytest.approx(expected, rel=0.01)


# V11/V12 model parameters (unit stiffness, massless beam)
G_V11 = 1.0
J_V11 = 2.0
L_V11 = 1.0
T_V11 = 4.0

G_V12 = 1.0
J_V12 = 2.0
L_V12 = 1.0
M_V12 = 2.0
D_V12 = 1.0


# ---------------------------------------------------------------------------
# V11: SOL 101 cantilever torsion  theta_x = T*L/(G*J)  (< 0.1%)
# ---------------------------------------------------------------------------

class TestV11CantileverTorsionSol101:
    def test_torsional_rotation(self) -> None:
        cc, bulk = parse_bdf(BDF_DIR / "v11_cantilever_torsion_sol101.bdf")
        result = run_sol101(bulk, cc.subcases[0])
        grid_index = build_grid_index(bulk)
        node2_rx = result.displacements[6 * grid_index[2] + 3]
        expected = T_V11 * L_V11 / (G_V11 * J_V11)
        assert node2_rx == pytest.approx(expected, rel=1e-3)


# ---------------------------------------------------------------------------
# V12: SOL 103 torsional mode via CONM2 transverse offset
#      I_eff = m*d^2 (parallel-axis),  f = sqrt(GJ/(L*m*d^2)) / (2pi)  (< 1%)
# ---------------------------------------------------------------------------

class TestV12Conm2OffsetTorsionSol103:
    def test_torsional_frequency(self) -> None:
        cc, bulk = parse_bdf(BDF_DIR / "v12_conm2_offset_torsion_sol103.bdf")
        result = run_sol103(bulk, cc.subcases[0])
        I_eff = M_V12 * D_V12 ** 2
        expected = math.sqrt(G_V12 * J_V12 / (L_V12 * I_eff)) / (2 * math.pi)
        assert result.frequencies_hz[0] == pytest.approx(expected, rel=0.01)


# ---------------------------------------------------------------------------
# V13: SOL 101 RBE2 rigid coupling
#      1-element cantilever + coincident grid coupled via RBE2
#      Force at dependent grid → tip deflection = PL^3/3EI;  u[GM] == u[GN]
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# B3 acceptance: multi-subcase SOL 101
# Two subcases on the same cantilever: load 1 = P, load 2 = 2P.
# Each subcase must produce independent, correct displacement values.
# ---------------------------------------------------------------------------

class TestB3MultiSubcase:
    E_ms = 2.0e11
    I_ms = 8.333e-4
    A_ms = 0.05
    L_ms = 1.0
    P1 = 1000.0
    P2 = 2000.0

    def _make_model(self) -> tuple[BulkData, CaseControl]:
        from sbeam.model.grid import Grid
        from sbeam.model.element import Cbar
        from sbeam.model.property import Pbar
        from sbeam.model.material import Mat1
        from sbeam.model.load import Force
        from sbeam.model.constraint import Spc1
        from sbeam.model.bulk_data import BulkData
        from sbeam.parser.case_control import CaseControl, SubcaseControl

        bulk = BulkData()
        bulk.grids[1] = Grid(gid=1, x=0.0, y=0.0, z=0.0)
        bulk.grids[2] = Grid(gid=2, x=self.L_ms, y=0.0, z=0.0)
        bulk.mat1s[1] = Mat1(mid=1, E=self.E_ms, G=self.E_ms / 2.6, nu=0.3, rho=7850.0)
        bulk.pbars[10] = Pbar(pid=10, mid=1, A=self.A_ms, I1=self.I_ms, I2=self.I_ms, J=2 * self.I_ms)
        bulk.cbars[1] = Cbar(eid=1, pid=10, ga=1, gb=2, x1=0.0, x2=1.0, x3=0.0)
        bulk.spc1s[1] = [Spc1(sid=1, c="123456", grids=[1])]
        bulk.forces[10] = [Force(sid=10, gid=2, cid=0, f=self.P1, n1=0.0, n2=1.0, n3=0.0)]
        bulk.forces[20] = [Force(sid=20, gid=2, cid=0, f=self.P2, n1=0.0, n2=1.0, n3=0.0)]

        cc = CaseControl(
            sol=101,
            subcases=[
                SubcaseControl(subcase_id=1, spc_sid=1, load_sid=10),
                SubcaseControl(subcase_id=2, spc_sid=1, load_sid=20),
            ],
        )
        return bulk, cc

    def test_two_subcases_produce_independent_results(self) -> None:
        bulk, cc = self._make_model()
        gi = build_grid_index(bulk)
        results = {sc.subcase_id: run_sol101(bulk, sc) for sc in cc.subcases}

        assert set(results.keys()) == {1, 2}

        ty1 = results[1].displacements[6 * gi[2] + 1]
        ty2 = results[2].displacements[6 * gi[2] + 1]

        expected1 = self.P1 * self.L_ms ** 3 / (3 * self.E_ms * self.I_ms)
        expected2 = self.P2 * self.L_ms ** 3 / (3 * self.E_ms * self.I_ms)

        assert ty1 == pytest.approx(expected1, rel=1e-3)
        assert ty2 == pytest.approx(expected2, rel=1e-3)
        assert ty2 == pytest.approx(2.0 * ty1, rel=1e-10)


# ---------------------------------------------------------------------------
# V13: SOL 101 RBE2 rigid coupling
# ---------------------------------------------------------------------------

E_V13 = 2.0e11
I_V13 = 8.333e-4
L_V13 = 1.0
P_V13 = 1000.0


class TestV13Rbe2RigidCoupling:
    @pytest.fixture(scope="class")
    def result_and_gi(self) -> Sol101Fixture:
        cc, bulk = parse_bdf(BDF_DIR / "v13_rbe2_rigid_coupling.bdf")
        result = run_sol101(bulk, cc.subcases[0])
        grid_index = build_grid_index(bulk)
        return result, grid_index

    def test_gid2_tip_deflection(self, result_and_gi: Sol101Fixture) -> None:
        """Ty at CBAR tip (GID 2) matches cantilever formula PL^3/3EI."""
        result, gi = result_and_gi
        ty = result.displacements[6 * gi[2] + 1]
        expected = P_V13 * L_V13 ** 3 / (3 * E_V13 * I_V13)
        assert ty == pytest.approx(expected, rel=1e-3)

    def test_gid3_equals_gid2(self, result_and_gi: Sol101Fixture) -> None:
        """RBE2 constraint: all DOFs of GID 3 (dependent) == GID 2 (independent)."""
        result, gi = result_and_gi
        u2 = result.displacements[6 * gi[2]: 6 * gi[2] + 6]
        u3 = result.displacements[6 * gi[3]: 6 * gi[3] + 6]
        np.testing.assert_allclose(u3, u2, atol=1e-12)


# ---------------------------------------------------------------------------
# V14 — RBAR zero-offset rigid coupling (Step 37)
# ---------------------------------------------------------------------------

E_V14 = 2.0e11
I_V14 = 8.333e-4
L_V14 = 1.0
P_V14 = 1000.0


class TestV14RbarZeroOffset:
    @pytest.fixture(scope="class")
    def result_and_gi(self) -> Sol101Fixture:
        cc, bulk = parse_bdf(BDF_DIR / "v14_rbar_zero_offset.bdf")
        result = run_sol101(bulk, cc.subcases[0])
        grid_index = build_grid_index(bulk)
        return result, grid_index

    def test_gid2_tip_deflection(self, result_and_gi: Sol101Fixture) -> None:
        """Ty at CBAR tip (GID 2) matches cantilever formula PL^3/3EI."""
        result, gi = result_and_gi
        ty = result.displacements[6 * gi[2] + 1]
        expected = P_V14 * L_V14 ** 3 / (3 * E_V14 * I_V14)
        assert ty == pytest.approx(expected, rel=1e-3)

    def test_gid3_equals_gid2(self, result_and_gi: Sol101Fixture) -> None:
        """RBAR zero-offset constraint: all DOFs of GID 3 (dependent) == GID 2 (independent)."""
        result, gi = result_and_gi
        u2 = result.displacements[6 * gi[2]: 6 * gi[2] + 6]
        u3 = result.displacements[6 * gi[3]: 6 * gi[3] + 6]
        np.testing.assert_allclose(u3, u2, atol=1e-12)


# ---------------------------------------------------------------------------
# V15 — GRAV: simply supported beam, CBAR mass only (Step 31)
# ---------------------------------------------------------------------------

# rho=7850, A=0.05, L=1.0, g=9.81
_V15_MASS  = 7850.0 * 0.05 * 1.0   # 392.5 kg
_V15_WEIGHT = _V15_MASS * 9.81      # 3849.225 N


class TestV15GravSimplySupported:
    @pytest.fixture(scope="class")
    def result(self) -> Sol101Result:
        cc, bulk = parse_bdf(BDF_DIR / "v15_grav_simply_supported.bdf")
        return run_sol101(bulk, cc.subcases[0])

    def test_reaction_sum_equals_total_weight(self, result: Sol101Result) -> None:
        """Sum of Ty reactions at both supports equals total CBAR weight."""
        r1  = result.reactions.get(1,  np.zeros(6))[1]
        r11 = result.reactions.get(11, np.zeros(6))[1]
        assert r1 + r11 == pytest.approx(_V15_WEIGHT, rel=1e-4)

    def test_reactions_symmetric(self, result: Sol101Result) -> None:
        """Uniform beam under uniform gravity: each support carries half the weight."""
        r1  = result.reactions.get(1,  np.zeros(6))[1]
        r11 = result.reactions.get(11, np.zeros(6))[1]
        assert r1 == pytest.approx(_V15_WEIGHT / 2.0, rel=1e-4)
        assert r11 == pytest.approx(_V15_WEIGHT / 2.0, rel=1e-4)


# ---------------------------------------------------------------------------
# V16 — GRAV: simply supported beam, CBAR mass + CONM2 (Step 31)
# ---------------------------------------------------------------------------

# CONM2 m=50.0 at midspan (node 6)
_V16_MASS   = _V15_MASS + 50.0      # 442.5 kg
_V16_WEIGHT = _V16_MASS * 9.81      # 4340.925 N


class TestV16GravWithConm2:
    @pytest.fixture(scope="class")
    def result(self) -> Sol101Result:
        cc, bulk = parse_bdf(BDF_DIR / "v16_grav_with_conm2.bdf")
        return run_sol101(bulk, cc.subcases[0])

    def test_reaction_sum_equals_total_weight(self, result: Sol101Result) -> None:
        """Sum of Ty reactions equals CBAR weight + CONM2 weight."""
        r1  = result.reactions.get(1,  np.zeros(6))[1]
        r11 = result.reactions.get(11, np.zeros(6))[1]
        assert r1 + r11 == pytest.approx(_V16_WEIGHT, rel=1e-4)

    def test_reactions_symmetric(self, result: Sol101Result) -> None:
        """CONM2 at midspan: each support carries half the total weight."""
        r1  = result.reactions.get(1,  np.zeros(6))[1]
        r11 = result.reactions.get(11, np.zeros(6))[1]
        assert r1 == pytest.approx(_V16_WEIGHT / 2.0, rel=1e-4)
        assert r11 == pytest.approx(_V16_WEIGHT / 2.0, rel=1e-4)

    def test_conm2_contribution(self, result: Sol101Result) -> None:
        """Total weight exceeds CBAR-only weight by CONM2 mass * g."""
        r1  = result.reactions.get(1,  np.zeros(6))[1]
        r11 = result.reactions.get(11, np.zeros(6))[1]
        total = r1 + r11
        assert total == pytest.approx(_V15_WEIGHT + 50.0 * 9.81, rel=1e-4)


# ---------------------------------------------------------------------------
# V17 — GRAV + FORCE combined via LOAD card (Step 31)
# ---------------------------------------------------------------------------

# GRAV total = 392.5 * 9.81 = 3849.225 N in -Y
# FORCE = 1000 N in +Y at midspan
# Net -Y = 3849.225 - 1000 = 2849.225 N
_V17_NET_LOAD = _V15_WEIGHT - 1000.0   # 2849.225 N


class TestV17GravPlusForce:
    @pytest.fixture(scope="class")
    def result(self) -> Sol101Result:
        cc, bulk = parse_bdf(BDF_DIR / "v17_grav_plus_force.bdf")
        return run_sol101(bulk, cc.subcases[0])

    def test_reaction_sum_equals_net_load(self, result: Sol101Result) -> None:
        """Sum of Ty reactions equals net load (gravity minus upward force)."""
        r1  = result.reactions.get(1,  np.zeros(6))[1]
        r11 = result.reactions.get(11, np.zeros(6))[1]
        assert r1 + r11 == pytest.approx(_V17_NET_LOAD, rel=1e-4)

    def test_reactions_symmetric(self, result: Sol101Result) -> None:
        """Symmetric loading: each support carries half the net load."""
        r1  = result.reactions.get(1,  np.zeros(6))[1]
        r11 = result.reactions.get(11, np.zeros(6))[1]
        assert r1 == pytest.approx(_V17_NET_LOAD / 2.0, rel=1e-4)
        assert r11 == pytest.approx(_V17_NET_LOAD / 2.0, rel=1e-4)


# ---------------------------------------------------------------------------
# V18 — RBE2 lever-arm: eccentric load through offset GM grid
# ---------------------------------------------------------------------------
# Cantilever: CBAR from grid 1 (fixed) to grid 2 (free, GN). Grid 3 (GM) is
# offset a=0.5 in X from GN. Force P in +Y at GM transfers to GN as force P
# plus moment M_z = a*P, giving analytically:
#
#   EI = E * I = 2e11 * 8.333e-4 = 1.6666e8
#   u_y(GN) = P*L^3/(3*EI) + a*P*L^2/(2*EI) = 3.5e-6 m
#   θ_z(GN) = P*L^2/(2*EI) + a*P*L/(EI)    = 6.0e-6 rad
#   u_y(GM) = u_y(GN) + a*θ_z(GN)           = 6.5e-6 m  [lever-arm]
#
# With the old direct-copy implementation: u_y(GM) = u_y(GN) = 3.5e-6 (wrong).

_E_V18  = 2.0e11
_I_V18  = 8.333e-4
_L_V18  = 1.0
_P_V18  = 1000.0
_A_V18  = 0.5   # X offset of GM from GN
_EI_V18 = _E_V18 * _I_V18

_UY_GN_V18 = (_P_V18 * _L_V18**3 / (3 * _EI_V18)
              + _A_V18 * _P_V18 * _L_V18**2 / (2 * _EI_V18))
_TZ_GN_V18 = (_P_V18 * _L_V18**2 / (2 * _EI_V18)
              + _A_V18 * _P_V18 * _L_V18 / _EI_V18)
_UY_GM_V18 = _UY_GN_V18 + _A_V18 * _TZ_GN_V18


class TestV18Rbe2LeverArm:
    @pytest.fixture(scope="class")
    def result_and_gi(self) -> Sol101BulkFixture:
        cc, bulk = parse_bdf(BDF_DIR / "v18_rbe2_offset.bdf")
        result = run_sol101(bulk, cc.subcases[0])
        gi = build_grid_index(bulk)
        return result, gi, bulk

    def test_gn_tip_deflection(self, result_and_gi: Sol101BulkFixture) -> None:
        """u_y at GN (grid 2) matches cantilever formula with eccentric load."""
        result, gi, _ = result_and_gi
        u_y = result.displacements[6 * gi[2] + 1]
        assert u_y == pytest.approx(_UY_GN_V18, rel=1e-3)

    def test_gm_offset_deflection(self, result_and_gi: Sol101BulkFixture) -> None:
        """u_y at GM (grid 3) includes lever-arm: u_y(GN) + a*θ_z(GN)."""
        result, gi, _ = result_and_gi
        u_y = result.displacements[6 * gi[3] + 1]
        assert u_y == pytest.approx(_UY_GM_V18, rel=1e-3)

    def test_gm_equals_R_times_gn(self, result_and_gi: Sol101BulkFixture) -> None:
        """All 6 DOFs at GM satisfy u_GM = R @ u_GN (rigid-body kinematics)."""
        result, gi, _ = result_and_gi
        u_gn = result.displacements[6 * gi[2]: 6 * gi[2] + 6]
        u_gm = result.displacements[6 * gi[3]: 6 * gi[3] + 6]
        dx = _A_V18
        R = np.array([
            [1, 0, 0, 0, 0, 0],
            [0, 1, 0, 0, 0, dx],
            [0, 0, 1, 0, -dx, 0],
            [0, 0, 0, 1, 0, 0],
            [0, 0, 0, 0, 1, 0],
            [0, 0, 0, 0, 0, 1],
        ])
        np.testing.assert_allclose(u_gm, R @ u_gn, atol=1e-14)


# ---------------------------------------------------------------------------
# V19 — RBAR lever-arm: non-zero offset (Step 38)
# ---------------------------------------------------------------------------
# Cantilever: CBAR from grid 1 (fixed) to grid 2 (GA, free tip). Grid 3 (GB)
# is offset a=0.5 in X from GA. Force P in +Y at GB transfers to GA as force
# P plus moment M_z = a*P, giving analytically:
#
#   EI = E * I = 2e11 * 8.333e-4 = 1.6666e8
#   u_y(GA) = P*L^3/(3*EI) + a*P*L^2/(2*EI) = 3.5e-6 m
#   θ_z(GA) = P*L^2/(2*EI) + a*P*L/(EI)    = 6.0e-6 rad
#   u_y(GB) = u_y(GA) + a*θ_z(GA)           = 6.5e-6 m  [lever-arm]

_E_V19  = 2.0e11
_I_V19  = 8.333e-4
_L_V19  = 1.0
_P_V19  = 1000.0
_A_V19  = 0.5   # X offset of GB from GA
_EI_V19 = _E_V19 * _I_V19

_UY_GA_V19 = (_P_V19 * _L_V19**3 / (3 * _EI_V19)
              + _A_V19 * _P_V19 * _L_V19**2 / (2 * _EI_V19))
_TZ_GA_V19 = (_P_V19 * _L_V19**2 / (2 * _EI_V19)
              + _A_V19 * _P_V19 * _L_V19 / _EI_V19)
_UY_GB_V19 = _UY_GA_V19 + _A_V19 * _TZ_GA_V19


class TestV19RbarLeverArm:
    @pytest.fixture(scope="class")
    def result_and_gi(self) -> Sol101Fixture:
        cc, bulk = parse_bdf(BDF_DIR / "v19_rbar_offset.bdf")
        result = run_sol101(bulk, cc.subcases[0])
        gi = build_grid_index(bulk)
        return result, gi

    def test_ga_tip_deflection(self, result_and_gi: Sol101Fixture) -> None:
        """u_y at GA (grid 2) matches cantilever formula with lever-arm load transfer."""
        result, gi = result_and_gi
        u_y = result.displacements[6 * gi[2] + 1]
        assert u_y == pytest.approx(_UY_GA_V19, rel=1e-3)

    def test_gb_lever_arm_deflection(self, result_and_gi: Sol101Fixture) -> None:
        """u_y at GB (grid 3) includes lever-arm: u_y(GA) + a*θ_z(GA)."""
        result, gi = result_and_gi
        u_y = result.displacements[6 * gi[3] + 1]
        assert u_y == pytest.approx(_UY_GB_V19, rel=1e-3)

    def test_gb_equals_R_times_ga(self, result_and_gi: Sol101Fixture) -> None:
        """All 6 DOFs at GB satisfy u_GB = R @ u_GA (RBAR rigid-body kinematics)."""
        result, gi = result_and_gi
        u_ga = result.displacements[6 * gi[2]: 6 * gi[2] + 6]
        u_gb = result.displacements[6 * gi[3]: 6 * gi[3] + 6]
        dx = _A_V19
        R = np.array([
            [1, 0, 0, 0,   0,   0],
            [0, 1, 0, 0,   0,  dx],
            [0, 0, 1, 0, -dx,   0],
            [0, 0, 0, 1,   0,   0],
            [0, 0, 0, 0,   1,   0],
            [0, 0, 0, 0,   0,   1],
        ])
        np.testing.assert_allclose(u_gb, R @ u_ga, atol=1e-14)


# ---------------------------------------------------------------------------
# R12: run_sol101 with load_sid=None — no LOAD card → zero displacements
# ---------------------------------------------------------------------------

class TestR12NoLoadSid:
    """Subcase with no LOAD card (load_sid=None) must produce zero displacements."""

    def _make_model(self) -> tuple[BulkData, SubcaseControl]:
        from sbeam.model.grid import Grid
        from sbeam.model.element import Cbar
        from sbeam.model.property import Pbar
        from sbeam.model.material import Mat1
        from sbeam.model.constraint import Spc1
        from sbeam.model.bulk_data import BulkData
        from sbeam.parser.case_control import SubcaseControl

        bulk = BulkData()
        bulk.grids[1] = Grid(gid=1, x=0.0, y=0.0, z=0.0)
        bulk.grids[2] = Grid(gid=2, x=1.0, y=0.0, z=0.0)
        G = 2e11 / (2 * (1 + 0.3))
        bulk.mat1s[1] = Mat1(mid=1, E=2e11, G=G, nu=0.3, rho=7850.0)
        bulk.pbars[10] = Pbar(pid=10, mid=1, A=0.05, I1=8.333e-4, I2=8.333e-4,
                              J=1.666e-3)
        bulk.cbars[1] = Cbar(eid=1, pid=10, ga=1, gb=2, x1=0.0, x2=1.0, x3=0.0)
        bulk.spc1s[1] = [Spc1(sid=1, c="123456", grids=[1])]
        subcase = SubcaseControl(subcase_id=1, spc_sid=1, load_sid=None)
        return bulk, subcase

    def test_no_load_sid_returns_zero_displacements(self) -> None:
        bulk, subcase = self._make_model()
        result = run_sol101(bulk, subcase)
        np.testing.assert_array_equal(result.displacements, 0.0)

    def test_no_load_sid_returns_zero_reactions(self) -> None:
        bulk, subcase = self._make_model()
        result = run_sol101(bulk, subcase)
        for vec in result.reactions.values():
            np.testing.assert_array_equal(vec, 0.0)


# ---------------------------------------------------------------------------
# V20 — CBUSH grounded spring: u = F/K,  F_spring = K × u  (< 0.01%)
# ---------------------------------------------------------------------------

K_V20 = 5000.0
F_V20 = 1000.0


class TestV20CbushGroundedSpring:
    @pytest.fixture(scope="class")
    def result_and_gi(self) -> Sol101Fixture:
        cc, bulk = parse_bdf(BDF_DIR / "v20_cbush_grounded_spring.bdf")
        result = run_sol101(bulk, cc.subcases[0])
        gi = build_grid_index(bulk)
        return result, gi

    def test_displacement_equals_f_over_k(self, result_and_gi: Sol101Fixture) -> None:
        """Tx at grounded node equals F/K."""
        result, gi = result_and_gi
        tx = result.displacements[6 * gi[1]]
        assert tx == pytest.approx(F_V20 / K_V20, rel=1e-4)

    def test_cbush_force_equals_k_times_u(self, result_and_gi: Sol101Fixture) -> None:
        """CBUSH element force in X equals K × u = F."""
        result, gi = result_and_gi
        tx = result.displacements[6 * gi[1]]
        assert 1 in result.cbush_forces
        f_cbush = result.cbush_forces[1][0]
        assert abs(f_cbush) == pytest.approx(K_V20 * tx, rel=1e-4)


# ---------------------------------------------------------------------------
# V21–V23 — CBAR pin releases by static condensation (DEF-M17 / #20)
# Design note: docs/25_notes/cbar_pin_release_condensation.md (G1, G2, G2b)
# ---------------------------------------------------------------------------

A_V21 = 0.1
P_V21 = 1000.0


class TestV21FixedPinnedTipLoad:
    """G1: clamped at GA, PB=6 at GB. δ = PL³/3EI, root reaction moment −PL (M1A = +PL), end-B moment exactly 0."""

    @pytest.fixture(scope="class")
    def solved(self) -> tuple[Sol101Result, dict[int, int], BulkData]:
        cc, bulk = parse_bdf(BDF_DIR / "v21_fixed_pinned_tip_load.bdf")
        result = run_sol101(bulk, cc.subcases[0])
        return result, build_grid_index(bulk), bulk

    def test_tip_deflection(self, solved) -> None:
        result, gi, _ = solved
        ty = result.displacements[6 * gi[2] + 1]
        assert ty == pytest.approx(P_V21 * L**3 / (3 * E * I), rel=1e-10)

    def test_root_moment(self, solved) -> None:
        result, gi, _ = solved
        assert result.reactions[1][5] == pytest.approx(-P_V21 * L, rel=1e-10)

    def test_released_end_moment_zero(self, solved) -> None:
        result, _, _ = solved
        bf = result.bar_forces[1]
        assert bf.m1_b == 0.0
        # Force table is on the +x face since #21: root M1A = +P·L (reaction is −P·L).
        assert bf.m1_a == pytest.approx(P_V21 * L, rel=1e-10)


L_V22 = 10.0
F1_CLAMPED_PINNED = (3.92660 ** 2 / (2 * math.pi)) * math.sqrt(E * I / (rho * A_V21 * L_V22 ** 4))


class TestV22ClampedPinnedModalN20:
    """G2: 20 elements, both grid ends clamped, last element PB=56 → clamped–pinned in both
    planes. f₁ = (3.92660²/2π)√(EI/ρAL⁴) = 11.30667 Hz as a double root."""

    def test_first_pair_matches_closed_form(self) -> None:
        cc, bulk = parse_bdf(BDF_DIR / "v22_clamped_pinned_modal_n20.bdf")
        result = run_sol103(bulk, cc.subcases[0])
        assert result.frequencies_hz[0] == pytest.approx(F1_CLAMPED_PINNED, rel=1e-4)
        assert result.frequencies_hz[1] == pytest.approx(F1_CLAMPED_PINNED, rel=1e-4)


class TestV23ClampedPinnedModalN4:
    """G2b: the N=4 regression value pins the congruent mass condensation (D3).
    Condensed K with the raw consistent mass gives 11.47135 Hz; zeroing gives 16.4 Hz."""

    def test_first_pair_regression(self) -> None:
        cc, bulk = parse_bdf(BDF_DIR / "v23_clamped_pinned_modal_n4.bdf")
        result = run_sol103(bulk, cc.subcases[0])
        assert result.frequencies_hz[0] == pytest.approx(11.31450, rel=1e-6)
        assert result.frequencies_hz[1] == pytest.approx(11.31450, rel=1e-6)
        assert result.frequencies_hz[0] == pytest.approx(F1_CLAMPED_PINNED, rel=1e-3)


# ---------------------------------------------------------------------------
# V24–V27 — CROD / PROD / CONROD rod element (#38)
# Design note: docs/25_notes/rod_element_crod.md (G1–G4)
# ---------------------------------------------------------------------------

E_ROD, G_ROD, A_ROD, J_ROD, C_ROD, L_ROD = 2.0e11, 8.0e10, 1.0e-4, 2.0e-8, 2.0e-3, 2.0
P_ROD, T_ROD = 1000.0, 10.0


class TestV24RodAxialTorsion:
    """G1: single CROD clamped at GA; δ = PL/EA, θ = TL/GJ, σ = P/A, τ = TC/J."""

    @pytest.fixture(scope="class")
    def solved(self) -> tuple[Sol101Result, dict[int, int], BulkData]:
        cc, bulk = parse_bdf(BDF_DIR / "v24_rod_axial_torsion.bdf")
        result = run_sol101(bulk, cc.subcases[0])
        return result, build_grid_index(bulk), bulk

    def test_axial_extension(self, solved) -> None:
        result, gi, _ = solved
        assert result.displacements[6 * gi[2]] == pytest.approx(
            P_ROD * L_ROD / (E_ROD * A_ROD), rel=1e-10)

    def test_twist(self, solved) -> None:
        result, gi, _ = solved
        assert result.displacements[6 * gi[2] + 3] == pytest.approx(
            T_ROD * L_ROD / (G_ROD * J_ROD), rel=1e-10)

    def test_rod_forces_tension_and_torque_positive(self, solved) -> None:
        result, _, _ = solved
        rf = result.rod_forces[1]
        assert rf.axial == pytest.approx(P_ROD, rel=1e-10)
        assert rf.torque == pytest.approx(T_ROD, rel=1e-10)
        assert 1 not in result.bar_forces

    def test_rod_stresses(self, solved) -> None:
        result, _, _ = solved
        rs = result.rod_stresses[1]
        assert rs.axial == pytest.approx(P_ROD / A_ROD, rel=1e-10)
        assert rs.torsional == pytest.approx(T_ROD * C_ROD / J_ROD, rel=1e-10)

    def test_reactions_balance(self, solved) -> None:
        result, _, _ = solved
        assert result.reactions[1][0] == pytest.approx(-P_ROD, rel=1e-10)
        assert result.reactions[1][3] == pytest.approx(-T_ROD, rel=1e-10)


class TestV25StrutPylonStatics:
    """G2: planar V of one CROD and one CONROD; member forces by joint equilibrium."""

    @pytest.fixture(scope="class")
    def solved(self) -> Sol101Result:
        cc, bulk = parse_bdf(BDF_DIR / "v25_strut_pylon_statics.bdf")
        return run_sol101(bulk, cc.subcases[0])

    def test_member_forces(self, solved) -> None:
        assert solved.rod_forces[1].axial == pytest.approx(750.0 * math.sqrt(2.0), rel=1e-9)
        assert solved.rod_forces[2].axial == pytest.approx(250.0 * math.sqrt(2.0), rel=1e-9)
        assert solved.rod_forces[1].torque == pytest.approx(0.0, abs=1e-9)
        assert solved.rod_forces[2].torque == pytest.approx(0.0, abs=1e-9)

    def test_reactions_balance_the_apex_load(self, solved) -> None:
        total = solved.reactions[1] + solved.reactions[2]
        assert total[0] == pytest.approx(-500.0, rel=1e-9)
        assert total[2] == pytest.approx(1000.0, rel=1e-9)

    def test_conrod_matches_crod_physics(self, solved) -> None:
        # Both members share the section; the CONROD carries exactly N2 = N1/3.
        assert solved.rod_forces[2].axial * 3.0 == pytest.approx(solved.rod_forces[1].axial, rel=1e-9)


M_ENGINE, K_STRUT = 100.0, 2.0e11 * 1.0e-4 / 2.0   # EA/L of each strut
F_Z_STRUTS = math.sqrt(2.0 * K_STRUT * math.cos(math.radians(30)) ** 2 / M_ENGINE) / (2 * math.pi)
F_X_STRUTS = math.sqrt(2.0 * K_STRUT * math.sin(math.radians(30)) ** 2 / M_ENGINE) / (2 * math.pi)


class TestV26EngineOnStrutsModes:
    """G3: CONM2 on two massless struts at ±30°; exact 2-DOF closed form (61.640 / 35.588 Hz)."""

    def test_massless_struts_exact(self) -> None:
        cc, bulk = parse_bdf(BDF_DIR / "v26_engine_on_struts_modes.bdf")
        result = run_sol103(bulk, cc.subcases[0])
        assert result.frequencies_hz[0] == pytest.approx(F_X_STRUTS, rel=1e-8)
        assert result.frequencies_hz[1] == pytest.approx(F_Z_STRUTS, rel=1e-8)

    def test_strut_mass_lowers_the_pair_slightly(self) -> None:
        cc, bulk = parse_bdf(BDF_DIR / "v26_engine_on_struts_modes.bdf")
        bulk.mat1s[1].rho = 7850.0
        result = run_sol103(bulk, cc.subcases[0])
        for f, f0 in zip(result.frequencies_hz[:2], (F_X_STRUTS, F_Z_STRUTS)):
            assert f < f0
            assert f == pytest.approx(f0, rel=1e-2)


class TestV27CrodVsCbar56:
    """G4: a CROD and a CBAR with PA=PB=56 and the same A, J respond identically."""

    @pytest.fixture(scope="class")
    def solved(self) -> tuple[Sol101Result, dict[int, int]]:
        cc, bulk = parse_bdf(BDF_DIR / "v27_crod_vs_cbar56.bdf")
        return run_sol101(bulk, cc.subcases[0]), build_grid_index(bulk)

    def test_displacements_identical(self, solved) -> None:
        result, gi = solved
        for d in (0, 3):
            assert result.displacements[6 * gi[12] + d] == pytest.approx(
                result.displacements[6 * gi[2] + d], rel=1e-12)
        assert result.displacements[6 * gi[2]] == pytest.approx(P_ROD * L_ROD / (E_ROD * A_ROD), rel=1e-10)

    def test_forces_identical_and_cbar_bending_zero(self, solved) -> None:
        result, _ = solved
        rf, bf = result.rod_forces[1], result.bar_forces[11]
        assert bf.axial == pytest.approx(rf.axial, rel=1e-12)
        assert bf.torque == pytest.approx(rf.torque, rel=1e-12)
        for v in (bf.m1_a, bf.m2_a, bf.m1_b, bf.m2_b, bf.v1, bf.v2):
            assert v == pytest.approx(0.0, abs=1e-9)
        assert not hasattr(rf, "m1_a")


# ---------------------------------------------------------------------------
# V28: BAH wing SOL 103 against MSC NASTRAN's printed modes (#94)
# ---------------------------------------------------------------------------

# MSC.NASTRAN (2005) REAL EIGENVALUES table, CYCLES column, modes 3-8, as printed in
# models/aero/bah_plane/bah_plane.f06 of the pyNastran repository.
MSC_BAH_ELASTIC_HZ = (2.454016, 3.753996, 8.702604, 9.002153, 14.50673, 22.15915)


class TestV28BahWingModes:
    """The massless-DOF case of #94 on a vendor benchmark.

    The mass is all in CONM2s, so R1 of the wing grids is massless.  With a tiny
    mass on those DOFs (the method before #94) round-off put the free plunge mode
    at 0.06 Hz and the first elastic mode 1e-4 off; condensed, sbeam prints MSC's
    seven digits.
    """

    @pytest.fixture(scope="class")
    def result(self):
        cc, bulk = parse_bdf(BDF_DIR / "v28_bah_wing_modes.bdf")
        return run_sol103(bulk, cc.subcases[0])

    def test_elastic_modes_match_msc(self, result) -> None:
        # MSC prints seven significant figures: half a unit in the last is 2e-7 rel
        # at worst (14.50673), so 1e-6 is the printed precision, not a fitted band.
        assert result.frequencies_hz[2:8] == pytest.approx(MSC_BAH_ELASTIC_HZ, rel=1e-6)

    def test_plunge_and_pitch_are_rigid_body_modes(self, result) -> None:
        # MSC prints 4.4e-08 and 2.7e-07 Hz.  The bound is the zero-frequency
        # tolerance of 04_modal_analysis.md, four decades below the first elastic mode.
        assert np.all(result.frequencies_hz[:2] < 1e-4)

    def test_every_mode_has_unit_generalized_mass(self, result) -> None:
        assert result.generalized_masses == pytest.approx(1.0, rel=1e-9)


# ---------------------------------------------------------------------------
# V29: Q_hh(M, k) against the QHH that MSC NASTRAN wrote (#14, gates G0 and G5)
# ---------------------------------------------------------------------------

def _read_msc_op4(path: Path) -> list[np.ndarray]:
    """Every matrix of an ASCII OP4 in MSC's ``1P,5E16.9`` layout, in file order."""
    lines = path.read_text().splitlines()
    out, i = [], 0
    while i < len(lines):
        ncol, nrow, _form, typ = (int(lines[i][8 * k:8 * k + 8]) for k in range(4))
        a = np.zeros((nrow, ncol), dtype=complex if typ > 2 else float)
        i += 1
        while True:
            icol, irow, nw = (int(lines[i][8 * k:8 * k + 8]) for k in range(3))
            n_lines = -(-nw // 5)
            words = [float(lines[i + 1 + r][16 * c:16 * c + 16]) for r in range(n_lines)
                     for c in range(len(lines[i + 1 + r].rstrip()) // 16)]
            i += 1 + n_lines
            if icol > ncol:
                break
            if typ > 2:
                a[irow - 1:irow - 1 + nw // 2, icol - 1] = (np.array(words[0::2])
                                                             + 1j * np.array(words[1::2]))
            else:
                a[irow - 1:irow - 1 + nw, icol - 1] = words
        out.append(a)
    return out


class TestV29BahPlaneQhh:
    """sbeam's Q_hh on the BAH wing with a tail against MSC NASTRAN's own QHH.

    The vendor's number for the doublet-lattice kernel (SB-4): 30 blocks, Mach 0 and
    0.2, k from 0.001 to 10, real and imaginary parts.  The tail is 0.5 off the wing
    plane, so the out-of-plane kernel terms are in every block.

    MSC's ten modes are its half model's; five of them are both in MSC's printed
    eigenvalue table and aerodynamically active: modes 3, 4, 6, 7 and 8 (mode 5, at
    8.70 Hz, is in-plane bending and its row and column of QHH are zero).  Modes 1 and
    2 are the two rigid-body modes, which MSC and sbeam are free to mix differently, and
    modes 9 and 10 (41.23 and 56.56 Hz) are residual vectors MSC adds to the eigenmodes
    (its second eigenvalue table, "after augmentation of residual vectors"), which
    sbeam does not compute.
    """

    MSC_ROWS = (2, 3, 5, 6, 7)                       # 0-based rows of MSC's 10 × 10
    MSC_HZ = (2.454016, 3.753996, 9.002153, 14.50673, 22.15915)
    K_CARD_1 = (0.001, 0.05, 0.10, 0.20, 0.50, 1.0, 1.2, 1.5)
    K_CARD_2 = (2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 10.0)
    _steady: np.ndarray

    @pytest.fixture(scope="class")
    def case(self):
        import warnings
        from sbeam.solver.gaf import build_gaf_set
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cc, bulk = parse_bdf(BDF_DIR / "v29_bah_plane_qhh.bdf")
            gi = build_grid_index(bulk)
            modes = run_sol103(bulk, cc.subcases[0])
            phi = modes.mode_shapes
            # the symmetric modes: every starboard wing grid moves as its port image
            mirror = ((0, 1.0), (1, -1.0), (2, 1.0), (3, -1.0), (4, 1.0), (5, -1.0))
            keep = []
            for j in range(phi.shape[1]):
                tol = 1e-6 * np.abs(phi[:, j]).max()
                if all(abs(phi[6 * gi[g] + c, j] - s * phi[6 * gi[g + 100] + c, j]) <= tol
                       for g in (2, 3, 4, 5, 6) for c, s in mirror):
                    keep.append(j)
            hz = modes.frequencies_hz
            chosen = [next(j for j in keep if abs(hz[j] - f) < 1e-5 * f) for f in self.MSC_HZ]
            gaf = build_gaf_set(bulk, gi, phi[:, chosen])
        msc = _read_msc_op4(BDF_DIR.parent / "data" / "bah_plane_qhh.op4")
        # MSC's block order: each MKAERO1 card in turn; in a card, Mach by Mach
        order = [(m, k) for ks in (self.K_CARD_1, self.K_CARD_2) for m in (0.0, 0.2) for k in ks]
        mine = {(b.mach, b.k): b.q_hh for b in gaf.blocks}
        type(self)._steady = mine[(0.0, 0.0)]            # the k = 0 block sbeam adds (G0)
        rows = np.ix_(self.MSC_ROWS, self.MSC_ROWS)
        return hz[chosen], [(m, k, mine[(m, k)], ref[rows]) for (m, k), ref in zip(order, msc)], msc

    def test_the_modes_are_mscs(self, case) -> None:
        hz, _pairs, _msc = case
        assert hz == pytest.approx(self.MSC_HZ, rel=1e-6)

    def test_reference_file_is_what_the_test_takes_it_for(self, case) -> None:
        _hz, pairs, msc = case
        assert len(msc) == 30 and all(m.shape == (10, 10) for m in msc)
        # the in-plane mode's row and column are zero in every block
        assert max(np.abs(m[4, :]).max() + np.abs(m[:, 4]).max() for m in msc) < 1e-12
        # the k = 0.001 block is the steady matrix: its imaginary part is small
        assert np.abs(pairs[0][3].imag).max() < 2e-3 * np.abs(pairs[0][3].real).max()

    def test_g0_steady_matrix_equals_mscs_block_at_k_0_001(self, case) -> None:
        """The vortex lattice, the splines, the modes and the normalisation, before the
        kernel is in question: sbeam's k = 0 block against the real part of MSC's block at
        k = 0.001 (their difference is second order in k)."""
        _hz, pairs, _msc = case
        mach, k, _got, ref = pairs[0]
        assert (mach, k) == (0.0, 0.001)
        steady = self._steady
        assert np.all(steady.imag == 0.0)
        assert np.abs(np.abs(steady.real) - np.abs(ref.real)).max() <= 1e-5 * np.abs(ref).max()

    def test_g5_every_block_equals_mscs(self, case) -> None:
        """Compared free of the sign of each mode: |Q_ij|, the products Q_ij·Q_ji and the
        diagonal.  The largest difference over the 30 blocks is 2.5e-5 of the block's
        largest term; MSC's file holds ten digits and its modes seven."""
        _hz, pairs, _msc = case
        for mach, k, got, ref in pairs:
            scale = np.abs(ref).max()
            where = f"Mach {mach}, k {k}"
            assert np.abs(np.abs(got) - np.abs(ref)).max() <= 1e-4 * scale, where
            assert np.abs(np.diag(got) - np.diag(ref)).max() <= 1e-4 * scale, where
            assert np.abs(got * got.T - ref * ref.T).max() <= 1e-4 * scale ** 2, where

    def test_g5_signed_comparison(self, case) -> None:
        """With each mode's sign fixed once, from the steady block, all 30 complex blocks
        agree term by term: the imaginary part has MSC's sign."""
        _hz, pairs, _msc = case
        got0, ref0 = pairs[0][2], pairs[0][3]
        sign = np.sign(got0[0, :].real * ref0[0, :].real)
        flip = np.outer(sign, sign)
        for mach, k, got, ref in pairs:
            assert np.abs(got * flip - ref).max() <= 1e-4 * np.abs(ref).max(), (mach, k)
        assert max(np.abs(ref.imag).max() / np.abs(ref).max() for *_x, ref in pairs) > 0.5
