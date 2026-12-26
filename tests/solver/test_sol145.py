"""SOL 145, flutter by the PK method (#149): the gates of ``flutter_sol145_pk.md`` §5.

G1 and G3 put the shipped solver on MSC.NASTRAN's own matrices and score it against the
flutter summary MSC printed for them, so that the solution of [MSC-AAUG-2021-3]
Eq. 2-172 is in question and nothing else.  G2 is end to end at the operating condition.
"""
import math
import re
import warnings
from pathlib import Path

import numpy as np
import pytest

from sbeam.assembly.load_vector import build_grid_index
from sbeam.assembly.reduction import reduce_to_aset
from sbeam.assembly.stiffness import assemble_global_stiffness
from sbeam.parser.bdf_reader import parse_bdf
from sbeam.solver.gaf import qgg_at
from sbeam.solver.sol144_diverg import divergence_roots
from sbeam.solver.sol144_util import AeroCache
from sbeam.solver.sol145 import (
    FlutterCurve, FlutterRoot, ModalAero, K_SLOPE, find_crossings, follow_branches,
    pk_roots, run_sol145, solve_curve,
)
from tests.integration.test_verification import _read_msc_op4

ROOT = Path(__file__).parents[2]
DATA = ROOT / "tests" / "integration" / "data"
GOLAND = ROOT / "sample" / "goland_wing" / "goland_wing_flutter.bdf"
V29 = ROOT / "tests" / "integration" / "bdf" / "v29_bah_plane_qhh.bdf"


def _quiet_parse(path=None, text=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return parse_bdf(path or "deck.bdf", text=text)


def _quiet_run(bulk, sc):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return run_sol145(bulk, sc)


# ---------------------------------------------------------------------------
# The solution of Eq. 2-172 on closed forms
# ---------------------------------------------------------------------------

class TestClosedForms:
    def test_no_air_gives_the_damped_structure(self) -> None:
        """Q = 0: p = −ζω ± iω√(1 − ζ²) with ζ = b/(2mω), whatever the speed."""
        m, w, zeta = np.diag([2.0, 3.0]), np.array([10.0, 25.0]), np.array([0.02, 0.05])
        k = m * w ** 2
        b = np.diag(2.0 * zeta * w * np.diag(m))
        roots, n_zero = pk_roots(m, b, k, lambda _k: np.zeros((2, 2), complex), 1.0, 1.2,
                                 50.0)
        assert n_zero == 0 and len(roots) == 2
        for r, wi, zi in zip(roots, w, zeta):
            assert r.eigenvalue == pytest.approx(
                complex(-zi * wi, wi * math.sqrt(1 - zi ** 2)), rel=1e-12)
            assert r.frequency == pytest.approx(r.eigenvalue.imag / (2 * math.pi))
            assert r.damping == pytest.approx(2 * r.eigenvalue.real / r.eigenvalue.imag)
            assert r.kfreq == pytest.approx(r.eigenvalue.imag * 1.0 / (2 * 50.0))

    def test_one_degree_of_freedom_with_stiffness_and_damping_from_the_air(self) -> None:
        """Qᴿ = a, Qᴵ = −c·k, constants: m p² + ¼ρc̄V·c·p + (K − ½ρV²a) = 0 exactly,
        and the real root crosses zero at the divergence speed V² = 2K/(ρa)."""
        m, stiff, a, c, refc, rho = 1.5, 400.0, 0.8, 0.6, 2.0, 1.2
        q_form = lambda _k: np.array([[complex(a, -c)]])                    # noqa: E731
        v_div = math.sqrt(2 * stiff / (rho * a))
        for v in (0.5 * v_div, 1.2 * v_div):
            roots, _ = pk_roots(np.array([[m]]), np.zeros((1, 1)), np.array([[stiff]]),
                                q_form, refc, rho, v)
            exact = np.roots([m, 0.25 * rho * refc * v * c, stiff - 0.5 * rho * v * v * a])
            if v < v_div:
                assert len(roots) == 1 and not roots[0].is_real
                assert roots[0].eigenvalue == pytest.approx(
                    exact[np.argmax(exact.imag)], rel=1e-12)
            else:
                assert [r.is_real for r in roots] == [True, True]
                assert [r.eigenvalue.real for r in roots] == pytest.approx(
                    sorted(exact.real), rel=1e-12)
                # Eq. 2-176 p. 79 in the form MSC prints: g = p·c̄/(ln 2·V)
                assert roots[1].damping == pytest.approx(
                    roots[1].eigenvalue.real * refc / (math.log(2) * v))
        curve = solve_curve(np.array([[m]]), np.zeros((1, 1)), np.array([[stiff]]), q_form,
                            refc, rho, [1.001 * v_div, 1.01 * v_div, 1.05 * v_div])
        assert curve.crossings == []                 # already unstable: no crossing
        assert [v for _b, v in curve.born_unstable] == [1.001 * v_div]

    def test_a_rigid_mode_the_air_does_not_restore_is_counted_not_listed(self) -> None:
        """K = 0 and a zero column of Qᴿ: one root at zero, one real root −b/m."""
        q_form = lambda _k: np.array([[complex(0.0, -2.0)]])                # noqa: E731
        roots, n_zero = pk_roots(np.eye(1), np.zeros((1, 1)), np.zeros((1, 1)), q_form,
                                 1.0, 1.0, 10.0)
        assert n_zero == 1 and len(roots) == 1
        assert roots[0].eigenvalue == pytest.approx(-0.25 * 10.0 * 2.0)

    def test_k_is_iterated_to_the_k_of_the_root(self) -> None:
        """Qᴿ = a·k²: the stiffness the root sees depends on its own frequency.  With
        s = ½ρV²a(c̄/2V)², −mω² + K − sω² = 0: ω² = K/(m + s) exactly."""
        m, stiff, a, refc, rho, v = 1.0, 900.0, 0.5, 2.0, 1.2, 30.0
        s = 0.5 * rho * v * v * a * (refc / (2 * v)) ** 2
        roots, _ = pk_roots(np.array([[m]]), np.zeros((1, 1)), np.array([[stiff]]),
                            lambda k: np.array([[complex(a * k * k, 0.0)]]), refc, rho, v,
                            eps=1e-10)
        assert roots[0].eigenvalue.imag == pytest.approx(math.sqrt(stiff / (m + s)),
                                                         rel=1e-8)
        loose, _ = pk_roots(np.array([[m]]), np.zeros((1, 1)), np.array([[stiff]]),
                            lambda k: np.array([[complex(a * k * k, 0.0)]]), refc, rho, v)
        # MSC's default EPS = 1e-3 on k (Eq. 2-179 p. 80)
        assert abs(loose[0].kfreq - roots[0].kfreq) < 1e-3

    def test_an_iteration_that_does_not_settle_is_an_error(self) -> None:
        # below k = 1 the air stiffens the mode far above it; above, it softens it below
        jump = lambda k: np.array([[complex(-3000.0 if k < 1.0 else 0.5, 0.0)]])  # noqa: E731
        with pytest.raises(ValueError, match="has not converged at V = 30"):
            pk_roots(np.eye(1), np.zeros((1, 1)), np.array([[400.0]]), jump, 2.0, 1.2, 30.0)

    def test_a_root_the_iteration_loses_is_an_error_not_a_shorter_list(self) -> None:
        """Qᴿ = a·k² again, with s > m: the exact root ω² = K/(m + s) exists, but at the
        k of the k = 0 root the stiffness K − s·ω₀² is negative and the equation has no
        oscillatory root.  The roots found so far are not returned (rule 9; review of
        #149)."""
        m, stiff, refc, rho, v = 1.0, 900.0, 2.0, 1.2, 30.0
        a = 1.2 * m / (0.5 * rho * v * v * (refc / (2 * v)) ** 2)      # s = 1.2·m
        with pytest.raises(ValueError, match="root near 4.77.* Hz at V = 30 is lost"):
            pk_roots(np.array([[m]]), np.zeros((1, 1)), np.array([[stiff]]),
                     lambda k: np.array([[complex(a * k * k, 0.0)]]), refc, rho, v)

    def test_speeds_are_solved_in_ascending_order(self) -> None:
        """A crossing is between neighbouring speeds: the order on the FLFACT is not
        the order of the summary (review of #149)."""
        args = (np.eye(1), np.zeros((1, 1)), np.array([[400.0]]),
                lambda k: np.array([[complex(0.0, 0.02 * max(k, K_SLOPE))]]), 2.0, 1.2)
        up = solve_curve(*args, [10.0, 20.0, 30.0])
        mixed = solve_curve(*args, [30.0, 10.0, 20.0])
        assert mixed.velocities == [10.0, 20.0, 30.0]
        assert [r.eigenvalue for row in mixed.roots for r in row] == [
            r.eigenvalue for row in up.roots for r in row]


class TestCurves:
    @staticmethod
    def _root(v, p):
        p = complex(p)
        if p.imag == 0.0:
            return FlutterRoot(0.0, v, p.real, 0.0, p)
        return FlutterRoot(p.imag / v, v, 2 * p.real / p.imag, p.imag / (2 * math.pi), p)

    def _curve(self, table):
        roots = [[self._root(v, p) for p in ps] for v, ps in table]
        follow_branches(roots)
        curve = FlutterCurve(0.0, 1.0, 1.0, [v for v, _ in table], roots,
                             [0] * len(table))
        find_crossings(curve)
        return curve

    def test_branches_follow_the_root_not_the_order_in_frequency(self) -> None:
        """Two roots pass each other in frequency: POINT 1 changes root, the branch
        does not."""
        curve = self._curve([(10.0, [-1 + 10j, -2 + 12j]), (20.0, [-1.5 + 11.2j, -1 + 11j]),
                             (30.0, [-2 + 10j, 0.5 + 12.4j])])
        assert [r.eigenvalue for r in curve.branch(0)] == [-1 + 10j, -1 + 11j, 0.5 + 12.4j]
        assert [r.eigenvalue for r in curve.point(1)] == [-1 + 10j, -1.5 + 11.2j, -2 + 10j]
        (c,) = curve.crossings
        assert (c.kind, c.direction, c.branch) == ("FLUTTER", "ONSET", 0)
        g0, g1 = 2 * -1 / 11, 2 * 0.5 / 12.4
        assert c.velocity == pytest.approx(20.0 + 10.0 * -g0 / (g1 - g0))
        assert (c.v_below, c.v_above) == (20.0, 30.0)

    def test_a_real_root_through_zero_is_divergence_and_its_return_an_end(self) -> None:
        curve = self._curve([(1.0, [-2.0]), (2.0, [2.0]), (3.0, [-1.0])])
        assert [(c.kind, c.direction, c.velocity) for c in curve.crossings] == [
            ("DIVERGENCE", "ONSET", pytest.approx(1.5)),
            ("DIVERGENCE", "END", pytest.approx(2.0 + 2.0 / 3.0))]

    def test_a_pair_of_real_roots_that_becomes_an_oscillation_starts_a_new_curve(self):
        curve = self._curve([(1.0, [-3.0, -1.0]), (2.0, [-2 + 1j])])
        assert curve.n_branches == 3 and curve.crossings == []

    def test_damping_at_round_off_is_no_sign(self) -> None:
        curve = self._curve([(1.0, [-1e-14 + 50j]), (2.0, [2e-14 + 50j])])
        assert curve.crossings == [] and curve.born_unstable == []

    def test_roots_that_do_not_number_twice_the_modes_are_reported(self) -> None:
        """Qᴿ = a·k² with the mass the air adds near the structure's own: the root of
        k = 0 is found, and the count is right; a list one root short is flagged."""
        args = (np.eye(1), np.zeros((1, 1)), np.array([[900.0]]),
                lambda k: np.array([[complex(0.5 * k * k, 0.0)]]), 2.0, 1.2)
        curve = solve_curve(*args, [30.0])
        assert curve.miscount == []
        short = solve_curve(np.eye(2), np.zeros((2, 2)), np.diag([900.0, 0.0]),
                            lambda k: np.zeros((2, 2), dtype=complex), 2.0, 1.2, [30.0])
        assert short.miscount == [] and short.n_zero == [2]
        curve.roots[0].clear()
        from sbeam.results.f06_sol145 import _crossings
        curve.miscount = [(30.0, -2)]
        text = "\n".join(_crossings(curve, type("R", (), {"vref": 1.0})()))
        assert "AT VELOCITY 3.000000E+01 THE ROOTS FOUND ARE 2 FEWER THAN TWICE" in text

    def test_a_neutral_listed_speed_does_not_hide_the_crossing(self) -> None:
        """Damping −, 0, + over three speeds: one onset, between the signed speeds."""
        curve = self._curve([(1.0, [-1 + 50j]), (2.0, [0 + 50j]), (3.0, [1 + 50j])])
        (c,) = curve.crossings
        assert (c.direction, c.v_below, c.v_above) == ("ONSET", 1.0, 3.0)
        assert c.velocity == pytest.approx(2.0)


# ---------------------------------------------------------------------------
# G1, G3: MSC's own matrices against MSC's printed flutter summary
# ---------------------------------------------------------------------------

def _msc_summary():
    """{(point, Mach): rows} of the summaries and the ten eigenvalues MSC printed."""
    points, lam, cur = {}, [], None
    for line in (DATA / "bah_plane_flutter.f06").read_text().splitlines():
        m = re.search(r"POINT =\s+(\d+)\s+MACH NUMBER =\s+([\d.]+)", line)
        if m:
            cur = (int(m.group(1)), float(m.group(2)))
            points.setdefault(cur, [])
            continue
        p = line.split()
        if cur is None and len(p) == 7 and p[0].isdigit() and len(lam) < 10:
            lam.append(float(p[2]))
        elif cur is not None and len(p) == 7:
            try:
                points[cur].append([float(x) for x in p])
            except ValueError:
                pass                                  # a heading or a message line
    return points, np.array(lam)


def msc_interpolation(ks, qs):
    """MSC's interpolation of Q for the PK method, [MSC-AAUG-2021-3] Eq. 2-158 to 2-161
    p. 74: Qᴿ and Qᴵ/k fitted on |k − k_j|³ + |k + k_j|³, even in k."""
    ks = np.asarray(ks, float)
    n = len(ks)
    a = np.ones((n + 1, n + 1))
    a[n, n] = 0.0
    a[:n, :n] = (np.abs(ks[:, None] - ks[None, :]) ** 3
                 + np.abs(ks[:, None] + ks[None, :]) ** 3)                 # Eq. 2-160
    a_inv = np.linalg.inv(a)
    values = np.asarray(qs).real + 1j * np.asarray(qs).imag / ks[:, None, None]

    def q_form(k):
        b = np.ones(n + 1)
        b[:n] = np.abs(k - ks) ** 3 + np.abs(k + ks) ** 3                  # Eq. 2-161
        return np.tensordot((a_inv @ b)[:n], values, axes=1)               # Eq. 2-158
    return q_form


class TestAgainstMscOnItsOwnMatrices:
    """The BAH wing with a tail (pyNastran's ``bah_plane``): MSC's QHH, MSC's
    eigenvalues, MSC's interpolation; the roots against the f06 MSC wrote."""

    K_CARD_1 = (0.001, 0.05, 0.10, 0.20, 0.50, 1.0, 1.2, 1.5)
    K_CARD_2 = (2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 10.0)
    REFC, RHO = 4.0, 1.225

    @pytest.fixture(scope="class")
    def msc(self):
        points, lam = _msc_summary()
        blocks = _read_msc_op4(DATA / "bah_plane_qhh.op4")
        order = [(m, k) for ks in (self.K_CARD_1, self.K_CARD_2) for m in (0.0, 0.2)
                 for k in ks]
        q_forms = {}
        for mach in (0.0, 0.2):
            table = sorted((k, q) for (m, k), q in zip(order, blocks) if m == mach)
            q_forms[mach] = msc_interpolation([k for k, _ in table], [q for _, q in table])
        return points, lam, q_forms

    def test_the_reference_is_what_the_test_takes_it_for(self, msc) -> None:
        points, lam, _ = msc
        assert lam[2:4] == pytest.approx([2.377467e2, 5.563491e2])
        assert sorted(points) == [(p, m) for p in range(1, 11) for m in (0.0, 0.2)]
        assert all(len(points[(p, 0.2)]) == 30 for p in range(1, 11))
        # MSC's flutter point, read off POINT 4 as its guide does (linear in g)
        rows = points[(4, 0.2)]
        lo, hi = rows[25], rows[26]
        assert (lo[2], hi[2]) == pytest.approx((392.06897, 406.55173))
        assert lo[3] < 0.0 < hi[3]
        assert lo[2] + (hi[2] - lo[2]) * -lo[3] / (hi[3] - lo[3]) == pytest.approx(
            394.026, abs=1e-3)

    def test_g1_every_oscillatory_root_mach_0_2(self, msc) -> None:
        """POINT 3 to 10 at all 30 speeds, with MSC's EPS = 1e-3: |Δp|/|p| ≤ 2e-4
        (measured 6e-5; iterated to EPS = 1e-7 instead it is 4e-4, so the iteration
        stops where MSC's does).  POINT 1 and 2 are the two rigid-body modes, whose
        roots near zero rest on the last digits of QHH."""
        points, lam, q_forms = msc
        velocities = [row[2] for row in points[(3, 0.2)]]
        curve = solve_curve(np.eye(10), np.zeros((10, 10)), np.diag(lam), q_forms[0.2],
                            self.REFC, self.RHO, velocities, mach=0.2)
        worst = 0.0
        for point in range(3, 11):
            for i, row in enumerate(points[(point, 0.2)]):
                ref = complex(row[5], row[6])
                got = min(curve.roots[i], key=lambda r: abs(r.eigenvalue - ref))
                worst = max(worst, abs(got.eigenvalue - ref) / abs(ref))
                assert got.frequency == pytest.approx(row[4], rel=2e-4)
                assert got.damping == pytest.approx(row[3], abs=3e-4)
                assert got.kfreq == pytest.approx(row[0], abs=1e-4 * max(1.0, row[0]))
        assert worst < 2e-4
        # and the crossing of POINT 4, MSC's flutter point
        flutter = [c for c in curve.crossings if 392.0 < c.velocity < 406.6]
        assert len(flutter) == 1 and flutter[0].kind == "FLUTTER"
        assert flutter[0].velocity == pytest.approx(394.026, rel=2e-4)
        assert flutter[0].frequency == pytest.approx(3.178, rel=2e-4)

    def test_g3_real_roots_mach_0(self, msc) -> None:
        """Past divergence (4774 m/s, Mach 0): MSC's POINT 2 and 3 are real roots, with
        the damping of Eq. 2-176 (measured to 1e-5).  POINT 1 is the rigid-body root
        near zero.  The two stable real roots of the same solution (−802 and −137 1/s at
        4774 m/s) are not in MSC's summary; sbeam lists them."""
        points, lam, q_forms = msc
        for i in (0, 10, 21):
            v = points[(2, 0.0)][i][2]
            roots, _ = pk_roots(np.eye(10), np.zeros((10, 10)), np.diag(lam), q_forms[0.0],
                                self.REFC, self.RHO, v)
            real = [r for r in roots if r.is_real and r.eigenvalue.real > 1.0]
            assert len(real) == 2
            assert len([r for r in roots if r.is_real and r.eigenvalue.real < -1.0]) == 2
            for got, point in zip(real, (2, 3)):
                row = points[(point, 0.0)][i]
                assert (row[0], row[4], row[6]) == (0.0, 0.0, 0.0)
                assert got.eigenvalue.real == pytest.approx(row[5], rel=1e-4)
                assert got.damping == pytest.approx(row[3], rel=1e-4)

    def test_g3_point_1_is_the_root_at_zero_with_the_same_damping_form(self, msc) -> None:
        """The note's G3 names POINT 1 (g = 3.146e-4 at 4774.3 m/s).  It is the
        rigid-body root near zero (ruled, #152: sbeam counts such a root and does not
        list it).  MSC's damping for every row of it is p·c̄/(ln 2·V) of the printed
        eigenvalue: the form sbeam uses for a real root.

        The root itself is not a number to gate.  An aircraft free in plunge and pitch
        has a double root at zero (height, and a steady climb at zero incidence), which
        round-off splits into ± the square root of the error: MSC prints one root of
        |p|·c̄/2V between 1e-4 and 2e-3; on the same single-precision matrices sbeam
        finds a ± pair of 1.5e-5 at 4774 m/s."""
        points, lam, q_forms = msc
        rows = [r for mach in (0.0, 0.2) for r in points[(1, mach)]]
        assert len(rows) == 52
        for k, _inv, v, g, f, re_p, im_p in rows:
            assert (k, f, im_p) == (0.0, 0.0, 0.0)
            assert 9e-5 < abs(re_p) * self.REFC / (2.0 * v) < 3e-3
            assert re_p * self.REFC / (math.log(2.0) * v) == pytest.approx(g, rel=2e-5)
        _roots, n_zero = pk_roots(np.eye(10), np.zeros((10, 10)), np.diag(lam),
                                  q_forms[0.0], self.REFC, self.RHO, 4774.2998)
        assert n_zero == 2
        first = points[(1, 0.0)][0]
        assert (first[2], first[3]) == pytest.approx((4774.3, 3.146e-4), rel=1e-3)


# ---------------------------------------------------------------------------
# G2: end to end on the BAH wing with a tail
# ---------------------------------------------------------------------------

class TestBahPlaneEndToEnd:
    """V29's deck with FLUTTER and FLFACT: sbeam's modes, sbeam's doublet lattice at each
    iterated k, against the flutter point MSC printed for the model (394.03 m/s,
    3.178 Hz).  The model is full span, so the antisymmetric modes are solved too; they
    do not couple with the symmetric ones and have a flutter point of their own."""

    @pytest.fixture(scope="class")
    def result(self):
        text = V29.read_text()
        text = text.replace("SOL 103", "SOL 145").replace("MODEXP(OP4) = 1\n",
                                                          "FMETHOD = 501\n")
        # the modes below 22.2 Hz: MSC's eight symmetric ones and their antisymmetric
        # neighbours (EIGRL ND = 14)
        text = text.replace("EIGRL,401,,,24", "EIGRL,401,,,14")
        text = text.replace("BEGIN BULK\n", "BEGIN BULK\nFLUTTER,501,PK,1,2,3\n"
                            "FLFACT,1,1.\nFLFACT,2,.2\n"
                            "FLFACT,3,377.58621,392.06897,406.55173\n")
        assert "EIGRL,401,,,14" in text and "FMETHOD = 501" in text
        cc, bulk = _quiet_parse(text=text)
        return _quiet_run(bulk, cc.subcases[0])

    def test_g2_flutter_point_is_mscs(self, result) -> None:
        (curve,) = result.curves
        assert (curve.mach, curve.density, result.n_rigid) == (0.2, 1.225, 2)
        near = [c for c in curve.crossings if 392.0 < c.velocity < 406.6
                and abs(c.frequency - 3.178) < 0.05]
        assert len(near) == 1
        assert (near[0].kind, near[0].direction) == ("FLUTTER", "ONSET")
        assert near[0].velocity == pytest.approx(394.026, rel=5e-3)
        assert near[0].frequency == pytest.approx(3.178, rel=5e-3)

    def test_the_root_before_and_after_is_mscs_point_4(self, result) -> None:
        """MSC's POINT 4 at 392.07 and 406.55 m/s: g = −0.00149 and +0.00952."""
        (curve,) = result.curves
        points, _ = _msc_summary()
        for i, j in ((1, 25), (2, 26)):
            row = points[(4, 0.2)][j]
            got = min(curve.roots[i], key=lambda r: abs(r.eigenvalue - complex(row[5], row[6])))
            assert got.frequency == pytest.approx(row[4], rel=2e-3)
            assert got.damping == pytest.approx(row[3], abs=1e-3)


# ---------------------------------------------------------------------------
# The Goland wing: G5 (state space of #147), G6 (divergence)
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def goland():
    cc, bulk = _quiet_parse(GOLAND)
    return cc, bulk, _quiet_run(bulk, cc.subcases[0])


class TestGoland:
    def test_summary_order_and_counts(self, goland) -> None:
        _cc, bulk, r = goland
        (curve,) = r.curves
        assert curve.velocities == pytest.approx(np.linspace(100.0, 200.0, 11))
        assert (r.method, r.eps, r.vref, r.nvalue, r.n_rigid) == ("PK", 1e-3, 1.0, None, 0)
        assert len(r.mode_freqs) == 20 and set(curve.n_zero) == {0}
        for roots in curve.roots:
            reals = [x for x in roots if x.is_real]
            assert roots[:len(reals)] == reals
            assert [x.eigenvalue.real for x in reals] == sorted(x.eigenvalue.real for x in reals)
            freqs = [x.frequency for x in roots[len(reals):]]
            assert freqs == sorted(freqs)
            # one root per mode, or two real roots where a mode no longer oscillates
            assert len(roots) - len(reals) + len(reals) // 2 <= 20 <= len(roots)
        assert any("MKAERO1 is not used" in n for n in r.notes)

    def test_two_flutter_points_a_symmetric_and_an_antisymmetric(self, goland) -> None:
        """Every mode comes twice (two wings clamped separately), so the flap-torsion
        root crosses twice.  The symmetric one is the 148.63 m/s of the two-mode solve
        (``tests/integration/test_goland_flutter.py``), here with 20 modes and read
        between 140 and 150 m/s."""
        (curve,) = goland[2].curves
        onsets = [c for c in curve.crossings if c.direction == "ONSET"]
        assert [c.kind for c in onsets[:2]] == ["FLUTTER", "FLUTTER"]
        assert [(c.v_below, c.v_above) for c in onsets[:2]] == [(140.0, 150.0)] * 2
        assert onsets[1].velocity == pytest.approx(148.63, rel=0.005)
        assert onsets[1].frequency == pytest.approx(10.2, rel=0.01)
        assert curve.born_unstable == []

    def test_density_ratio_scales_the_air(self, goland) -> None:
        """Half the density at √2 the speed is the same dynamic pressure and, with no
        damping from the air (k = 0 real roots aside), not the same root: but the real
        roots, which depend on ½ρV²·Qᴿ(0) and ρV·Qᴵ/k, obey p(ρ/2, √2V) from the
        equation itself.  Checked on the whole equation at one point instead: the roots
        at density ratio 0.5 equal those of a deck with RHOREF halved."""
        _cc, bulk, _r = goland
        text = GOLAND.read_text().replace("FLFACT, 11, 1.0", "FLFACT, 11, 0.5") \
            .replace("FLFACT, 13, 100.0, THRU, 200.0, 11", "FLFACT, 13, 150.0")
        cc_a, bulk_a = _quiet_parse(text=text)
        half = text.replace("FLFACT, 11, 0.5", "FLFACT, 11, 1.0") \
            .replace("AERO, 0, 100.0, 1.83, 1.225, 0, 0", "AERO, 0, 100.0, 1.83, 0.6125, 0, 0")
        assert half != text and "0.6125" in half
        cc_b, bulk_b = _quiet_parse(text=half)
        a = _quiet_run(bulk_a, cc_a.subcases[0]).curves[0]
        b = _quiet_run(bulk_b, cc_b.subcases[0]).curves[0]
        assert (a.density_ratio, a.density, b.density_ratio, b.density) == (
            0.5, 0.6125, 1.0, 0.6125)
        assert [x.eigenvalue for x in a.roots[0]] == pytest.approx(
            [x.eigenvalue for x in b.roots[0]], rel=1e-12)

    def test_looping_is_density_then_mach_then_velocity(self) -> None:
        """[MSC-AAUG-2021-3] Table 3-3 p. 135."""
        text = GOLAND.read_text().replace("FLFACT, 11, 1.0", "FLFACT, 11, 1.0, 0.8") \
            .replace("FLFACT, 12, 0.5", "FLFACT, 12, 0.0, 0.5") \
            .replace("FLFACT, 13, 100.0, THRU, 200.0, 11", "FLFACT, 13, 120.0, 150.0") \
            .replace("EIGRL, 1, , , 20", "EIGRL, 1, , , 4")
        cc, bulk = _quiet_parse(text=text)
        r = _quiet_run(bulk, cc.subcases[0])
        assert [(c.density_ratio, c.mach) for c in r.curves] == [
            (1.0, 0.0), (1.0, 0.5), (0.8, 0.0), (0.8, 0.5)]
        assert all(c.velocities == [120.0, 150.0] for c in r.curves)

    def test_an_output_request_sol_145_does_not_act_on_is_warned(self) -> None:
        text = GOLAND.read_text().replace("  FMETHOD = 10\n",
                                          "  FMETHOD = 10\n  DISPLACEMENT = ALL\n") \
            .replace("FLFACT, 13, 100.0, THRU, 200.0, 11", "FLFACT, 13, 100.0") \
            .replace("EIGRL, 1, , , 20", "EIGRL, 1, , , 2")
        cc, bulk = _quiet_parse(text=text)
        with pytest.warns(UserWarning, match="DISPLACEMENT requested; SOL 145 prints"):
            run_sol145(bulk, cc.subcases[0])

    def test_lmodes_and_structural_damping(self) -> None:
        """PARAM,LMODES keeps the lowest modes; SDAMPING → TABDMP1 gives b = g·ω·m, so
        with the air thin enough to do nothing the damping printed is g."""
        text = GOLAND.read_text().replace("  FMETHOD = 10\n",
                                          "  FMETHOD = 10\n  SDAMPING = 7\n") \
            .replace("FLFACT, 11, 1.0", "FLFACT, 11, 1.0E-9") \
            .replace("FLFACT, 13, 100.0, THRU, 200.0, 11", "FLFACT, 13, 100.0") \
            .replace("ENDDATA", "PARAM, LMODES, 6\nTABDMP1, 7\n+, 0.0, 0.03, 100.0, 0.03, "
                                "ENDT\nENDDATA")
        cc, bulk = _quiet_parse(text=text)
        r = _quiet_run(bulk, cc.subcases[0])
        assert len(r.mode_freqs) == 6 and r.damping_g == pytest.approx([0.03] * 6)
        roots = r.curves[0].roots[0]
        assert [x.frequency for x in roots] == pytest.approx(
            r.mode_freqs * np.sqrt(1 - 0.015 ** 2), rel=1e-6)
        # g = 2·Re p/Im p = −2ζ/√(1 − ζ²) with ζ = g/2
        assert [x.damping for x in roots] == pytest.approx(
            [-0.03 / math.sqrt(1 - 0.015 ** 2)] * 6, rel=1e-6)
        assert any("lowest 6 of 20" in n for n in r.notes)

    def test_g6_divergence_is_the_static_one(self, goland) -> None:
        """The speed at which a real root crosses zero against the static eigenproblem
        K φ = q·Q(k = 0) φ.  On the 20 modes of the run the two are one equation
        (p = 0 in Eq. 2-172): 1e-3, the straight line between speeds 2 % apart.  On the
        a-set, with no modes (the eigenproblem of SOL 144 DIVERG), the modal speed is
        0.9 % high: truncation to 20 modes (281.04 with 20, 278.62 with 40, 278.58 with
        80 against 278.58; review of #149)."""
        from sbeam.solver.sol103 import run_sol103
        cc0, bulk, _r = goland
        gi = build_grid_index(bulk)
        cache = AeroCache(bulk, gi)
        red = reduce_to_aset(bulk, gi, 1)
        k_aa = red.reduce_matrix(assemble_global_stiffness(bulk), dense=True)
        q_aa = red.reduce_matrix(np.asarray(qgg_at(cache.get(0.5), 0.0, 1.83)))
        q_div = divergence_roots(k_aa, q_aa, 1)[0][0]
        v_div = math.sqrt(2.0 * q_div / 1.225)
        speeds = ", ".join(f"{f * v_div:.4f}" for f in (0.97, 0.99, 1.01, 1.03))
        text = GOLAND.read_text().replace("FLFACT, 13, 100.0, THRU, 200.0, 11",
                                          f"FLFACT, 13, {speeds}")
        cc, bulk2 = _quiet_parse(text=text)
        curve = _quiet_run(bulk2, cc.subcases[0]).curves[0]
        div = [c for c in curve.crossings if c.kind == "DIVERGENCE"]
        assert div and div[0].direction == "ONSET" and div[0].frequency == 0.0
        # the same equation on the modes of the run
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            modes = run_sol103(bulk, cc0.subcases[0])
        phi = np.asarray(modes.mode_shapes)
        k_hh = np.diag(np.asarray(modes.generalized_masses) * np.asarray(modes.eigenvalues))
        q_hh = phi.T @ np.asarray(qgg_at(cache.get(0.5), 0.0, 1.83)) @ phi
        inv_q = np.linalg.eigvals(np.linalg.solve(k_hh, q_hh.real))
        v_modal = math.sqrt(2.0 / (1.225 * max(x.real for x in inv_q if abs(x.imag) < 1e-9)))
        assert div[0].velocity == pytest.approx(v_modal, rel=1e-3)
        assert 0.005 < v_modal / v_div - 1.0 < 0.01          # truncation, and its sign

    def test_modal_aero_is_the_gaf_export(self, goland) -> None:
        """Q_hh from the pressure chain equals Φᵀ Q_gg Φ of the GAF export at k > 0 and
        at k = 0, and the form handed to the solver is Qᴿ + i·Qᴵ/k."""
        from sbeam.solver.sol103 import run_sol103
        cc, bulk, _r = goland
        gi = build_grid_index(bulk)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            phi = np.asarray(run_sol103(bulk, cc.subcases[0]).mode_shapes)[:, :6]
            aero = AeroCache(bulk, gi).get(0.5)
        modal = ModalAero(aero, phi, 1.83)
        for k in (0.0, 0.3):
            ref = phi.T @ qgg_at(aero, k, 1.83) @ phi
            assert modal.q_hh(k) == pytest.approx(ref, rel=1e-10, abs=1e-12)
        q = modal.q_hh(0.3)
        assert modal(0.3) == pytest.approx(q.real + 1j * q.imag / 0.3)
        low = modal(0.0)
        assert low.real == pytest.approx(modal.q_hh(0.0).real)
        assert low.imag == pytest.approx(modal.q_hh(K_SLOPE).imag / K_SLOPE)
        assert modal(0.5 * K_SLOPE) == pytest.approx(low)
