"""SOL 146: dynamic gust response (#16).  Gates of ``docs/25_notes/dynamic_gust_sol146.md``.

G1 (Sears) is ``tests/aero/test_gust_column.py``.  Here: G2 the steady limit, G3 the
Fourier method against a closed form, G4 the gust spectra and the RMS / N₀ integrals,
G5 the refusals, G7 a free aircraft in a long gust, G8 the correlation coefficient.
"""
import math
import warnings
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad, solve_ivp

from sbeam.aero.aero_model import build_aero_model
from sbeam.aero.integration import build_djx
from sbeam.aero.unsteady import gust_incidence, pressure_operator
from sbeam.assembly.load_vector import build_grid_index
from sbeam.assembly.mass_matrix import assemble_global_mass
from sbeam.assembly.reduction import reduce_to_aset
from sbeam.assembly.stiffness import assemble_global_stiffness
from sbeam.aero.coupling import build_qaa
from sbeam.model.dynamic import Tabrndg
from sbeam.model.maneuver import Tabled1
from sbeam.parser.bdf_reader import parse_bdf
from sbeam.solver.sol103 import run_sol103
from sbeam.solver.sol146 import (
    fourier_coefficients, fourier_series, random_statistics, rigid_modes, rms_and_n0,
    run_sol146,
)

DECK = Path(__file__).parent.parent / "integration" / "bdf" / "v30_goland_gust.bdf"


def _run(tmp_path, edits=(), name="case.bdf", mach=0.0):
    """Run the V30 deck after text replacements; each must match exactly once."""
    text = DECK.read_text()
    for old, new in edits:
        assert text.count(old) == 1, old
        text = text.replace(old, new)
    path = tmp_path / name
    path.write_text(text)
    cc, bulk = parse_bdf(str(path))
    grid_index = build_grid_index(bulk)
    aero = build_aero_model(bulk, grid_index=grid_index, mach=mach)
    return cc, bulk, aero, run_sol146(bulk, cc.subcases[0], aero)


def _channel(result, tag):
    return [c.tag for c in result.channels].index(tag)


def _one_minus_cosine(length_s: float, peak: float) -> tuple[str, np.ndarray, np.ndarray]:
    """A TABLED1 15 of a 1 − cos pulse, and its points."""
    ts = np.linspace(0.0, length_s, 41)
    ys = 0.5 * peak * (1.0 - np.cos(2.0 * np.pi * ts / length_s))
    pairs = [f"{t:.6f}, {y:.8f}" for t, y in zip(ts, ys)] + [f"{length_s + 0.5:.6f}, 0.0"]
    rows = ["+, " + ", ".join(pairs[i:i + 4]) for i in range(0, len(pairs), 4)]
    rows[-1] += ", ENDT"
    return "TABLED1, 15\n" + "\n".join(rows), ts, ys


TRIANGLE = "TABLED1, 15\n+, 0.0, 0.0, 0.1, 0.5, 0.2, 0.0, 0.3, 0.0, ENDT"


class _TimeMarch:
    """The modal equations of a gust run integrated in time, with quasi-steady
    aerodynamics: the pressure operator at k = 0 acting on the instantaneous incidence
    (slope, less the plunge rate over V, plus the gust angle each box sees at its own
    delay).  Nothing of the Fourier method or of the frequency loop is used:

        m·ü + g·ωn·m·u̇ + m·ωn²·u = q·W·P(0)·(slope·u − plunge·u̇/V + α_g(t − (x − x0)/V))

    The nodal force is the aerodynamic one less M·Φ·(ü + g·ωn·u̇), the summation of
    forces of the solver.  Exact for the run as V → ∞ at fixed q (k → 0); at a real
    speed it leaves out the lag of the lift, which is the difference to expect.
    """

    def __init__(self, cc, bulk, aero, res, *, v, g, alpha, ts, ys, x0=-5.0, q=6125.0,
                 direction=(0.0, 0.0, 1.0)):
        gi = build_grid_index(bulk)
        modes = run_sol103(bulk, cc.subcases[0])
        phi = np.asarray(modes.mode_shapes, dtype=float)
        lam = np.asarray(modes.eigenvalues, dtype=float)
        lam = np.where(rigid_modes(bulk, gi, phi), 0.0, lam)
        m = np.asarray(modes.generalized_masses, dtype=float)
        wn = np.sqrt(lam)
        p0 = pressure_operator(aero, 0.0, 1.83).real
        g_load = aero.require_g_load()
        slope = aero.require_g_slope() @ phi
        plunge = aero.require_g_cp() @ phi
        w = (g_load @ phi).T @ aero.skj
        n_z = np.array([b.normal for b in aero.boxes]) @ np.asarray(direction)
        x = np.array([b.colloc[0] for b in aero.boxes])
        n = len(m)

        def gust(t):
            return alpha * n_z * np.interp(t - (x - x0) / v, ts, ys, left=0.0, right=0.0)

        def rhs(t, y):
            u, du = y[:n], y[n:]
            force = q * (w @ (p0 @ (slope @ u - plunge @ du / v + gust(t))))
            return np.concatenate([du, force / m - lam * u - g * wn * du])

        sol = solve_ivp(rhs, (0.0, res.times[-1]), np.zeros(2 * n), t_eval=res.times,
                        rtol=1e-9, atol=1e-12, max_step=2e-3, method="DOP853")
        u, du = sol.y[:n], sol.y[n:]
        ddu = np.array([rhs(t, sol.y[:, i])[n:] for i, t in enumerate(res.times)]).T
        m_phi = np.asarray(assemble_global_mass(bulk, None) @ phi)
        self.grid_index, self.phi, self.u, self.ddu = gi, phi, u, ddu
        #: (n_t, 6·n_grid) nodal forces: aerodynamic, inertia and modal damping
        self.force = np.array([
            q * (g_load.T @ (aero.skj @ (p0 @ (slope @ u[:, i] - plunge @ du[:, i] / v
                                               + gust(t)))))
            - m_phi @ (ddu[:, i] + g * wn * du[:, i]) for i, t in enumerate(res.times)])
        #: (n_t, n_box, 3) aerodynamic force on each box
        self.box = np.array([
            q * (aero.skj @ (p0 @ (slope @ u[:, i] - plunge @ du[:, i] / v + gust(t))))
            for i, t in enumerate(res.times)]).reshape(len(res.times), -1, 3)
        self.box_y = np.array([b.force_point[1] for b in aero.boxes])
        self.y = {gid: grid.y for gid, grid in bulk.grids.items()}
        self.z = {gid: grid.z for gid, grid in bulk.grids.items()}

    def motion(self, gid, component, derivative=0):
        row = self.phi[6 * self.grid_index[gid] + component - 1]
        return row @ (self.ddu if derivative == 2 else self.u)

    def fin_root(self):
        """Side force FY and bending MX = −z·FY + Mx about the root of the forces on
        grids 202 and 203."""
        rows = np.array([6 * self.grid_index[gid] + 1 for gid in (202, 203)])
        z = np.array([self.z[gid] for gid in (202, 203)])
        fy = self.force[:, rows]
        return fy.sum(axis=1), -(fy * z).sum(axis=1) + self.force[:, rows + 2].sum(axis=1)

    def starboard_root(self):
        """Shear FZ and bending MX about the root of the forces on grids 2 to 13."""
        rows = np.array([6 * self.grid_index[gid] + 2 for gid in range(2, 14)])
        y = np.array([self.y[gid] for gid in range(2, 14)])
        fz = self.force[:, rows]
        return fz.sum(axis=1), (fz * y).sum(axis=1) + self.force[:, rows + 1].sum(axis=1)


#: the deck as a harmonic gust of unit angle, from f = 0
HARMONIC = (("TLOAD1, 11, 14, , , 15", "RLOAD1, 11, 14, , , 1.0"),
            ("  TSTEP = 13\n", ""),
            ("TSTEP, 13, 400, 0.01\n", ""),
            ("TABLED1, 15\n+, 0.0, 0.0, 0.1, 0.5, 0.2, 0.0, 0.3, 0.0, ENDT\n", ""),
            ("GUST, 10, 11, 0.05, -5.0, 100.0", "GUST, 10, 11, 1.0, -5.0, 100.0"))


# ---------------------------------------------------------------------------
# G2: the steady limit
# ---------------------------------------------------------------------------

class TestSteadyLimit:
    def test_g2_gust_force_at_zero_frequency_is_the_incidence_column(self, tmp_path):
        """A gust of zero frequency is an incidence w_g/V on every box: its force is the
        ANGLEA column of the trim solution, which ``integration.build_djx`` builds from
        the box normals by another route.  A lateral gust is the SIDES column."""
        _, bulk, aero, _ = _run(tmp_path)
        chain = aero.require_g_load().T @ aero.skj
        d_jx = build_djx(aero.boxes, ["ANGLEA", "SIDES"], bulk,
                         id_to_k=aero.require_box_id_to_k())
        steady = chain @ aero.ajj_inv_corr @ d_jx
        for col, direction in ((0, [0.0, 0.0, 1.0]), (1, [0.0, 1.0, 0.0])):
            inc = gust_incidence(aero, 0.0, np.array(direction), -5.0)
            gust = chain @ pressure_operator(aero, 0.0, 1.83) @ inc
            assert np.abs(gust.imag).max() == 0.0
            scale = max(np.abs(steady[:, col]).max(), 1.0)
            assert np.abs(gust.real - steady[:, col]).max() < 1.0e-12 * scale
        assert np.abs(steady[:, 0]).max() > 0.1          # the wing has lift
        assert np.abs(steady[:, 1]).max() < 1.0e-12      # and no side force: flat

    def test_low_frequency_tends_to_the_steady_force(self, tmp_path):
        """As k → 0 the doublet-lattice gust force tends to the steady one."""
        _, _, aero, _ = _run(tmp_path)
        chain = aero.require_g_load().T @ aero.skj
        z = np.array([0.0, 0.0, 1.0])
        steady = (chain @ pressure_operator(aero, 0.0, 1.83)
                  @ gust_incidence(aero, 0.0, z, 0.0)).real
        errs = []
        for k in (1.0e-2, 1.0e-3, 1.0e-4):
            f = chain @ pressure_operator(aero, k, 1.83) @ gust_incidence(
                aero, 2.0 * k / 1.83, z, 0.0)
            errs.append(np.abs(f - steady).max() / np.abs(steady).max())
        assert errs[0] > errs[1] > errs[2]
        assert errs[2] < 1.0e-3

    def test_static_response_is_the_direct_static_solution(self, tmp_path):
        """At f = 0 with every mode kept, the modal solution is the static aeroelastic
        solution [K − qQ]u = q·F of the a-set, and the root monitor is the sum of the
        loads on the wing.  This checks the load recovery, reactions included (the
        monitor's grids exclude the clamped root, so no reaction enters here)."""
        _, bulk, aero, res = _run(tmp_path, HARMONIC + (
            ("EIGRL, 1, , , 16", "EIGRL, 1, , , 156"),
            ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.0, 0.25, 1"),
            ("  SDAMPING = 16\n", "")))
        grid_index = build_grid_index(bulk)
        red = reduce_to_aset(bulk, grid_index, 1)
        assert len(res.mode_frequencies_hz) == len(red.free_dofs)
        q = 6125.0
        k_aa = red.reduce_matrix(assemble_global_stiffness(bulk), dense=True)
        q_gg = build_qaa(aero, aero.require_g_load(), aero.require_g_slope())
        f_g = (aero.require_g_load().T @ aero.skj @ pressure_operator(aero, 0.0, 1.83)
               @ gust_incidence(aero, 0.0, np.array([0.0, 0.0, 1.0]), 0.0)).real
        u_a = np.linalg.solve(k_aa - q * red.reduce_matrix(q_gg), q * red.reduce_vector(f_g))
        u_g = np.zeros(6 * len(grid_index))
        u_g[red.free_dofs] = u_a
        load_g = q * (q_gg @ u_g + f_g)
        fz = mx = 0.0
        for gid in range(2, 14):
            row = 6 * grid_index[gid]
            fz += load_g[row + 2]
            mx += load_g[row + 3] + bulk.grids[gid].y * load_g[row + 2]
        got = res.h_load[0]
        assert got[_channel(res, "ROOTS FZ")].real == pytest.approx(fz, rel=1.0e-8)
        assert got[_channel(res, "ROOTS MX")].real == pytest.approx(mx, rel=1.0e-8)
        assert abs(got[_channel(res, "ROOTS FZ")].imag) < 1.0e-9 * abs(fz)
        # and the same loads from the stiffness: K·u summed outboard is the cut load
        assert got[_channel(res, "ROOTP FZ")].real == pytest.approx(fz, rel=1.0e-8)


# ---------------------------------------------------------------------------
# G3: the Fourier method against a closed form
# ---------------------------------------------------------------------------

class TestFourierMethod:
    def test_coefficients_of_a_triangle_are_closed_form(self):
        """A triangle of base 2a and height 1 centred at a: c_n = (a/T)·sinc²(n·a/T)·
        e^{−2πi·n·a/T} (np.sinc is sin(πx)/(πx))."""
        a, period = 0.1, 4.0
        table = Tabled1(tid=1, xs=[0.0, a, 2 * a, 3 * a], ys=[0.0, 1.0, 0.0, 0.0])
        c = fourier_coefficients(table, period, 50)
        n = np.arange(51)
        exact = (a / period) * np.sinc(n * a / period) ** 2 * np.exp(-2j * np.pi * n * a / period)
        assert np.abs(c - exact).max() < 1.0e-14

    def test_g3_one_mode_oscillator_under_a_one_minus_cosine_force(self):
        """G3: m·ẍ + c·ẋ + k·x = F(t), F = ½(1 − cos 2πt/T_g) for 0 ≤ t ≤ T_g, from rest.
        The Fourier series of the force through 1/(k − mω² + iωc) against the equation
        integrated in time.  0.5 % of the peak."""
        m, f_n, zeta, t_g = 1.0, 2.0, 0.05, 0.4
        w_n = 2.0 * math.pi * f_n
        k, c = m * w_n ** 2, 2.0 * zeta * m * w_n
        ts = np.linspace(0.0, t_g, 81)
        table = Tabled1(tid=1, xs=list(ts) + [t_g + 0.1],
                        ys=list(0.5 * (1.0 - np.cos(2.0 * math.pi * ts / t_g))) + [0.0])
        period, n_max = 20.0, 800                      # DF = 0.05 Hz, to 40 Hz
        coeff = fourier_coefficients(table, period, n_max)[1:]
        omegas = 2.0 * math.pi * np.arange(1, n_max + 1) / period
        h = 1.0 / (k - m * omegas ** 2 + 1j * omegas * c)
        times = np.linspace(0.0, 3.0, 301)
        got = fourier_series(h * coeff, omegas, times)

        def force(t):
            return 0.5 * (1.0 - math.cos(2.0 * math.pi * t / t_g)) if t <= t_g else 0.0
        sol = solve_ivp(lambda t, y: [y[1], (force(t) - c * y[1] - k * y[0]) / m],
                        (0.0, 3.0), [0.0, 0.0], t_eval=times, rtol=1e-10, atol=1e-13,
                        max_step=0.002)
        peak = np.abs(sol.y[0]).max()
        assert np.abs(got - sol.y[0]).max() < 0.005 * peak
        assert abs(got[0]) < 1.0e-12 * peak


# ---------------------------------------------------------------------------
# G4: gust spectra, RMS and N0
    def test_g3_discrete_gust_through_the_solver_against_time_integration(self, tmp_path):
        """G3 through ``run_sol146`` (#148): the clamped wing with 16 modes in a 1 − cos
        gust of 0.4 s, at V = 10⁶ m/s and the deck's q, so that k < 2·10⁻⁴ and the
        aerodynamics are steady.  The modal equations are then ordinary differential
        equations, integrated here in time (``_TimeMarch``).  The frequency list (to
        17 Hz at 0.125 Hz, a period of 8 s) holds the gust, and g = 0.1 damps the
        response within the period.  Tolerance of the note, 0.5 % of the peak; measured
        0.02 % on the tip deflection and 0.08 % on the root shear."""
        v = 1.0e6
        table, ts, ys = _one_minus_cosine(0.4, 0.5)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")              # PARAM,Q against the AERO card
            cc, bulk, aero, res = _run(tmp_path, (
                ("AERO, 0, 100.0,", f"AERO, 0, {v},"),
                ("GUST, 10, 11, 0.05, -5.0, 100.0", f"GUST, 10, 11, 0.05, -5.0, {v}"),
                ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.125, 0.125, 135"),
                ("TSTEP, 13, 400, 0.01", "TSTEP, 13, 300, 0.01"),
                ("+, 0.0, 0.03, 100.0, 0.03, ENDT", "+, 0.0, 0.10, 100.0, 0.10, ENDT"),
                (TRIANGLE, table)))
        assert res.decay < 2.0e-3 and len(res.mode_frequencies_hz) == 16
        ref = _TimeMarch(cc, bulk, aero, res, v=v, g=0.10, alpha=0.05, ts=ts, ys=ys)
        tip = ref.motion(13, 3)
        assert np.abs(res.grid_history(13, 3, derivative=0) - tip).max() \
            < 5.0e-3 * np.abs(tip).max()
        shear, bending = ref.starboard_root()
        for tag, expected in (("ROOTS FZ", shear), ("ROOTS MX", bending)):
            got = res.load_history[:, _channel(res, tag)]
            assert np.abs(got - expected).max() < 5.0e-3 * np.abs(expected).max(), tag
        assert np.abs(shear).max() > 5.0e3                # a real load: 8.1 kN


# ---------------------------------------------------------------------------

class TestRandom:
    @pytest.mark.parametrize("ptype", [1, 2])
    def test_g4_gust_spectrum_integrates_to_the_mean_square(self, ptype):
        """∫₀^∞ S df = WG² for both spectra of TABRNDG (QRG p. 2894, remark 2).

        Dryden's is exact.  Von Kármán's integrates to WG² only for k = Γ(1/3)/(√π·Γ(5/6))
        = 1.33906; the card prints 1.339, so its integral is short by 1 part in 10⁵
        (measured 1.1e-5).
        """
        table = Tabrndg(tid=1, ptype=ptype, l_over_u=2.5, wg=3.0)
        area, _ = quad(lambda f: float(table.psd(np.array([f]))[0]), 0.0, np.inf, limit=400)
        assert area == pytest.approx(9.0, rel=1.0e-6 if ptype == 2 else 5.0e-5)
        if ptype == 1:
            assert math.gamma(1 / 3) / (math.sqrt(math.pi) * math.gamma(5 / 6)) \
                == pytest.approx(1.339, abs=1.0e-4)

    def test_dryden_is_its_textbook_form(self):
        """TYPE 2 with p = ½, k = 1: S = 2σ²τ(1 + 3τ²ω²)/(1 + τ²ω²)²."""
        table = Tabrndg(tid=1, ptype=2, l_over_u=1.7, wg=2.0)
        f = np.array([0.0, 0.1, 1.0])
        a = (1.7 * 2.0 * np.pi * f) ** 2
        assert np.allclose(table.psd(f), 2 * 4.0 * 1.7 * (1 + 3 * a) / (1 + a) ** 2)

    @pytest.mark.parametrize("ptype", [1, 2])
    def test_g4_rms_and_n0_of_a_one_mode_system(self, ptype):
        """G4: Ā and N₀ of |H|²·S for a one-mode H, by the trapezoid on the analysis
        frequencies against adaptive quadrature over the same band.  0.5 %."""
        table = Tabrndg(tid=1, ptype=ptype, l_over_u=0.8, wg=1.0)
        f_n, zeta, f_max = 2.0, 0.05, 20.0

        def h2(f):
            r = f / f_n
            return 1.0 / ((1.0 - r * r) ** 2 + (2.0 * zeta * r) ** 2)

        def s_out(f):
            return h2(f) * float(table.psd(np.array([f]))[0])
        freqs = np.arange(0.0, f_max + 1e-9, 0.01)
        h = np.sqrt(h2(freqs))[:, None].astype(complex)
        _, rms, n0, _ = random_statistics(h, table.psd(freqs), freqs)
        area, _ = quad(s_out, 0.0, f_max, points=[f_n], limit=400)
        moment, _ = quad(lambda f: f * f * s_out(f), 0.0, f_max, points=[f_n], limit=400)
        assert rms[0] == pytest.approx(math.sqrt(area), rel=0.005)
        assert n0[0] == pytest.approx(math.sqrt(moment / area), rel=0.005)

    def test_g8_correlation_coefficient(self):
        """G8: proportional loads have ρ = ±1; loads in quadrature at every frequency
        have ρ = 0; and ρ is symmetric with a unit diagonal."""
        freqs = np.linspace(0.5, 5.0, 46)
        base = 1.0 / (1.0 - (freqs / 2.0) ** 2 + 0.1j * freqs)
        h = np.column_stack([base, 3.0 * base, -2.0 * base, 1j * base])
        _, _, _, rho = random_statistics(h, np.ones(len(freqs)), freqs)
        assert rho[0, 1] == pytest.approx(1.0, abs=1.0e-12)
        assert rho[0, 2] == pytest.approx(-1.0, abs=1.0e-12)
        assert rho[0, 3] == pytest.approx(0.0, abs=1.0e-12)
        assert np.allclose(rho, rho.T) and np.allclose(np.diag(rho), 1.0)

    def test_rms_is_the_trapezoid_of_eq_2_199(self):
        """[MSC-AAUG-2021-3] Eq. 2-199 p. 88 in ω: ū² = (1/4π)Σ(S_{i+1} + S_i)(ω_{i+1} − ω_i)."""
        f = np.array([0.0, 0.5, 1.5, 4.0])
        s = np.array([1.0, 3.0, 2.0, 0.5])
        w = 2.0 * np.pi * f
        expected = math.sqrt(np.sum((s[1:] + s[:-1]) * np.diff(w)) / (4.0 * np.pi))
        assert rms_and_n0(s, f)[0] == pytest.approx(expected, rel=1e-14)

    def test_random_run_on_the_wing(self, tmp_path):
        """A von Kármán gust on the deck: the two wings carry the same RMS, their root
        shears are fully correlated and their rolling moments are opposite."""
        edits = HARMONIC[:-1] + (
            ("GUST, 10, 11, 0.05, -5.0, 100.0", "GUST, 10, 11, 0.01, -5.0, 100.0"),
            ("  FREQUENCY = 12\n", "  FREQUENCY = 12\n  RANDOM = 30\n"),
            ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.0, 0.1, 200\n"
             "RANDPS, 30, 1, 1, 1.0, 0.0, 31\nTABRNDG, 31, 1, 0.762, 1.0"))
        _, _, _, res = _run(tmp_path, edits)
        assert res.kind == "RANDOM"
        fz_s, fz_p = _channel(res, "ROOTS FZ"), _channel(res, "ROOTP FZ")
        mx_s, mx_p = _channel(res, "ROOTS MX"), _channel(res, "ROOTP MX")
        assert res.load_rms[fz_s] == pytest.approx(res.load_rms[fz_p], rel=1e-9)
        assert res.load_rms[fz_s] > 0.0
        assert res.correlation[fz_s, fz_p] == pytest.approx(1.0, abs=1e-9)
        assert res.correlation[mx_s, mx_p] == pytest.approx(-1.0, abs=1e-9)
        assert 0.0 < res.load_n0[mx_s] < 20.0
        # the input RMS is the trapezoid of the spectrum over 0 to 20 Hz: near WG = 1
        assert res.input_rms == pytest.approx(1.0, abs=0.05)


# ---------------------------------------------------------------------------
# The discrete gust on the wing; G5 refusals
# ---------------------------------------------------------------------------

class TestDiscreteGust:
    def test_runs_and_is_symmetric(self, tmp_path):
        _, _, _, res = _run(tmp_path)
        assert res.kind == "TRANSIENT" and res.period == 4.0
        fz_s, fz_p = _channel(res, "ROOTS FZ"), _channel(res, "ROOTP FZ")
        mx_s, mx_p = _channel(res, "ROOTS MX"), _channel(res, "ROOTP MX")
        hist = res.load_history
        assert np.allclose(hist[:, fz_s], hist[:, fz_p], rtol=1e-9, atol=1e-6)
        assert np.allclose(hist[:, mx_s], -hist[:, mx_p], rtol=1e-9, atol=1e-6)
        assert np.abs(hist[0]).max() < 1.0e-12 * np.abs(hist).max()
        assert res.decay < 0.01 and not res.notes

    def test_gust_arrives_after_the_delay(self, tmp_path):
        """X0 is 5 m ahead of the beam and the leading edge 0.61 m ahead of it: at
        100 m/s nothing happens for 0.04 s."""
        _, _, _, res = _run(tmp_path)
        fz = res.load_history[:, _channel(res, "ROOTS FZ")]
        peak = np.abs(fz).max()
        assert np.abs(fz[res.times <= 0.04]).max() < 0.01 * peak
        assert np.abs(fz[res.times <= 0.12]).max() > 0.1 * peak

    def test_peak_is_near_the_quasi_steady_load(self, tmp_path):
        """A sanity bound, not a gate: the peak root shear is within a factor of the
        static load of the peak gust angle (0.025 rad)."""
        _, _, _, res = _run(tmp_path)
        _, _, _, stat = _run(tmp_path, HARMONIC + (
            ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.0, 0.25, 1"),), name="s.bdf")
        static = 0.025 * stat.h_load[0, _channel(stat, "ROOTS FZ")].real
        peak = res.load_history[:, _channel(res, "ROOTS FZ")].max()
        assert 0.6 * static < peak < 1.3 * static

    def test_g5_time_window_longer_than_the_period_is_refused(self, tmp_path):
        """NASTRAN-95's D11-03-2A pattern: DF 0.25 Hz is a 4 s period."""
        with pytest.raises(ValueError, match="repeats every 1/DF = 4"):
            _run(tmp_path, (("TSTEP, 13, 400, 0.01", "TSTEP, 13, 500, 0.01"),))

    def test_g5_gust_not_over_by_the_end_of_the_period_is_refused(self, tmp_path):
        with pytest.raises(ValueError, match="not zero at the end of the period"):
            _run(tmp_path, (("+, 0.0, 0.0, 0.1, 0.5, 0.2, 0.0, 0.3, 0.0, ENDT",
                             "+, 0.0, 0.0, 0.1, 0.5, 5.0, 0.5, 6.0, 0.0, ENDT"),))

    def test_g5_frequencies_that_are_not_harmonics_are_refused(self, tmp_path):
        with pytest.raises(ValueError, match="F1 = 0 or F1 = DF"):
            _run(tmp_path, (("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.1, 0.25, 159"),))

    def test_g5_undecayed_response_warns(self, tmp_path):
        """No damping and a 1 s period: the wing is still ringing when the next gust of
        the train arrives."""
        with pytest.warns(UserWarning, match="has not decayed"):
            _, _, _, res = _run(tmp_path, (
                ("  SDAMPING = 16\n", ""),
                ("PARAM, Q, 6125.0", "PARAM, Q, 61.25"),
                ("AERO, 0, 100.0, 1.83, 1.225, 0, 0", "AERO, 0, 100.0, 1.83, 0.01225, 0, 0"),
                ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 1.0, 1.0, 39"),
                ("TSTEP, 13, 400, 0.01", "TSTEP, 13, 100, 0.01")))
        assert res.decay > 0.01

    def test_f1_zero_is_read_as_the_same_harmonics(self, tmp_path):
        _, _, _, a = _run(tmp_path)
        _, _, _, b = _run(tmp_path, (("FREQ1, 12, 0.25, 0.25, 67",
                                      "FREQ1, 12, 0.0, 0.25, 68"),), name="b.bdf")
        assert np.array_equal(a.frequencies_hz, b.frequencies_hz)
        assert np.allclose(a.load_history, b.load_history)

    def test_gust_reference_downstream_of_the_wing_is_refused(self, tmp_path):
        with pytest.raises(ValueError, match="move X0"):
            _run(tmp_path, (("GUST, 10, 11, 0.05, -5.0, 100.0",
                             "GUST, 10, 11, 0.05, 0.0, 100.0"),))


# ---------------------------------------------------------------------------
# G7: a free aircraft in a long gust
# ---------------------------------------------------------------------------

class TestFreeAircraft:
    #: the two wings joined at the root and free in plunge only; the plunge mode alone
    FREE = (("SPC1, 1, 123456, 1, 101", "SPC1, 1, 12456, 1\nRBE2, 900, 1, 123456, 101\n"
             "CONM2, 950, 1, , 5000.0"),
            ("EIGRL, 1, , , 16", "EIGRL, 1, , , 1"),
            ("  SDAMPING = 16\n", ""),
            ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.125, 0.125, 159"),
            ("TSTEP, 13, 400, 0.01", "TSTEP, 13, 300, 0.01"))

    def test_g7_plunge_acceleration_is_the_quasi_steady_one(self, tmp_path):
        """G7: a rigid aircraft free in plunge (5435 kg on 22.3 m²), gust 50 chords long
        (0.915 s), 2 m/s.

        The quasi-steady form of the same problem, scored outside the solver: the lift is
        q·S·C_Lα·(w_g − ż)/V, so  z̈ = a·(w_g − ż),  a = q·S·C_Lα/(m·V) = 1.12 1/s, with
        C_Lα the steady lift of the lattice.  The gust is long enough that the lag of the
        lift is small.  Gate 5 %; measured 1.0 % on the peak (1.767 against 1.785 m/s²)
        and 3.2 % on the rebound.  The peak is 79 % of the sharp-edged value a·w_g,max:
        the motion of the aircraft matters, and the gate would fail without it.
        """
        t_g, alpha = 0.915, 0.02
        table = _one_minus_cosine(t_g, 1.0)[0]
        _, bulk, aero, res = _run(tmp_path, self.FREE + (
            ("TABLED1, 15\n+, 0.0, 0.0, 0.1, 0.5, 0.2, 0.0, 0.3, 0.0, ENDT", table),
            ("GUST, 10, 11, 0.05, -5.0, 100.0", f"GUST, 10, 11, {alpha}, -5.0, 100.0")))
        assert res.n_rigid == 1 and len(res.mode_frequencies_hz) == 1
        q, v = 6125.0, 100.0
        lift_per_rad = (aero.skj @ pressure_operator(aero, 0.0, 1.83) @ gust_incidence(
            aero, 0.0, np.array([0.0, 0.0, 1.0]), 0.0)).real.reshape(-1, 3)[:, 2].sum()
        grid_index = build_grid_index(bulk)
        m_gg = assemble_global_mass(bulk, None)
        plunge = np.zeros(6 * len(grid_index))
        plunge[2::6] = 1.0
        mass = float(plunge @ (m_gg @ plunge))
        assert mass == pytest.approx(5000.0 + 2 * 217.74, rel=1e-3)
        a = q * lift_per_rad / (mass * v)
        x_wing = float(np.mean([b.colloc[0] for b in aero.boxes]))
        delay = (x_wing + 5.0) / v

        def w_g(t):
            tau = t - delay
            return alpha * v * 0.5 * (1.0 - math.cos(2 * math.pi * tau / t_g)) \
                if 0.0 <= tau <= t_g else 0.0
        sol = solve_ivp(lambda t, y: [a * (w_g(t) - y[0])], (0.0, 3.0), [0.0],
                        t_eval=res.times, rtol=1e-10, atol=1e-12, max_step=0.002)
        accel_qs = a * (np.array([w_g(t) for t in res.times]) - sol.y[0])
        accel = res.grid_history(1, 3, derivative=2)
        assert accel.max() == pytest.approx(accel_qs.max(), rel=0.05)
        assert accel.min() == pytest.approx(accel_qs.min(), rel=0.05)
        assert 0.6 < accel_qs.max() / (a * alpha * v) < 0.85
        assert res.decay < 0.01

    @pytest.mark.parametrize("length_s, lag", [(0.915, 0.028), (1.83, 0.014)])
    def test_g7_free_in_plunge_and_pitch_with_elastic_modes(self, tmp_path, length_s, lag):
        """G7 as the note states it (#148): an aircraft free in plunge and pitch (the
        wings joined at the root, 5000 kg and 8000 kg·m² 0.6 m ahead of the beam, so
        the centre of gravity is ahead of the aerodynamic centre), two rigid-body and
        four elastic modes, in a 1 − cos gust of 50 and of 100 chords.

        The reference is the quasi-steady time integration ``_TimeMarch`` at the same
        V = 100 m/s.  It leaves out the lag of the lift, so the solver's peaks are the
        smaller, by an amount that halves when the gust is twice as long: measured 2.6
        to 2.9 % at 50 chords and 1.1 to 1.4 % at 100, on the accelerations of the root
        and on the root shear and bending of a wing alike.  Gate: the note's 5 %, the
        sign, and the measured deficit within a third."""
        table, ts, ys = _one_minus_cosine(length_s, 1.0)
        cc, bulk, aero, res = _run(tmp_path, (
            ("SPC1, 1, 123456, 1, 101", "SPC1, 1, 1246, 1\nRBE2, 900, 1, 123456, 101\n"
             "CONM2, 950, 1, , 5000.0, -0.6, 0.0, 0.0\n+, 1000.0, , 8000.0, , , 1000.0"),
            ("EIGRL, 1, , , 16", "EIGRL, 1, , , 6"),
            ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.0625, 0.0625, 271"),
            ("TSTEP, 13, 400, 0.01", "TSTEP, 13, 600, 0.01"),
            (TRIANGLE, table),
            ("GUST, 10, 11, 0.05, -5.0, 100.0", "GUST, 10, 11, 0.02, -5.0, 100.0")))
        assert res.n_rigid == 2 and len(res.mode_frequencies_hz) == 6
        assert res.decay < 1.0e-3
        ref = _TimeMarch(cc, bulk, aero, res, v=100.0, g=0.03, alpha=0.02, ts=ts, ys=ys)
        shear, bending = ref.starboard_root()
        pairs = {
            "heave acceleration": (res.grid_history(1, 3, derivative=2),
                                   ref.motion(1, 3, derivative=2)),
            "pitch acceleration": (res.grid_history(1, 5, derivative=2),
                                   ref.motion(1, 5, derivative=2)),
            "root shear": (res.load_history[:, _channel(res, "ROOTS FZ")], shear),
            "root bending": (res.load_history[:, _channel(res, "ROOTS MX")], bending),
        }
        for name, (got, expected) in pairs.items():
            for peak in (np.max, np.min):
                deficit = 1.0 - peak(got) / peak(expected)
                assert 0.0 < deficit < 0.05, (name, deficit)
                assert deficit == pytest.approx(lag, rel=0.33), (name, deficit)

    def test_frequency_zero_is_refused_with_a_free_mode(self, tmp_path):
        with pytest.raises(ValueError, match="rigid-body mode"):
            _run(tmp_path, HARMONIC + self.FREE[:3] + (
                ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.0, 0.25, 4"),))

    def test_wing_loads_return_to_zero(self, tmp_path):
        """After the gust the free aircraft flies on unloaded: the root shear ends at
        zero although the aircraft has moved."""
        table = _one_minus_cosine(0.915, 1.0)[0]
        _, _, _, res = _run(tmp_path, self.FREE[:-1] + (
            ("TSTEP, 13, 400, 0.01", "TSTEP, 13, 800, 0.01"),
            ("TABLED1, 15\n+, 0.0, 0.0, 0.1, 0.5, 0.2, 0.0, 0.3, 0.0, ENDT", table)))
        fz = res.load_history[:, _channel(res, "ROOTS FZ")]
        assert abs(fz[-1]) < 5.0e-3 * np.abs(fz).max()
        assert abs(res.grid_history(1, 3, derivative=0)[-1]) > 0.0


# ---------------------------------------------------------------------------
# Lateral gust: the direction comes from AERO ACSID
# ---------------------------------------------------------------------------

class TestGustDirection:
    LATERAL = (("AERO, 0, 100.0, 1.83, 1.225, 0, 0",
                "AERO, 5, 100.0, 1.83, 1.225, 0, 0\n"
                "CORD2R, 5, 0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0\n+, 2.0, 0.0, 0.0"),)

    def test_lateral_gust_does_not_load_a_flat_wing(self, tmp_path):
        _, _, _, vert = _run(tmp_path)
        _, _, _, lat = _run(tmp_path, self.LATERAL, name="lat.bdf")
        assert np.allclose(lat.gust_direction, [0.0, 1.0, 0.0])
        assert lat.x0_basic == pytest.approx(-4.0)          # origin at x = 1, X0 = −5
        assert np.abs(lat.load_history).max() < 1e-9 * np.abs(vert.load_history).max()

    def test_fin_sees_a_lateral_gust_and_not_a_vertical_one(self):
        """The incidence is the component of the gust direction on the box normal: on a
        fin, n_y for a lateral gust (the trim solution's SIDES normalwash is −n_y,
        ``integration.build_djx``, and the chain's D_jk is −I) and nothing for a vertical
        one.  The phase is that of the control point."""
        from types import SimpleNamespace
        from tests.aero.test_dlm_kernel import _mesh
        boxes = _mesh(["CAERO1,1000,1,0,4,3,,,1", "+,0.,0.,0.,1.,0.5,0.,2.,0.8"])
        aero = SimpleNamespace(boxes=boxes)
        n_y = np.array([b.normal[1] for b in boxes])
        assert np.allclose(np.abs(n_y), 1.0)
        lateral = np.array([0.0, 1.0, 0.0])
        assert np.allclose(gust_incidence(aero, 0.0, lateral, 0.0), n_y)
        x = np.array([b.colloc[0] for b in boxes])
        assert np.allclose(gust_incidence(aero, 0.3, lateral, 0.2),
                           n_y * np.exp(-0.3j * (x - 0.2)))
        assert np.abs(gust_incidence(aero, 0.3, np.array([0.0, 0.0, 1.0]), 0.0)).max() < 1e-12

    #: a fin 3 m aft, clamped at its root, two bays to z = 2, its own panel and monitor
    FIN = (("SPC1, 1, 123456, 1, 101", "SPC1, 1, 123456, 1, 101, 201\n"
            "GRID, 201, , 3.0, 0.0, 0.0\nGRID, 202, , 3.0, 0.0, 1.0\n"
            "GRID, 203, , 3.0, 0.0, 2.0\n"
            "CBAR, 202, 1, 201, 202, 1.0, 0.0, 0.0\nCBAR, 203, 1, 202, 203, 1.0, 0.0, 0.0\n"
            "CONM2, 1202, 202, , 10.0\nCONM2, 1203, 203, , 10.0\n"
            "CAERO1, 4001, 10, 0, 4, 4, 0, 0, 1\n+, 2.6, 0.0, 0.0, 1.0, 2.6, 0.0, 2.0, 1.0\n"
            "CORD2R, 6, 0, 3.0, 0.0, 0.0, 3.0, -1.0, 0.0\n+, 4.0, 0.0, 0.0\n"
            "SET1, 12, 201, 202, 203\n"
            "SPLINE2, 302, 4001, 4001, 4016, 12, 0.0, 1.0, 6\n+, 0.0, 0.0\n"
            "AECOMP, FIN, SET1, 22\nSET1, 22, 202, 203\n"
            "MONPNT1 FINR    fin about its root\n+, 123456, FIN, 0, 3.0, 0.0, 0.0"),)
    #: the gust along +y of the basic system, reference point at x = −5
    SIDE = (("AERO, 0, 100.0, 1.83, 1.225, 0, 0",
             "AERO, 5, {v}, 1.83, 1.225, 0, 0\n"
             "CORD2R, 5, 0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0\n+, 1.0, 0.0, 0.0"),)

    @pytest.mark.parametrize("lateral", [True, False])
    def test_gust_on_a_model_with_a_fin_end_to_end(self, tmp_path, lateral):
        """A SOL 146 run with ``AERO ACSID`` on a model that has a fin (#148): a lateral
        gust loads the fin; a vertical gust loads the wing and, by symmetry, not the fin.

        The loaded surface is scored against the time integration ``_TimeMarch`` at
        V = 10⁶ m/s (steady aerodynamics, as in G3): 0.5 % of the peak.  Under the
        lateral gust the wings are not unloaded: the loaded fin induces an upwash on one
        wing and a downwash on the other, so their loads are equal and opposite, 2 % of
        the fin's, and the reference has them too."""
        v = 1.0e6
        table, ts, ys = _one_minus_cosine(0.4, 0.5)
        frame = ((self.SIDE[0][0], self.SIDE[0][1].format(v=v)),) if lateral else (
            ("AERO, 0, 100.0,", f"AERO, 0, {v},"),)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cc, bulk, aero, res = _run(tmp_path, self.FIN + frame + (
                ("GUST, 10, 11, 0.05, -5.0, 100.0", f"GUST, 10, 11, 0.05, -5.0, {v}"),
                ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.125, 0.125, 135"),
                ("TSTEP, 13, 400, 0.01", "TSTEP, 13, 300, 0.01"),
                ("+, 0.0, 0.03, 100.0, 0.03, ENDT", "+, 0.0, 0.10, 100.0, 0.10, ENDT"),
                (TRIANGLE, table)))
        direction = (0.0, 1.0, 0.0) if lateral else (0.0, 0.0, 1.0)
        assert np.allclose(res.gust_direction, direction)
        ref = _TimeMarch(cc, bulk, aero, res, v=v, g=0.10, alpha=0.05, ts=ts, ys=ys,
                         direction=direction)
        fin = dict(zip(("FINR FY", "FINR MX"), ref.fin_root()))
        wing = dict(zip(("ROOTS FZ", "ROOTS MX"), ref.starboard_root()))
        loaded, quiet = (fin, wing) if lateral else (wing, fin)
        size = max(np.abs(res.load_history[:, _channel(res, tag)]).max() for tag in loaded)
        for tag, expected in loaded.items():
            got = res.load_history[:, _channel(res, tag)]
            assert np.abs(expected).max() > 100.0, tag
            assert np.abs(got - expected).max() < 5.0e-3 * np.abs(expected).max(), tag
        for tag, expected in quiet.items():
            got = res.load_history[:, _channel(res, tag)]
            if not lateral:
                assert np.abs(got).max() < 1e-9 * size, tag
                continue
            port = res.load_history[:, _channel(res, tag.replace("ROOTS", "ROOTP"))]
            mirror = -1.0 if tag.endswith("FZ") else 1.0     # MX of the port wing: −y·Fz
            assert np.abs(got - mirror * port).max() < 1e-9 * size, tag
            assert 0.005 * size < np.abs(got).max() < 0.1 * size, tag
            assert np.abs(got - expected).max() < 5.0e-3 * np.abs(expected).max(), tag

    def test_streamwise_or_skewed_frame_is_refused(self, tmp_path):
        with pytest.raises(ValueError, match="x axis of ACSID 5 is not basic"):
            _run(tmp_path, (("AERO, 0, 100.0, 1.83, 1.225, 0, 0",
                             "AERO, 5, 100.0, 1.83, 1.225, 0, 0\n"
                             "CORD2R, 5, 0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0\n+, 0.0, 0.0, 1.0"),))


# ---------------------------------------------------------------------------
# V31: the turbulence deck; the command line; faults found before the run
# ---------------------------------------------------------------------------

V31 = DECK.with_name("v31_goland_turbulence.bdf")


@pytest.fixture(scope="module")
def v31():
    cc, bulk = parse_bdf(str(V31))
    aero = build_aero_model(bulk, grid_index=build_grid_index(bulk), mach=0.0)
    return run_sol146(bulk, cc.subcases[0], aero)


class TestTurbulenceDeck:
    def test_input_rms_is_the_gust_rms_less_the_tail(self, v31):
        """TABRNDG WG = 1.  The trapezoid from 0 to 17 Hz in steps of 0.02 Hz holds
        98.9 % of it: the knee at 1/(2π·1.339·7.62 s) = 0.016 Hz is below the first
        step, which costs 0.7 %, and the tail above 17 Hz 0.4 % (measured on the
        formula of QRG p. 2894 with steps of 0.005 Hz; no solver in it)."""
        assert v31.kind == "RANDOM" and v31.frequencies_hz[0] == 0.0
        assert v31.input_rms == pytest.approx(0.9889, abs=5e-4)

    @pytest.mark.parametrize("tag", ["ROOTS FZ", "ROOTS MX"])
    def test_rms_load_is_near_the_static_load_of_the_rms_gust(self, v31, tag):
        """Prediction: the gust power lies far below the first mode (3.06 Hz) and below
        k = 0.01, so shear and bending follow the gust quasi-statically:
        RMS ≈ |H(0)|·σ_gust, with H(0) the static load of G2.  The lattice's unsteady lag
        lowers it and the modes' dynamic magnification raises it, both by under 2 %
        (measured ratios with 16 modes: FZ 0.997, MX 1.004; under 4 % of either mean
        square lies above 2 Hz)."""
        i = _channel(v31, tag)
        static = abs(v31.h_load[0, i] * v31.input_spectrum[0]) * v31.input_rms
        assert v31.load_rms[i] == pytest.approx(static, rel=0.02)
        assert 0.0 < v31.load_n0[i] < 3.06

    def test_torsion_carries_resonant_power(self, v31):
        """A bound, not a gate: the root torque is not quasi-static.  The torsion pair
        at 14.1 Hz responds, so its RMS is above the static value (measured 1.070, with
        16 % of the mean square above 2 Hz) and its N₀ lies between the bending and the
        torsion frequencies (measured 4.46 Hz)."""
        i = _channel(v31, "ROOTS MY")
        static = abs(v31.h_load[0, i] * v31.input_spectrum[0]) * v31.input_rms
        assert 1.0 < v31.load_rms[i] / static < 1.15
        assert 3.06 < v31.load_n0[i] < 14.12

    def test_wings_are_images(self, v31):
        fz_s, fz_p = _channel(v31, "ROOTS FZ"), _channel(v31, "ROOTP FZ")
        mx_s, mx_p = _channel(v31, "ROOTS MX"), _channel(v31, "ROOTP MX")
        assert v31.load_rms[fz_s] == pytest.approx(v31.load_rms[fz_p], rel=1e-9)
        assert v31.correlation[fz_s, fz_p] == pytest.approx(1.0, abs=1e-9)
        assert v31.correlation[mx_s, mx_p] == pytest.approx(-1.0, abs=1e-9)
        rho = v31.correlation[fz_s, _channel(v31, "ROOTS MY")]
        assert 0.9 < rho < 1.0            # shear and torsion: nearly, not fully, in phase


class TestCommandLine:
    def _main(self, tmp_path, monkeypatch, text, name="deck.bdf"):
        import sys
        import sbeam.main as cli
        deck = tmp_path / name
        deck.write_text(text)
        monkeypatch.setattr(sys, "argv", ["sbeam", str(deck)])
        cli.main()
        return deck.with_suffix(".f06").read_text()

    def test_discrete_gust_report(self, tmp_path, monkeypatch):
        f06 = self._main(tmp_path, monkeypatch, DECK.read_text())
        for text in ("SOL 146 DYNAMIC AEROELASTIC RESPONSE",
                     "DISCRETE GUST BY THE FOURIER METHOD",
                     "FOURIER SERIES: PERIOD 1/DF = 4",
                     "NO INTERPOLATION IN k",
                     "L O A D   E N V E L O P E",
                     "MONITOR ROOTS", "T I M E   H I S T O R Y", "END OF JOB"):
            assert text in f06, text
        # the envelope row of the starboard root shear is the peak of its history
        _, _, _, res = _run(tmp_path, name="again.bdf")
        peak = res.load_history[:, _channel(res, "ROOTS FZ")].max()
        row = next(ln for ln in f06.splitlines() if "ROOTS" in ln and " FZ " in ln)
        assert float(row.split()[3][:12]) == pytest.approx(peak, rel=1e-6)

    def test_frequency_response_report(self, tmp_path, monkeypatch):
        text = DECK.read_text()
        for old, new in HARMONIC + (("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.0, 1.0, 4"),):
            assert text.count(old) == 1, old
            text = text.replace(old, new)
        f06 = self._main(tmp_path, monkeypatch, text)
        assert "HARMONIC GUST: FREQUENCY RESPONSE" in f06
        assert "T I M E   H I S T O R Y" not in f06 and "R A N D O M" not in f06

    def test_faults_are_listed_before_anything_is_solved(self, tmp_path, monkeypatch):
        """Three faults in one deck: no TSTEP, a GUST speed that is not AERO's, and a
        missing PARAM,Q.  All are named and no f06 is written (#124's rule)."""
        import sys
        import sbeam.main as cli
        text = DECK.read_text()
        for old, new in (("  TSTEP = 13\n", ""), ("TSTEP, 13, 400, 0.01\n", ""),
                         ("GUST, 10, 11, 0.05, -5.0, 100.0", "GUST, 10, 11, 0.05, -5.0, 90.0"),
                         ("PARAM, Q, 6125.0\n", "")):
            assert text.count(old) == 1, old
            text = text.replace(old, new)
        deck = tmp_path / "deck.bdf"
        deck.write_text(text)
        monkeypatch.setattr(sys, "argv", ["sbeam", str(deck)])
        with pytest.raises(SystemExit) as stop:
            cli.main()
        message = str(stop.value.code)
        assert "a TLOAD1 gust needs TSTEP" in message
        assert "V = 90 is not AERO VELOCITY = 100" in message
        assert "SOL 146 needs PARAM,Q" in message
        assert not deck.with_suffix(".f06").exists()


class TestSubcaseFaults:
    """``subcase_faults``: one edit of the V30 deck each (SB-1: nothing selected is
    dropped, nothing needed is guessed)."""

    @pytest.mark.parametrize("edits, message", [
        ((("  GUST = 10\n", ""),), "no GUST selected"),
        ((("  METHOD = 1\n", ""),), "no METHOD selected"),
        ((("  DLOAD = 11\n", "  DLOAD = 99\n"),), "DLOAD = 99 names no TLOAD1 or RLOAD1"),
        ((("  FREQUENCY = 12\n", "  FREQUENCY = 99\n"),), "FREQUENCY = 99 names no FREQ1"),
        ((("  SDAMPING = 16\n", "  SDAMPING = 99\n"),), "SDAMPING = 99 names no TABDMP1"),
        ((("  TSTEP = 13\n", "  TSTEP = 99\n"),), "TSTEP = 99 names no TSTEP card"),
        ((("  GUST = 10\n", "  GUST = 10\n  RANDOM = 30\n"),), "needs an RLOAD1 gust"),
        ((("  GUST = 10\n", "  GUST = 10\n  LOAD = 3\n"),), "LOAD = 3 is not acted on"),
        ((("GUST, 10, 11, 0.05", "GUST, 10, 12, 0.05"),), "names dynamic load 12 but DLOAD = 11"),
        ((("TLOAD1, 11, 14, , , 15", "TLOAD1, 11, 99, , , 15"),), "EXCITEID = 99 names no DAREA"),
        ((("TLOAD1, 11, 14, , , 15", "TLOAD1, 11, 14, , , 98"),), "table 98 is not a TABLED1"),
        ((("PARAM, MACH, 0.0\n", ""),), "SOL 146 needs PARAM,MACH"),
        ((("AERO, 0, 100.0, 1.83", "AERO, 0, , 1.83"),), "VELOCITY is blank"),
    ])
    def test_fault(self, tmp_path, edits, message):
        from sbeam.solver.precheck import check_case_control
        text = DECK.read_text()
        for old, new in edits:
            assert text.count(old) == 1, old
            text = text.replace(old, new)
        path = tmp_path / "f.bdf"
        path.write_text(text)
        cc, bulk = parse_bdf(str(path))
        errors, _ = check_case_control(cc, bulk)
        assert any(message in e for e in errors), errors

    def test_a_deck_with_no_monitor_has_nothing_to_print(self, tmp_path):
        from sbeam.solver.precheck import check_case_control
        lines = DECK.read_text().splitlines()
        first = next(i for i, ln in enumerate(lines) if ln.startswith("AECOMP, STBD"))
        last = max(i for i, ln in enumerate(lines) if ln.startswith("MONPNT1")) + 1
        path = tmp_path / "f.bdf"
        path.write_text("\n".join(lines[:first] + lines[last + 1:]) + "\n")
        cc, bulk = parse_bdf(str(path))
        assert not (bulk.monpnt1s or bulk.monpnt3s or bulk.monsects)
        errors, _ = check_case_control(cc, bulk)
        assert any("nothing would be printed" in e for e in errors)


# ---------------------------------------------------------------------------
# Guards from the independent review of #16
# ---------------------------------------------------------------------------

#: a monitor over every grid, the constrained ones included: all forces and the
#: reactions together, which is zero
ALL = (("MAT1, 1,", "AECOMP, ALL, SET1, 22\n"
        "SET1, 22, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13\n"
        "+, 101, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111, 112, 113\n"
        "MONPNT1 ALL     every grid\n+, 123456, ALL, 0, 0.0, 0.0, 0.0\nMAT1, 1,"),)


class TestReactionsBalance:
    """The forces and the support reactions close whatever the number of modes kept
    (``reaction_operator``).  With the reaction taken as K·Φ·u_h the same monitor read
    2.95e5 per radian with 8 modes, on a total lift of 6.8e5 (review of #16)."""

    @pytest.mark.parametrize("nd", [8, 16])
    def test_clamped_wing(self, tmp_path, nd):
        edits = HARMONIC + ALL + (
            ("EIGRL, 1, , , 16", f"EIGRL, 1, , , {nd}"),
            ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.0, 3.0, 3"))
        _, _, _, res = _run(tmp_path, edits)
        scale = np.abs(res.h_load[:, _channel(res, "ROOTS FZ")]).max()
        arm = 6.1                                           # semi-span, for the moments
        for comp in ("FX", "FY", "FZ"):
            assert np.abs(res.h_load[:, _channel(res, f"ALL {comp}")]).max() < 1e-8 * scale
        for comp in ("MX", "MY", "MZ"):
            assert np.abs(res.h_load[:, _channel(res, f"ALL {comp}")]).max() \
                < 1e-8 * scale * arm

    def test_aircraft_free_in_plunge(self, tmp_path):
        """K_ff is singular here: the solve is deflated by the geometric plunge mode."""
        edits = HARMONIC + ALL + TestFreeAircraft.FREE[:1] + (
            ("  SDAMPING = 16\n", ""),
            ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.5, 2.5, 2"))
        _, _, _, res = _run(tmp_path, edits)
        assert res.n_rigid == 1
        scale = np.abs(res.h_load[:, _channel(res, "ROOTS FZ")]).max()
        for comp, arm in (("FZ", 1.0), ("MX", 6.1), ("MY", 6.1)):
            assert np.abs(res.h_load[:, _channel(res, f"ALL {comp}")]).max() \
                < 1e-7 * scale * arm

    def test_a_missing_rigid_body_mode_is_refused(self, tmp_path):
        """Free in plunge and pitch, one mode kept: the forces are not in balance over
        the mode left out, so the reaction of a monitor on the root cannot be found."""
        edits = HARMONIC + ALL + (
            ("SPC1, 1, 123456, 1, 101", "SPC1, 1, 1246, 1\nRBE2, 900, 1, 123456, 101\n"
             "CONM2, 950, 1, , 5000.0, , , , , +C\n+C, 100.0, , 100.0, , , 100.0"),
            ("EIGRL, 1, , , 16", "EIGRL, 1, , , 1"),
            ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.5, 0.5, 1"))
        with pytest.raises(ValueError, match="2 rigid-body mode.* kept hold 1"):
            _run(tmp_path, edits)


class TestRigidModeDetection:
    def test_a_slow_elastic_mode_is_not_rigid(self, tmp_path):
        """Tip masses of 200 t put the first mode at 0.064 Hz while the 156th is at
        15 kHz.  A test on frequency ratios called six such modes rigid and zeroed
        their stiffness (review of #16); the test on shape does not."""
        edits = HARMONIC + (
            ("EIGRL, 1, , , 16", "EIGRL, 1, , , 156\nCONM2, 951, 13, , 2.0+5\n"
             "CONM2, 952, 113, , 2.0+5"),
            ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.0, 0.01, 1"))
        _, _, _, res = _run(tmp_path, edits)
        assert res.n_rigid == 0
        assert res.mode_frequencies_hz[0] == pytest.approx(0.064, abs=0.005)
        # and the response at 0.01 Hz is the static one, not that of a free mass
        tip = np.abs(res.grid_transfer(13, 3))
        assert tip[1] == pytest.approx(tip[0], rel=0.05)

    def test_free_modes_are_found_from_their_shape(self, tmp_path):
        edits = TestFreeAircraft.FREE[:1] + (("EIGRL, 1, , , 16", "EIGRL, 1, , , 4"),)
        text = DECK.read_text()
        for old, new in edits:
            assert text.count(old) == 1, old
            text = text.replace(old, new)
        path = tmp_path / "free.bdf"
        path.write_text(text)
        cc, bulk = parse_bdf(str(path))
        grid_index = build_grid_index(bulk)
        from sbeam.solver.sol103 import run_sol103
        from sbeam.solver.sol146 import rigid_modes
        modes = run_sol103(bulk, cc.subcases[0])
        assert list(rigid_modes(bulk, grid_index, np.asarray(modes.mode_shapes))) \
            == [True, False, False, False]


class TestReviewMessages:
    def test_suport_is_refused(self, tmp_path):
        from sbeam.solver.precheck import check_case_control
        path = tmp_path / "s.bdf"
        path.write_text(DECK.read_text().replace("MAT1, 1,", "SUPORT, 5, 3\nMAT1, 1,", 1))
        cc, bulk = parse_bdf(str(path))
        errors, _ = check_case_control(cc, bulk)
        assert any("SUPORT is not acted on in SOL 146" in e for e in errors)

    def test_randps_for_a_subcase_that_is_not_in_the_deck_is_refused(self, tmp_path):
        from sbeam.solver.precheck import check_case_control
        text = V31.read_text().replace(
            "RANDPS, 30, 1, 1, 1.0, 0.0, 31", "RANDPS, 30, 1, 1, 1.0, 0.0, 31\n"
            "RANDPS, 30, 7, 7, 1.0, 0.0, 31", 1)
        path = tmp_path / "r.bdf"
        path.write_text(text)
        cc, bulk = parse_bdf(str(path))
        errors, _ = check_case_control(cc, bulk)
        assert any("J = K = 7 is not a subcase of the deck" in e for e in errors)

    def test_output_requests_are_reported_as_not_acted_on(self, tmp_path):
        with pytest.warns(UserWarning, match="DISPLACEMENT, STRESS requested; SOL 146"):
            _run(tmp_path, (("  TSTEP = 13\n",
                             "  TSTEP = 13\n  DISPLACEMENT = ALL\n  STRESS = ALL\n"),))

    def test_reduced_frequency_above_the_lattice_limit_warns(self, tmp_path):
        """Four boxes on the chord: k should stay below REFC/(4Δx) = 1
        ([MSC-QRG-2024-1] p. 2257, MKAERO1 remark 5).  The deck stops at 17 Hz,
        k = 0.98, and is quiet; to 40 Hz it is at k = 2.3."""
        with pytest.warns(UserWarning, match=r"FREQ1 12: the largest reduced frequency "
                                             r"2\.29\d+ is above REFC/\(4·Δx\) = 1"):
            _run(tmp_path, (("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.25, 0.25, 159"),))
        import warnings as _w
        with _w.catch_warnings():
            _w.simplefilter("error")
            _, _, _, res = _run(tmp_path, name="quiet.bdf")
        assert res.reduced_frequencies[-1] < 1.0

    def test_a_frequency_list_that_stops_inside_the_gust_warns(self, tmp_path):
        """To 5 Hz the 0.2 s triangle still has 45 % of its largest harmonic at the top
        of the list, and the peak shear is 6 % low (review of #16)."""
        with pytest.warns(UserWarning, match="stops inside the gust's content"):
            _, _, _, res = _run(tmp_path, (("FREQ1, 12, 0.25, 0.25, 67",
                                            "FREQ1, 12, 0.25, 0.25, 19"),))
        assert res.spectrum_tail > 0.1
        _, _, _, full = _run(tmp_path, name="full.bdf")
        assert full.spectrum_tail < 0.05          # measured 0.039 at 17 Hz

    def test_a_gust_table_of_zeros_is_named(self, tmp_path):
        with pytest.raises(ValueError, match="TABLED1 15: every value is zero"):
            _run(tmp_path, (("+, 0.0, 0.0, 0.1, 0.5, 0.2, 0.0, 0.3, 0.0, ENDT",
                             "+, 0.0, 0.0, 0.1, 0.0, 0.2, 0.0, 0.3, 0.0, ENDT"),))

    def test_n0_integrates_a_straight_spectrum_exactly(self):
        """[MSC-AAUG-2021-3] Eq. 2-201 to 2-203 p. 88: the second moment is exact for a
        spectrum linear between two frequencies, however far apart.  S = 1 from 1 to
        4 Hz: N₀² = (1 + 4 + 16)/3; S rising from 0 to 1: ∫f²S/∫S by hand = 12.9."""
        f = np.array([1.0, 4.0])
        assert rms_and_n0(np.array([1.0, 1.0]), f)[1] == pytest.approx(math.sqrt(7.0))
        # S = (f − 1)/3: ∫S = 1.5; ∫f²S = [f⁴/4 − f³/3]/3 from 1 to 4 = 14.25
        assert rms_and_n0(np.array([0.0, 1.0]), f)[1] == pytest.approx(math.sqrt(14.25 / 1.5))

    def test_a_lateral_gust_on_a_fin_is_the_sideslip_column(self):
        """G2 for the lateral direction, on a model that has a fin: at zero frequency
        the gust force is the SIDES column of the trim solution, sign included, and it
        is not zero (the V30 wing is flat, where both are)."""
        from tests.samples import sample_path
        _, bulk = parse_bdf(str(sample_path("val_lateral_aileron_rudder.bdf")))
        aero = build_aero_model(bulk, grid_index=build_grid_index(bulk), mach=0.0)
        chain = aero.require_g_load().T @ aero.skj
        d_jx = build_djx(aero.boxes, ["SIDES"], bulk, id_to_k=aero.require_box_id_to_k())
        steady = (chain @ aero.ajj_inv_corr @ d_jx)[:, 0]
        gust = chain @ pressure_operator(aero, 0.0, 1.0) @ gust_incidence(
            aero, 0.0, np.array([0.0, 1.0, 0.0]), 0.0)
        assert np.abs(steady).max() > 1.0
        assert np.abs(gust.real - steady).max() < 1.0e-12 * np.abs(steady).max()


class TestInputsTheReviewDidNotVerify:
    """#148 item 7."""

    def test_monsect_over_an_aelist_component(self, tmp_path):
        """A section cut over a component of aerodynamic boxes carries the aerodynamic
        force alone: at each station, the sum over the starboard boxes outboard of it.
        Scored against the box forces of ``_TimeMarch`` at V = 10⁶ m/s (as G3): 0.5 %
        of the peak.  It is not the cut over the grids, which has the inertia too."""
        v = 1.0e6
        table, ts, ys = _one_minus_cosine(0.4, 0.5)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cc, bulk, aero, res = _run(tmp_path, (
                ("AERO, 0, 100.0,", f"AERO, 0, {v},"),
                ("GUST, 10, 11, 0.05, -5.0, 100.0", f"GUST, 10, 11, 0.05, -5.0, {v}"),
                ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.125, 0.125, 135"),
                ("TSTEP, 13, 400, 0.01", "TSTEP, 13, 300, 0.01"),
                ("+, 0.0, 0.03, 100.0, 0.03, ENDT", "+, 0.0, 0.10, 100.0, 0.10, ENDT"),
                (TRIANGLE, table),
                ("MAT1, 1,", "AELIST, 40, 2001, THRU, 2048\nAECOMP, SBOX, AELIST, 40\n"
                             "MONSECT, AIRS, , SBOX, 0, 2\n+, 0.0, 3.0\n"
                             "MONSECT, ALLS, , STBD, 0, 2\n+, 0.0, 3.0\nMAT1, 1,")))
        ref = _TimeMarch(cc, bulk, aero, res, v=v, g=0.10, alpha=0.05, ts=ts, ys=ys)
        tags = [c.tag for c in res.channels]
        for station in (0.0, 3.0):
            expected = ref.box[:, (ref.box_y > station) & (ref.box_y < 6.2), 2].sum(axis=1)
            got = res.load_history[:, tags.index(f"AIRS @ {station:g} Vz")]
            assert np.abs(expected).max() > 1.0e3
            assert np.abs(got - expected).max() < 5.0e-3 * np.abs(expected).max(), station
            grids = res.load_history[:, tags.index(f"ALLS @ {station:g} Vz")]
            assert np.abs(grids - got).max() > 0.02 * np.abs(got).max()

    def test_a_tabled1_under_rload1_scales_each_frequency(self, tmp_path):
        """``RLOAD1`` TC and TD name ``TABLED1`` tables of frequency: the gust angle at
        each frequency is WG·(C(f) + i·D(f)), the tables read linearly between their
        points and extrapolated from the end segment; the report prints the response
        with that scale."""
        _, _, _, unit = _run(tmp_path, HARMONIC)
        _, _, _, shaped = _run(tmp_path, HARMONIC[1:] + (
            ("TLOAD1, 11, 14, , , 15", "RLOAD1, 11, 14, , , 15, 17\n"
             "TABLED1, 15\n+, 0.0, 1.0, 10.0, 3.0, ENDT\n"
             "TABLED1, 17\n+, 0.0, 0.5, 4.0, 0.5, 8.0, -0.5, ENDT"),), name="shaped.bdf")
        f = np.asarray(unit.frequencies_hz)
        c = 1.0 + 0.2 * f                                    # beyond 10 Hz: extrapolated
        d = np.where(f <= 4.0, 0.5, 0.5 - 0.25 * (f - 4.0))
        assert f.max() > 10.0
        assert np.allclose(unit.input_spectrum, 1.0)         # WG = 1, C = 1, D = 0
        assert np.allclose(shaped.input_spectrum, c + 1j * d, rtol=1e-12)
        assert np.array_equal(shaped.h_load, unit.h_load)    # per unit gust angle

    @pytest.mark.parametrize("field, card", [("XAXIS", "TABLED1, 15, LOG"),
                                             ("YAXIS", "TABLED1, 15, , LOG")])
    def test_a_log_axis_of_tabled1_is_refused(self, tmp_path, field, card):
        """MSC's ``TABLED1`` has LINEAR and LOG axes; sbeam reads LINEAR only and
        refuses LOG by name, under ``RLOAD1`` as under ``TLOAD1``."""
        with pytest.raises(ValueError, match=f"TABLED1 15.*{field}"):
            _run(tmp_path, HARMONIC[1:] + (
                ("TLOAD1, 11, 14, , , 15", "RLOAD1, 11, 14, , , 15\n"
                 f"{card}\n+, 0.0, 1.0, 10.0, 3.0, ENDT"),))
