"""Rational-function fit and state space (#147): the gates of
``docs/25_notes/rfa_state_space.md`` §6.

The reference for every response gate is outside ``solver/rfa.py``: the frequency-domain
SOL 146 (``solver/sol146.py``, exact doublet-lattice Q at every frequency), a p-k
iteration written here on the exact Q, Flaps' printed flutter speed, and Theodorsen's
function in closed form.
"""
import math
import warnings
from pathlib import Path

import numpy as np
import pytest
from scipy.signal import StateSpace as SciStateSpace
from scipy.signal import lsim
from scipy.special import hankel2

from sbeam.aero.aero_model import build_aero_model
from sbeam.aero.unsteady import build_qgg_unsteady, gust_incidence, pressure_operator
from sbeam.assembly.load_vector import build_grid_index
from sbeam.model.aero import Mkaero1, Rfafit
from sbeam.parser.bdf_reader import parse_bdf
from sbeam.results.results import RfaFit, RfaTerm
from sbeam.solver.gaf import build_gaf_set
from sbeam.solver.rfa import (
    build_rfa_set, default_roots, evaluate, fit_roger, low_frequency_slope,
    state_space,
)
from sbeam.solver.sol103 import run_sol103
from sbeam.solver.sol144_util import AeroCache
from sbeam.solver.sol146 import fourier_coefficients, fourier_series, run_sol146

ROOT = Path(__file__).parents[2]
SAMPLE = ROOT / "sample" / "goland_wing" / "goland_wing_rfa.bdf"
V30 = ROOT / "tests" / "integration" / "bdf" / "v30_goland_gust.bdf"
KS = [0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.65, 0.8, 1.0]
RHO = 1.225


def _quiet(fn, *args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return fn(*args, **kwargs)


# ---------------------------------------------------------------------------
# The fit itself
# ---------------------------------------------------------------------------

class TestFitRoger:
    def test_default_roots_are_zaeros(self):
        """[ZAERO-TM-9-2] Eq. 8.6 p. 8-3: 1.7·k_max·(i/(N+1))²."""
        assert default_roots(4, 1.0) == pytest.approx([0.068, 0.272, 0.612, 1.088])
        assert default_roots(1, 2.0) == pytest.approx([0.85])

    def test_a_function_of_the_form_is_recovered(self):
        """A Q that is exactly of Roger's form comes back to round-off."""
        roots = [0.1, 0.5]
        truth = RfaTerm(a0=np.array([[1.0, -2.0]]), a1=np.array([[0.3, 0.7]]),
                        a2=np.array([[-0.05, 0.02]]),
                        e=np.array([[[0.4, -0.1]], [[-0.2, 0.6]]]), fit_error=0.0)
        ks = [0.0, 0.05, 0.1, 0.3, 0.6, 1.0]
        got = fit_roger(ks, evaluate(truth, ks, roots), roots)
        for name in ("a0", "a1", "a2", "e"):
            assert getattr(got, name) == pytest.approx(getattr(truth, name), abs=1e-10)
        assert got.fit_error < 1e-12
        slope = low_frequency_slope(truth, roots)
        k1 = 1e-6
        assert evaluate(truth, [k1], roots)[0].imag / k1 == pytest.approx(slope, rel=1e-6)

    def test_a0_is_q_at_zero_exactly(self):
        q = np.array([[2.0 + 0j], [1.9 - 0.1j], [1.7 - 0.2j], [1.5 - 0.2j]])
        got = fit_roger([0.0, 0.1, 0.3, 0.6], q, [0.2])
        assert got.a0[0] == 2.0

    def test_the_slope_constraint_is_met(self):
        """[ZAERO-TM-9-2] Eq. 8.14 p. 8-6, at the k it is imposed."""
        rng = np.random.default_rng(3)
        ks = [0.0, 0.05, 0.1, 0.3, 0.6, 1.0]
        q = rng.normal(size=(6, 2, 3)) + 1j * rng.normal(size=(6, 2, 3))
        q[0] = q[0].real
        roots = [0.1, 0.4, 0.9]
        target = rng.normal(size=(2, 3))
        got = fit_roger(ks, q, roots, slope=(0.01, target))
        beta = np.array(roots)
        lhs = got.a1 + np.tensordot(beta / (0.01 ** 2 + beta ** 2), got.e, axes=(0, 0))
        assert lhs == pytest.approx(target, abs=1e-10)

    def test_gust_form_has_no_second_derivative(self):
        """A_hg2 = 0 ([ZAERO-TM-9-2] p. 10-5)."""
        q = np.array([[1.0 + 0j], [0.9 - 0.2j], [0.7 - 0.3j], [0.5 - 0.3j]])
        got = fit_roger([0.0, 0.1, 0.3, 0.6], q, [0.2, 0.5], with_a2=False)
        assert got.a2[0] == 0.0

    @pytest.mark.parametrize("roots", [[50.0, 100.0, 200.0, 400.0], [1e-9, 1e-8, 1e-7]])
    def test_roots_far_outside_the_table_are_refused(self, roots):
        """Such lag terms are one another's copies on the table (and of the A1 or A0
        column): the least squares answers with lag matrices of 1e10 times Q and an
        unstable state matrix.  ZAERO's own roots are at 1.4e2 (4) to 8e6 (12)."""
        rng = np.random.default_rng(5)
        q = rng.normal(size=(12, 2)) + 1j * rng.normal(size=(12, 2))
        q[0] = q[0].real
        with pytest.raises(ValueError, match="cannot be told apart on reduced frequencies "
                                             "0.02 to 1 .condition number"):
            fit_roger(KS, q, roots)
        for n_lag in (4, 12):
            fit_roger(KS, q, default_roots(n_lag, 1.0))

    def test_the_worst_element_is_named(self):
        q = np.zeros((4, 2, 2), dtype=complex)
        q[1:, 1, 0] = [1.0 - 0.3j, 0.2 + 0.9j, -0.7 + 0.1j]
        term = fit_roger([0.0, 0.1, 0.3, 0.6], q, [0.2])
        assert term.worst_element == (2, 1) and term.fit_error > 0.0

    @pytest.mark.parametrize("ks, q, roots, kwargs, text", [
        ([0.1, 0.2], np.ones((2, 1), complex), [0.2], {}, "must start with 0"),
        ([0.0, 0.2, 0.2], np.ones((3, 1), complex), [0.2], {}, "repeated"),
        ([0.0, 0.2], np.ones((3, 1), complex), [0.2], {}, "2 reduced frequencies for q"),
        ([0.0, 0.2, 0.4], np.ones((3, 1), complex), [0.0], {}, "must be > 0"),
        ([0.0, 0.2, 0.4], np.ones((3, 1), complex), [0.2, 0.2], {}, "are equal"),
        ([0.0, 0.2, 0.4], np.full((3, 1), 1j), [0.2], {}, "Q\\(0\\) must be real"),
        ([0.0, 0.2], np.ones((2, 1), complex), [0.2, 0.3], {},
         "1 reduced frequencies give 2 equations for 4 unknowns"),
        ([0.0, 0.2, 0.4], np.ones((3, 1), complex), [0.2],
         {"slope": (0.0, np.zeros(1))}, "slope's reduced frequency"),
    ])
    def test_bad_input_is_named(self, ks, q, roots, kwargs, text):
        with pytest.raises(ValueError, match=text):
            fit_roger(ks, q, roots, **kwargs)


def _theodorsen(k):
    """C(k) = H1/(H1 + i·H0), Hankel functions of the second kind ([NACA-R-496]
    Eq. (32), as in ``tests/aero/test_dlm_kernel.py``); C(0) = 1."""
    k = np.asarray(k, dtype=float)
    out = np.ones(k.shape, dtype=complex)
    pos = k > 0.0
    h1, h0 = hankel2(1, k[pos]), hankel2(0, k[pos])
    out[pos] = h1 / (h1 + 1j * h0)
    return out


class TestTheodorsen:
    """G3 (R3): the fit of a function that is not analytic at k = 0."""
    KT = np.array([0, .001, .01, .05, .1, .2, .3, .5, .75, 1.0, 1.5, 2.0])
    DENSE = np.logspace(-4, math.log10(2.0), 400)

    @pytest.mark.parametrize("n_lag, bound, measured", [(4, 0.05, 0.044), (6, 0.025, 0.020)])
    def test_g3_error_with_zaeros_roots(self, n_lag, bound, measured):
        roots = default_roots(n_lag, 2.0)
        term = fit_roger(self.KT, _theodorsen(self.KT)[:, None], roots, with_a2=False)
        err = np.abs(evaluate(term, self.DENSE, roots)[:, 0] - _theodorsen(self.DENSE))
        assert term.a0[0] == 1.0
        assert err.max() < bound
        assert err.max() == pytest.approx(measured, abs=0.002)

    def test_the_slope_constraint_is_wrong_for_two_dimensional_data(self):
        """Im C/k is unbounded at k → 0 (−7.0 at 0.001, −1.7 at 0.1): forcing the fit's
        finite slope onto it raises the largest error ninefold.  The doublet lattice on
        a finite wing has a finite slope (``TestGoland.test_the_slope_is_finite``)."""
        kt = self.KT
        c = _theodorsen(kt)
        assert c[1].imag / kt[1] == pytest.approx(-7.0, abs=0.01)
        assert _theodorsen([0.1])[0].imag / 0.1 == pytest.approx(-1.72, abs=0.01)
        roots = default_roots(4, 2.0)
        free = fit_roger(kt, c[:, None], roots, with_a2=False)
        forced = fit_roger(kt, c[:, None], roots, with_a2=False,
                           slope=(kt[1], np.array([c[1].imag / kt[1]])))

        def worst(term):
            return np.abs(evaluate(term, self.DENSE, roots)[:, 0]
                          - _theodorsen(self.DENSE)).max()
        assert worst(forced) > 5.0 * worst(free)


# ---------------------------------------------------------------------------
# The Goland wing: the sample deck
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def goland():
    cc, bulk = _quiet(parse_bdf, SAMPLE)
    gi = build_grid_index(bulk)
    sc = cc.subcases[0]
    modes = _quiet(run_sol103, bulk, sc)
    cache = AeroCache(bulk, gi)
    phi = np.asarray(modes.mode_shapes)
    rfa = _quiet(build_rfa_set, bulk, gi, sc, phi, cache)
    gaf = _quiet(build_gaf_set, bulk, gi, phi, cache)
    return bulk, gi, modes, cache, rfa, gaf


class TestGoland:
    def test_g1_a0_is_the_exported_steady_block(self, goland):
        """A0 is the k = 0 block of QHHL at each Mach, not a fitted number."""
        _bulk, _gi, _modes, _cache, rfa, gaf = goland
        for fit in rfa.fits:
            block = next(b for b in gaf.blocks if b.mach == fit.mach and b.k == 0.0)
            scale = np.abs(block.q_hh).max()
            assert np.abs(fit.hh.a0 - block.q_hh.real).max() < 1e-12 * scale

    def test_the_table_is_the_exported_one(self, goland):
        """The fit is made on the Q_hh that QHHL holds: the largest distance of the fit
        from the exported blocks is the fit error it reports."""
        _bulk, _gi, _modes, _cache, rfa, gaf = goland
        for fit in rfa.fits:
            blocks = [b for b in gaf.blocks if b.mach == fit.mach]
            assert [b.k for b in blocks] == fit.ks == KS
            q = np.array([b.q_hh for b in blocks])
            err = np.abs(evaluate(fit.hh, fit.ks, fit.roots) - q).max() / np.abs(q).max()
            assert err == pytest.approx(fit.hh.fit_error, rel=1e-6)
            assert fit.hh.fit_error < 0.005                    # measured 0.0032, 0.0028

    def test_g2_damping_slope(self, goland):
        """R2: the fit's slope at k = 0 against Im Q(0.001)/0.001 of the doublet lattice
        (expected 4e-5: the constraint is at k = 0.001, the slope at 0)."""
        bulk, _gi, modes, cache, rfa, _gaf = goland
        phi = np.asarray(modes.mode_shapes)
        for fit in rfa.fits:
            ref = (phi.T @ build_qgg_unsteady(cache.get(fit.mach), 0.001, bulk.aero.refc)
                   @ phi).imag / 0.001
            err = np.abs(low_frequency_slope(fit.hh, fit.roots) - ref).max() / np.abs(ref).max()
            assert err < 1e-3                                   # measured 3.3e-5, 3.1e-5
            assert fit.hh.slope_error == pytest.approx(err, rel=1e-3)
            assert fit.lh is not None and fit.lh.slope_error < 1e-3

    def test_g2_without_the_constraint_the_slope_is_percent_wrong(self, goland):
        """What the constraint removes (note §4: 3.6 % on two modes; here 16 modes)."""
        bulk, gi, modes, cache, _rfa, _gaf = goland
        card = bulk.rfafit
        bulk.rfafit = Rfafit(nlag=4, slope=False)
        try:
            free = _quiet(build_rfa_set, bulk, gi, _quiet(parse_bdf, SAMPLE)[0].subcases[0],
                          np.asarray(modes.mode_shapes), cache)
        finally:
            bulk.rfafit = card
        assert 0.01 < free.fits[0].hh.slope_error < 0.2

    def test_the_slope_is_finite(self, goland):
        """F3 does not apply to a finite wing: Im Q/k has settled by k = 0.001."""
        bulk, gi, modes, cache, _rfa, _gaf = goland
        phi = np.asarray(modes.mode_shapes)[:, :4]
        aero = cache.get(0.5)

        def slope(k):
            return (phi.T @ build_qgg_unsteady(aero, k, bulk.aero.refc) @ phi).imag / k
        a, b = slope(0.001), slope(0.004)
        assert np.abs(a - b).max() < 2e-3 * np.abs(a).max()

    def test_gust_zones(self, goland):
        """One gust column per CAERO1, fitted about the mean x of its control points;
        together, at k = 0, they are the steady incidence column."""
        bulk, _gi, modes, cache, rfa, _gaf = goland
        fit = rfa.fits[0]
        aero = cache.get(0.0)
        assert fit.zone_ids == [2001, 3001]
        for eid, x_ref in zip(fit.zone_ids, fit.zone_x_ref):
            xs = [b.colloc[0] for b in aero.boxes if b.caero_eid == eid]
            assert x_ref == pytest.approx(np.mean(xs))
        phi = np.asarray(modes.mode_shapes)
        w_h = (aero.require_g_load() @ phi).T @ aero.skj
        steady = w_h @ pressure_operator(aero, 0.0, bulk.aero.refc) @ gust_incidence(
            aero, 0.0, np.array([0.0, 0.0, 1.0]), 0.0)
        assert fit.hg.a0.sum(axis=1) == pytest.approx(steady.real, abs=1e-12)
        assert not fit.hg.a2.any()

    def test_a_root_below_the_slope_frequency_warns(self, goland):
        """The slope is imposed at k = 0.001; a lag root below it changes the slope
        between there and k = 0 (measured: 11 % on the 16 modes with a root at 0.0005)."""
        bulk, gi, modes, cache, _rfa, _gaf = goland
        card = bulk.rfafit
        bulk.rfafit = Rfafit(roots=[0.0005, 0.1, 0.5, 1.0])
        try:
            with pytest.warns(UserWarning, match=r"the damping slope of Q_hh at k = 0 is "
                                                 r"\d+\.\d % from the doublet lattice"):
                build_rfa_set(bulk, gi, _quiet(parse_bdf, SAMPLE)[0].subcases[0],
                              np.asarray(modes.mode_shapes), cache)
        finally:
            bulk.rfafit = card

    def test_a_poor_fit_warns_with_the_element(self, goland):
        bulk, gi, modes, cache, _rfa, _gaf = goland
        card = bulk.rfafit
        bulk.rfafit = Rfafit(nlag=1, ngust=1)
        try:
            with pytest.warns(UserWarning, match=r"the fit of Q_hg is \d+\.\d % of its "
                                                 r"largest element away from the table, "
                                                 r"worst at element \(\d+, \d\)"):
                build_rfa_set(bulk, gi, _quiet(parse_bdf, SAMPLE)[0].subcases[0],
                              np.asarray(modes.mode_shapes), cache)
        finally:
            bulk.rfafit = card

    def test_fit_errors_are_reported(self, goland):
        _bulk, _gi, _modes, _cache, rfa, _gaf = goland
        for fit in rfa.fits:
            assert fit.hg.fit_error < 0.05                     # measured 0.046, 0.038
            assert fit.lh is not None and fit.lh.fit_error < 0.01
            assert fit.lg is not None and fit.lg.fit_error < 0.05
        assert [c.tag for c in rfa.channels[:3]] == ["ROOTS FX", "ROOTS FY", "ROOTS FZ"]
        assert rfa.a_mass is not None and rfa.a_mass.shape == (12, 16)


def _symmetric_pair(bulk, gi, modes):
    """The symmetric flap and torsion modes of the two separately clamped wings: Flaps'
    model (``tests/integration/test_goland_flutter.py``)."""
    phi, hz = np.asarray(modes.mode_shapes), np.asarray(modes.frequencies_hz)
    mirror = np.zeros((phi.shape[0],) * 2)
    for g in range(1, 14):
        for c, s in enumerate((1.0, -1.0, 1.0, -1.0, 1.0, -1.0)):
            a, b = 6 * gi[g] + c, 6 * gi[g + 100] + c
            mirror[a, b] = mirror[b, a] = s
    t = np.zeros((phi.shape[1], 2))
    freqs = []
    for col, target in enumerate((7.370, 14.119)):
        pair = [j for j in range(len(hz)) if abs(hz[j] - target) < 2e-3]
        assert len(pair) == 2
        _u, _s, vt = np.linalg.svd(0.5 * (phi[:, pair] + mirror @ phi[:, pair]))
        t[pair, col] = vt[0]
        freqs.append(hz[pair[0]])
    return t, np.array(freqs)


def _project(term, t, gust=False):
    left = t.T
    if gust:
        return RfaTerm(a0=left @ term.a0, a1=left @ term.a1, a2=left @ term.a2,
                       e=np.array([left @ e for e in term.e]), fit_error=0.0)
    return RfaTerm(a0=left @ term.a0 @ t, a1=left @ term.a1 @ t, a2=left @ term.a2 @ t,
                   e=np.array([left @ e @ t for e in term.e]), fit_error=0.0)


def _crossing(worst, lo=100.0, hi=220.0):
    """Bisect the speed at which the real part of ``worst(speed)`` changes sign."""
    p_lo = worst(lo)
    assert p_lo.real < 0.0 < worst(hi).real
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        p = worst(mid)
        if p.real < 0.0:
            lo, p_lo = mid, p
        else:
            hi = mid
    return 0.5 * (lo + hi), p_lo.imag / (2.0 * math.pi)


class TestFlutter:
    """G6: the Goland flutter point from the eigenvalues of the state matrix."""
    FLAPS_CONVERGED_SPEED = 154.710 - (170.716 - 154.710) / 3.0     # 149.375 m/s (#145)

    def test_g6_state_space_against_p_k_and_flaps(self, goland):
        bulk, gi, modes, cache, rfa, _gaf = goland
        refc = bulk.aero.refc
        t, freqs = _symmetric_pair(bulk, gi, modes)
        fit16 = next(f for f in rfa.fits if f.mach == 0.5)
        fit = RfaFit(mach=0.5, ks=fit16.ks, roots=fit16.roots, gust_roots=fit16.gust_roots,
                     hh=_project(fit16.hh, t),
                     hg=_project(fit16.hg, t, gust=True), lh=None, lg=None,
                     zone_ids=fit16.zone_ids, zone_x_ref=fit16.zone_x_ref)
        stiff = np.diag((2.0 * math.pi * freqs) ** 2)

        def worst_ss(speed):
            ss = state_space(fit, refc, np.eye(2), stiff, speed, 0.5 * RHO * speed ** 2)
            ev = np.linalg.eigvals(ss.a)
            ev = ev[ev.imag > 2.0 * math.pi * 3.0]
            return ev[np.argmax(ev.real)]

        # the reference: the shipped PK solver (SOL 145, #149), the doublet lattice
        # evaluated at the iterated k
        from sbeam.solver.sol145 import ModalAero, pk_roots
        modal = ModalAero(cache.get(0.5), np.asarray(modes.mode_shapes) @ t, refc)

        def worst_pk(speed):
            roots, _ = pk_roots(np.eye(2), np.zeros((2, 2)), stiff, modal, refc, RHO,
                                speed, eps=1e-9)
            return max((r.eigenvalue for r in roots), key=lambda p: p.real)

        v_ss, f_ss = _crossing(worst_ss)
        v_pk, f_pk = _crossing(worst_pk)
        assert v_pk == pytest.approx(148.63, abs=0.1)          # the note's reference
        assert v_ss == pytest.approx(v_pk, rel=0.005)
        assert f_ss == pytest.approx(f_pk, rel=0.005)
        assert v_ss == pytest.approx(self.FLAPS_CONVERGED_SPEED, rel=0.01)


# ---------------------------------------------------------------------------
# The state space against the frequency-domain SOL 146
# ---------------------------------------------------------------------------

def _fit_of_a_sol146_deck(bulk, sc, card=None):
    """The SOL 146 deck's own model fitted at Mach 0 with the sample's table."""
    gi = build_grid_index(bulk)
    modes = _quiet(run_sol103, bulk, sc)
    bulk.mkaero1s = [Mkaero1(machs=[0.0], ks=KS[1:])]
    bulk.rfafit = card or Rfafit()
    try:
        rfa = _quiet(build_rfa_set, bulk, gi, sc, np.asarray(modes.mode_shapes))
    finally:
        bulk.mkaero1s, bulk.rfafit = [], None
    return gi, modes, rfa


def _modal(modes, ref):
    """Generalized mass, stiffness and damping as SOL 146 uses them (rigid modes at zero)."""
    lam = np.asarray(modes.eigenvalues, dtype=float).copy()
    lam[:ref.n_rigid] = 0.0
    m_h = np.asarray(modes.generalized_masses, dtype=float)
    return np.diag(m_h), np.diag(m_h * lam), np.diag(ref.modal_damping_g * np.sqrt(lam) * m_h)


@pytest.fixture(scope="module")
def clamped():
    cc, bulk = _quiet(parse_bdf, V30)
    sc = cc.subcases[0]
    aero = _quiet(build_aero_model, bulk, grid_index=build_grid_index(bulk), mach=0.0)
    return bulk, sc, _quiet(run_sol146, bulk, sc, aero)


def _load_transfer(ref, modes, rfa):
    """Monitor-load transfer functions of the state space per unit gust angle at GUST's
    X0, at SOL 146's frequencies: each zone's input is the gust delayed to its x_ref."""
    fit = rfa.fits[0]
    m, k, damp = _modal(modes, ref)
    ss = state_space(fit, rfa.refc, m, k, ref.velocity, ref.q, b_hh=damp,
                     a_mass=rfa.a_mass)
    n = ss.n_modes
    got = np.zeros_like(ref.h_load)
    for i, f in enumerate(ref.frequencies_hz):
        om = 2.0 * math.pi * f
        w = np.exp(-1j * om * (np.array(fit.zone_x_ref) - ref.x0_basic) / ref.velocity)
        u = np.concatenate([w, 1j * om * w, np.zeros(n)])
        x = np.linalg.solve(1j * om * np.eye(ss.a.shape[0]) - ss.a, ss.b @ u)
        got[i] = (ss.c @ x + ss.d @ u)[n:]
    return got


def _worst(ref, got, tag):
    j = [c.tag for c in ref.channels].index(tag)
    return np.abs(got[:, j] - ref.h_load[:, j]).max() / np.abs(ref.h_load[:, j]).max()


class TestAgainstSol146Clamped:
    """G7: the monitor-load transfer function of the state space against SOL 146's, the
    V30 deck, 0.25 to 17 Hz (k to 0.98), within 2 % of each row's largest value.

    The gust column is what a few lags follow least well ([ZAERO-TM-9-2] p. 10-5), so it
    has its own roots, eight by default: with four, root torque is 4.6 % out at its
    12.5 Hz peak (k = 0.72), the fit error of the column."""
    TAGS = ("ROOTS FZ", "ROOTS MX", "ROOTS MY", "ROOTP FZ")

    def test_g7_load_transfer_functions(self, clamped):
        bulk, sc, ref = clamped
        _gi, modes, rfa = _fit_of_a_sol146_deck(bulk, sc)
        assert [c.tag for c in ref.channels] == [c.tag for c in rfa.channels]
        assert ref.reduced_frequencies[-1] < 1.0               # inside the fitted table
        got = _load_transfer(ref, modes, rfa)
        for tag in self.TAGS:
            assert _worst(ref, got, tag) < 0.02, tag           # measured: 1.4 % at most

    def test_g7_four_gust_roots_are_not_enough(self, clamped):
        bulk, sc, ref = clamped
        _gi, modes, rfa = _fit_of_a_sol146_deck(bulk, sc, Rfafit(ngust=4))
        err = _worst(ref, _load_transfer(ref, modes, rfa), "ROOTS MY")
        assert 0.03 < err < 0.06                               # measured 4.6 %
        assert err < 1.2 * rfa.fits[0].hg.fit_error            # it is the column's error

    def test_state_space_sizes(self, clamped):
        bulk, sc, ref = clamped
        _gi, modes, rfa = _fit_of_a_sol146_deck(bulk, sc)
        m, k, damp = _modal(modes, ref)
        ss = state_space(rfa.fits[0], rfa.refc, m, k, 100.0, 6125.0, b_hh=damp,
                         a_mass=rfa.a_mass)
        assert (ss.n_modes, ss.n_lag, ss.n_gust_lag, ss.n_zone) == (16, 4, 8, 2)
        assert ss.a.shape == (2 * 16 + 4 * 16 + 8 * 2,) * 2
        assert ss.b.shape == (112, 2 * 2 + 16)
        assert ss.c.shape == (16 + 12, 112) and ss.d.shape == (28, 20)
        # at q = 0 the modes are the structure's: undamped frequencies of K and M
        still = state_space(rfa.fits[0], rfa.refc, m, k, 100.0, 0.0, a_mass=rfa.a_mass)
        ev = np.linalg.eigvals(still.a)
        hz = np.sort(ev.imag[ev.imag > 1.0]) / (2.0 * math.pi)
        assert hz == pytest.approx(np.asarray(modes.frequencies_hz), rel=1e-8)

    @pytest.mark.parametrize("kwargs, text", [
        ({"velocity": 0.0}, "velocity = 0.0 must be > 0"),
        ({"q": -1.0}, "q = -1.0 must be >= 0"),
        ({"a_mass": None}, "monitor-load rows; give a_mass"),
        ({"m_hh": np.eye(3)}, "m_hh has shape \\(3, 3\\); the fit is on 16 modes"),
    ])
    def test_bad_state_space_input_is_named(self, clamped, kwargs, text):
        bulk, sc, ref = clamped
        _gi, modes, rfa = _fit_of_a_sol146_deck(bulk, sc)
        m, k, _damp = _modal(modes, ref)
        args = {"m_hh": m, "k_hh": k, "velocity": 100.0, "q": 6125.0, "a_mass": rfa.a_mass}
        args.update(kwargs)
        with pytest.raises(ValueError, match=text):
            state_space(rfa.fits[0], rfa.refc, **args)


# ---------------------------------------------------------------------------
# The aircraft free in plunge: the k → 0 gates
# ---------------------------------------------------------------------------

T_G, ALPHA, PERIOD = 0.915, 0.02, 20.0


def _free_deck():
    """The G7 model of #16 (``tests/solver/test_sol146.py``) with nine modes: V30's wing
    free in plunge with 5000 kg at the root, a 1 − cos gust of 0.915 s, Fourier period
    20 s, 0.05 to 17 Hz."""
    ts = np.linspace(0.0, T_G, 41)
    ys = 0.5 * (1.0 - np.cos(2.0 * np.pi * ts / T_G))
    pairs = [f"{t:.6f}, {y:.8f}" for t, y in zip(ts, ys)] + [f"{T_G + 0.5:.6f}, 0.0"]
    rows = ["+, " + ", ".join(pairs[i:i + 4]) for i in range(0, len(pairs), 4)]
    rows[-1] += ", ENDT"
    text = V30.read_text()
    for old, new in (
            ("SPC1, 1, 123456, 1, 101",
             "SPC1, 1, 12456, 1\nRBE2, 900, 1, 123456, 101\nCONM2, 950, 1, , 5000.0"),
            ("EIGRL, 1, , , 16", "EIGRL, 1, , , 9"),
            ("FREQ1, 12, 0.25, 0.25, 67", "FREQ1, 12, 0.05, 0.05, 339"),
            ("TSTEP, 13, 400, 0.01", "TSTEP, 13, 2000, 0.01"),
            ("TABLED1, 15\n+, 0.0, 0.0, 0.1, 0.5, 0.2, 0.0, 0.3, 0.0, ENDT",
             "TABLED1, 15\n" + "\n".join(rows)),
            ("GUST, 10, 11, 0.05, -5.0, 100.0", f"GUST, 10, 11, {ALPHA}, -5.0, 100.0")):
        assert text.count(old) == 1, old
        text = text.replace(old, new)
    return text


@pytest.fixture(scope="module")
def free(tmp_path_factory):
    path = tmp_path_factory.mktemp("rfa") / "free.bdf"
    path.write_text(_free_deck())
    cc, bulk = _quiet(parse_bdf, path)
    sc = cc.subcases[0]
    gi = build_grid_index(bulk)
    aero = _quiet(build_aero_model, bulk, grid_index=gi, mach=0.0)
    ref = _quiet(run_sol146, bulk, sc, aero)
    _gi, modes, rfa = _fit_of_a_sol146_deck(bulk, sc)
    return bulk, sc, gi, aero, ref, modes, rfa


def _gust(t, delay):
    """The 1 − cos gust angle and its rate at a point ``delay`` seconds downstream."""
    tau = t - delay
    on = (tau >= 0.0) & (tau <= T_G)
    w = np.where(on, ALPHA * 0.5 * (1.0 - np.cos(2.0 * np.pi * tau / T_G)), 0.0)
    wd = np.where(on, ALPHA * (np.pi / T_G) * np.sin(2.0 * np.pi * tau / T_G), 0.0)
    return w, wd


class TestFreeAircraft:
    def test_the_model_is_the_one_meant(self, free):
        _bulk, _sc, _gi, _aero, ref, modes, _rfa = free
        assert ref.n_rigid == 1
        assert np.asarray(modes.frequencies_hz)[1] == pytest.approx(3.064, abs=2e-3)

    def test_g1_one_zero_eigenvalue(self, free):
        """R1: the plunge column of Q(0) is zero (no incidence from a translation), A0 is
        Q(0), so the free plunge mode keeps its zero eigenvalue at q = 6125."""
        _bulk, _sc, _gi, _aero, ref, modes, rfa = free
        fit = rfa.fits[0]
        assert np.abs(fit.hh.a0[:, 0]).max() < 1e-9 * np.abs(fit.hh.a0).max()
        m, k, damp = _modal(modes, ref)
        ev = np.linalg.eigvals(state_space(fit, rfa.refc, m, k, ref.velocity, ref.q,
                                           b_hh=damp, a_mass=rfa.a_mass).a)
        small = np.abs(ev) < 1e-6 * np.abs(ev).max()
        assert int(small.sum()) == 1
        assert ev[~small].real.max() < 0.0
        # the slowest other root is the aircraft's own plunge damping, about −1 /s (note §4)
        assert ev[~small][np.argmin(np.abs(ev[~small]))].real == pytest.approx(-1.05, abs=0.05)

    def test_g1b_a_fitted_a0_makes_the_free_mode_unstable(self, free):
        """F1, the odd low-frequency behaviour: with A0 left to the least squares the
        plunge column of A0 is not zero, a negative aerodynamic spring on a free mode,
        and the state matrix has a positive real root and no zero one.  Note §4 has
        +0.0175 /s with four lags: its table held k = 0.001 as well, which is added
        here.  ``state_space`` warns of the root (note D6)."""
        bulk, _sc, _gi, aero, ref, modes, rfa = free
        fit = rfa.fits[0]
        phi = np.asarray(modes.mode_shapes)
        w_h = (aero.require_g_load() @ phi).T @ aero.skj
        slope_h, plunge_h = aero.require_g_slope() @ phi, aero.require_g_cp() @ phi
        refc = bulk.aero.refc
        ks = [0.0, 0.001] + KS[1:]
        q = np.array([w_h @ pressure_operator(aero, kk, refc)
                      @ (slope_h - 1j * (2.0 * kk / refc) * plunge_h) for kk in ks])
        q[0] = q[0].real
        loose = fit_roger(ks, q, fit.roots, fix_a0=False)
        assert np.abs(loose.a0[:, 0]).max() > 1e-7 * np.abs(q[0]).max()
        bad = RfaFit(mach=0.0, ks=KS, roots=fit.roots, gust_roots=fit.gust_roots, hh=loose,
                     hg=fit.hg, lh=None,
                     lg=None, zone_ids=fit.zone_ids, zone_x_ref=fit.zone_x_ref)
        m, k, damp = _modal(modes, ref)
        with pytest.warns(UserWarning, match=r"has a real positive root, 0\.017\d /s"):
            ev = np.linalg.eigvals(state_space(bad, refc, m, k, ref.velocity, ref.q,
                                               b_hh=damp).a)
        assert int((np.abs(ev) < 1e-6 * np.abs(ev).max()).sum()) == 0
        worst = ev[np.argmax(ev.real)]
        assert worst.imag == 0.0
        assert worst.real == pytest.approx(0.0175, rel=0.2)

    def test_g4_gust_response_against_sol146(self, free):
        """R4.  Peak and rebound acceleration of the root grid within 1 % of the
        frequency-domain run; no drift: the plunge velocity is zero at 20 s.

        Displacement: the Fourier method is periodic and has no f = 0 term, so SOL 146's
        z has the mean velocity z_end/T removed and returns to zero over the period.
        The state space keeps the true z_end; SOL 146's z at 9.15 s is z_end·(1 − 9.15/20).
        """
        bulk, _sc, gi, _aero, ref, modes, rfa = free
        fit = rfa.fits[0]
        m, k, damp = _modal(modes, ref)
        ss = state_space(fit, rfa.refc, m, k, ref.velocity, ref.q, b_hh=damp,
                         a_mass=rfa.a_mass)
        n = ss.n_modes
        zrow = np.asarray(modes.mode_shapes)[6 * gi[1] + 2, :]
        t = np.arange(0.0, PERIOD + 1e-9, 0.002)
        u = np.zeros((len(t), ss.b.shape[1]))
        for z, x_ref in enumerate(fit.zone_x_ref):
            u[:, z], u[:, ss.n_zone + z] = _gust(t, (x_ref - ref.x0_basic) / ref.velocity)
        c = np.vstack([np.hstack([zrow, np.zeros(ss.a.shape[0] - n)]),
                       np.hstack([np.zeros(n), zrow, np.zeros(ss.a.shape[0] - 2 * n)]),
                       zrow @ ss.c[:n]])
        d = np.vstack([np.zeros((2, ss.b.shape[1])), zrow @ ss.d[:n]])
        _t, y, _x = lsim(SciStateSpace(ss.a, ss.b, c, d), u, t)
        a_ref = ref.modal_accel_history @ zrow
        z_ref = ref.modal_history @ zrow
        acc = np.interp(ref.times, t, y[:, 2])
        assert a_ref.max() == pytest.approx(1.676, abs=0.002)   # the SOL 146 reference
        assert acc.max() == pytest.approx(a_ref.max(), rel=0.01)
        assert acc.min() == pytest.approx(a_ref.min(), rel=0.01)
        assert abs(y[-1, 1]) < 1e-6
        i = int(np.argmin(np.abs(ref.times - 10.0 * T_G)))
        z_end = y[-1, 0]
        assert z_end == pytest.approx(0.915, abs=0.005)
        assert z_end == pytest.approx(z_ref[i] / (1.0 - ref.times[i] / PERIOD), rel=0.01)
        assert abs(z_ref[-1]) < 1e-3 * z_end                  # SOL 146's returns to zero

    def test_g5_gust_force_history(self, free):
        """R5: the generalized gust force of the plunge mode from the fitted columns
        (each zone's column about its own reference point, the input delayed to it)
        against the inverse Fourier transform of the exact column about GUST's X0."""
        bulk, sc, _gi, aero, ref, modes, rfa = free
        fit = rfa.fits[0]
        refc, vel, qd = bulk.aero.refc, ref.velocity, ref.q
        b, roots = 0.5 * refc, np.asarray(fit.gust_roots)
        t = np.arange(0.0, 4.0, 0.002)
        got = np.zeros(len(t))
        for z, x_ref in enumerate(fit.zone_x_ref):
            w, wd = _gust(t, (x_ref - ref.x0_basic) / vel)
            got += qd * (fit.hg.a0[0, z] * w + (b / vel) * fit.hg.a1[0, z] * wd)
            for j, beta in enumerate(roots):
                lag = SciStateSpace([[-(vel / b) * beta]], [[1.0]], [[1.0]], [[0.0]])
                got += qd * fit.hg.e[j][0, z] * lsim(lag, wd, t)[1]
        # exact: harmonics of a 4 s period to 17 Hz
        phi0 = np.asarray(modes.mode_shapes)[:, :1]
        w_h = (aero.require_g_load() @ phi0).T @ aero.skj
        table = bulk.tabled1s[bulk.tload1s[sc.dload_sid].tid]
        n_max = 68
        amps = ALPHA * fourier_coefficients(table, 4.0, n_max)[1:]
        omegas = 2.0 * math.pi * np.arange(1, n_max + 1) / 4.0
        force = np.array([
            qd * (w_h @ pressure_operator(aero, om * refc / (2.0 * vel), refc)
                  @ gust_incidence(aero, om / vel, np.array([0.0, 0.0, 1.0]),
                                   ref.x0_basic))[0] for om in omegas])
        # the series is taken as zero at t = 0, where the gust has not reached the wing
        exact = fourier_series((force * amps)[:, None], omegas, t)[:, 0]
        assert np.abs(got - exact).max() < 0.01 * np.abs(exact).max()


# ---------------------------------------------------------------------------
# A wing and a tail: two gust zones with different delays (note Q4)
# ---------------------------------------------------------------------------

_TAIL = """$ a tail 6 m aft on a boom clamped with the wing roots, its own panel and monitor
GRID, 201, , 6.0, 0.0, 0.0
GRID, 202, , 6.0, 1.0, 0.0
GRID, 203, , 6.0, 2.0, 0.0
CBAR, 201, 1, 1, 201, 0.0, 1.0, 0.0
CBAR, 202, 1, 201, 202, 1.0, 0.0, 0.0
CBAR, 203, 1, 202, 203, 1.0, 0.0, 0.0
CONM2, 1201, 201, , 10.0
CONM2, 1202, 202, , 10.0
CONM2, 1203, 203, , 10.0
CAERO1, 4001, 10, 0, 4, 4, 0, 0, 1
+, 5.6, 0.0, 0.0, 1.0, 5.6, 2.0, 0.0, 1.0
SET1, 12, 201, 202, 203
SPLINE2, 302, 4001, 4001, 4016, 12, 0.0, 1.0, 1
+, 0.0, 0.0
AECOMP, TAIL, SET1, 22
SET1, 22, 202, 203
MONPNT1 TAILS   tail about its root
+, 123456, TAIL, 0, 6.0, 0.0, 0.0
"""


@pytest.fixture(scope="module")
def wing_tail(tmp_path_factory):
    path = tmp_path_factory.mktemp("rfa_tail") / "tail.bdf"
    text = V30.read_text()
    assert text.count("ENDDATA") == 1
    path.write_text(text.replace("ENDDATA", _TAIL + "ENDDATA"))
    cc, bulk = _quiet(parse_bdf, path)
    sc = cc.subcases[0]
    aero = _quiet(build_aero_model, bulk, grid_index=build_grid_index(bulk), mach=0.0)
    return bulk, sc, _quiet(run_sol146, bulk, sc, aero)


class TestWingAndTail:
    """One gust input per lifting surface, each column fitted about its own reference
    point and delayed to it by the reader: the gate the ruling on Q4 asks for.  The tail
    is 5.5 m behind the wing's reference point, 0.055 s at 100 m/s, a phase of 5.9 rad at
    17 Hz: fitted about one point for both surfaces, that phase is what a rational
    function cannot follow.

    The delays do not remove the transport lag between the surfaces: the downwash of the
    wing reaches the tail 0.055 s later, and that phase is inside Q itself (in Q_hh, and
    in the tail's load from the gust on the wing).  The tail's own loads therefore need
    more roots than the card's defaults: measured 5.4 and 5.9 % of their largest with
    NLAG 4 and NGUST 8, 0.5 % with 8 and 12; either alone leaves them near 6 %."""

    def test_zones_have_their_own_reference_points(self, wing_tail):
        bulk, sc, _ref = wing_tail
        _gi, _modes, rfa = _fit_of_a_sol146_deck(bulk, sc)
        fit = rfa.fits[0]
        assert fit.zone_ids == [2001, 3001, 4001]
        assert fit.zone_x_ref[0] == fit.zone_x_ref[1] == pytest.approx(0.419875)
        assert fit.zone_x_ref[2] == pytest.approx(5.6 + 0.25 * (0.75 + 1.75 + 2.75 + 3.75) / 4)
        assert fit.hg.fit_error < 0.03 and fit.lg is not None and fit.lg.fit_error < 0.03

    def test_load_transfer_functions_against_sol146(self, wing_tail):
        bulk, sc, ref = wing_tail
        _gi, modes, rfa = _fit_of_a_sol146_deck(bulk, sc, Rfafit(nlag=8, ngust=12))
        got = _load_transfer(ref, modes, rfa)
        for tag in ("ROOTS FZ", "ROOTS MX", "ROOTS MY", "TAILS FZ", "TAILS MX"):
            assert _worst(ref, got, tag) < 0.01, tag           # measured: 0.5 % at most

    def test_the_default_roots_on_tandem_surfaces(self, wing_tail):
        """The card's defaults: the wing's loads are within the note's 2 %, the tail's
        are not (the transport lag between the surfaces)."""
        bulk, sc, ref = wing_tail
        _gi, modes, rfa = _fit_of_a_sol146_deck(bulk, sc)
        got = _load_transfer(ref, modes, rfa)
        for tag in ("ROOTS FZ", "ROOTS MX", "ROOTS MY"):
            assert _worst(ref, got, tag) < 0.02, tag
        for tag in ("TAILS FZ", "TAILS MX"):
            assert 0.03 < _worst(ref, got, tag) < 0.08, tag    # measured 5.4, 5.9 %

    def test_a_poorly_fitted_load_is_warned_by_name(self, wing_tail):
        """Ruled (#151): no automatic root counts; RFAFIT warns when a monitor load's own
        row is more than 2 % of its largest value from the table (the tolerance of the
        note's gate on loads).  The matrix-wide errors here are 0.3 and 1.0 %, under the
        5 % of the matrix warning; the tail's rows are 2.6 to 4.9 %, the wing's at most
        1.2 %."""
        bulk, sc, _ref = wing_tail
        gi = build_grid_index(bulk)
        modes = _quiet(run_sol103, bulk, sc)

        def fit_warnings(card):
            bulk.mkaero1s, bulk.rfafit = [Mkaero1(machs=[0.0], ks=KS[1:])], card
            try:
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    rfa = build_rfa_set(bulk, gi, sc, np.asarray(modes.mode_shapes))
            finally:
                bulk.mkaero1s, bulk.rfafit = [], None
            return rfa, [str(w.message) for w in caught if "monitor load" in str(w.message)]

        rfa, said = fit_warnings(Rfafit())
        assert len(said) == 2                              # Q_lh and Q_lg
        on_modes = next(m for m in said if "in Q_lh" in m)
        on_gust = next(m for m in said if "in Q_lg" in m)
        for message in said:
            assert "TAILS FZ, TAILS MX, TAILS MY" in message and "ROOTS" not in message
            assert "3 monitor loads are fitted more than 2 %" in message
        assert "with NLAG = 4: raise NLAG" in on_modes
        assert "with NGUST = 8: raise NGUST" in on_gust
        fit = rfa.fits[0]
        tags = [ch.tag for ch in rfa.channels]
        tail = [i for i, t in enumerate(tags) if t.startswith("TAILS") and t[-2:] in ("FZ", "MX", "MY")]
        wing = [i for i, t in enumerate(tags) if t.startswith("ROOT")]
        assert 0.02 < fit.lh.row_error[tail].min() and fit.lh.row_error[tail].max() < 0.05
        assert 0.04 < fit.lg.row_error[tail].min() and fit.lg.row_error[tail].max() < 0.06
        assert max(fit.lh.row_error[wing].max(), fit.lg.row_error[wing].max()) < 0.015
        assert fit.lh.fit_error < 0.05 and fit.lg.fit_error < 0.05     # no matrix warning

        rfa, said = fit_warnings(Rfafit(nlag=8, ngust=12))
        assert said == []
        assert max(rfa.fits[0].lh.row_error.max(), rfa.fits[0].lg.row_error.max()) < 0.006
        # raising one of the two clears its own warning only
        _rfa, said = fit_warnings(Rfafit(nlag=8))
        assert len(said) == 1 and "raise NGUST" in said[0]

    def test_the_delays_are_what_makes_it_work(self, wing_tail):
        """The same state space with the tail's input not delayed beyond the wing's is
        far from SOL 146 on the tail's own load."""
        bulk, sc, ref = wing_tail
        _gi, modes, rfa = _fit_of_a_sol146_deck(bulk, sc)
        fit = rfa.fits[0]
        fit.zone_x_ref = [fit.zone_x_ref[0]] * 3
        assert _worst(ref, _load_transfer(ref, modes, rfa), "TAILS FZ") > 0.5
