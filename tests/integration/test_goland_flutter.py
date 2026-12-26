"""The Goland wing against Flaps 2.3.4: the v0.5.0 handoff gate (#145).

The flutter point is found with sbeam's own PK solver (SOL 145, #149) on two modes, with Q
evaluated at the iterated reduced frequency.

Flaps' own doublet lattice differs from sbeam's in two modelling choices, read from its
source (``src/bin/fem/dlm.cpp``, a port of G. Kennedy's 2015 code):

* ``nodal_forces`` shares each box's force equally between its four corners, so the force
  acts at the box mid-chord.  sbeam puts it on the 1/4-chord line, as MSC does: "the box
  force acts at the box quarter-chord" ([MSC-AAUG-2021-3] p. 217).  A two-dimensional
  flat plate has its centre of lift at exactly c/4 with the first and c/4 + c/(4m) with
  the second, for m boxes on the chord.
* the steady part comes from the doublet-line kernel (``steadykernel{false}``), where
  sbeam uses its vortex lattice.

Flaps' printed flutter points, sea level, Mach 0.5 (flaps_env ``docs/demo_results.md``):
its own ``goland.fp`` mesh, 4 boxes on the chord and 12 strips, 170.716 m/s, 9.81959 Hz;
16 boxes and 48 strips, 154.710 m/s, 10.0361 Hz.  The mid-chord error is first order in
the box chord, so the mesh-converged speed is 154.710 - (170.716 - 154.710)/3 = 149.375.
"""
import copy
import warnings
from pathlib import Path

import numpy as np
import pytest

from sbeam.aero.aero_model import build_aero_model
from sbeam.aero.dlm import kernel_matrix
from sbeam.aero.spline import build_spline_operators
from sbeam.aero.unsteady import build_qgg_unsteady
from sbeam.assembly.load_vector import build_grid_index
from sbeam.parser.bdf_reader import parse_bdf
from sbeam.solver.gaf import gaf_table
from sbeam.solver.sol103 import run_sol103
from sbeam.solver.sol145 import pk_roots

DECK = Path(__file__).parents[2] / "sample" / "goland_wing" / "goland_wing_gaf.bdf"

FLAPS_4X12 = (170.716, 9.81959)          # Flaps' own fem+dlm, goland.fp's mesh
FLAPS_16X48 = (154.710, 10.0361)
FLAPS_CONVERGED_SPEED = FLAPS_16X48[0] - (FLAPS_4X12[0] - FLAPS_16X48[0]) / 3.0
RHO = 1.225                               # sea level, kg/m^3


@pytest.fixture(scope="module")
def goland():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cc, bulk = parse_bdf(DECK)
        gi = build_grid_index(bulk)
        modes = run_sol103(bulk, cc.subcases[0])
        aero = build_aero_model(bulk, grid_index=gi, mach=0.5)
    phi, hz = modes.mode_shapes, modes.frequencies_hz
    # every mode comes twice (port and starboard wings are clamped separately): take the
    # symmetric member of the flap pair and of the torsion pair, which is Flaps' model
    mirror = np.zeros((phi.shape[0],) * 2)
    for g in range(1, 14):
        for c, s in enumerate((1.0, -1.0, 1.0, -1.0, 1.0, -1.0)):
            a, b = 6 * gi[g] + c, 6 * gi[g + 100] + c
            mirror[a, b] = mirror[b, a] = s
    cols, freqs = [], []
    for target in (7.370, 14.119):
        pair = [j for j in range(len(hz)) if abs(hz[j] - target) < 2e-3]
        assert len(pair) == 2, (target, hz)
        _u, _s, vt = np.linalg.svd(0.5 * (phi[:, pair] + mirror @ phi[:, pair]))
        cols.append(phi[:, pair] @ vt[0])         # unit combination: unit generalized mass
        freqs.append(hz[pair[0]])
    sym = np.array(cols).T
    assert np.abs(mirror @ sym - sym).max() < 1e-8
    return bulk, gi, aero, sym, np.array(freqs)


def _flutter(q_of_rf, freqs_hz, refc):
    """Speed and frequency where the flap-torsion root crosses to positive damping.

    The shipped PK solver (``sbeam.solver.sol145.pk_roots``, #149) on two modes with
    M = I; ``q_of_rf`` gives Q at the reduced frequency Flaps uses, rf = ω/V.
    """
    stiff = np.diag((2.0 * np.pi * freqs_hz) ** 2)
    n = len(freqs_hz)

    def q_form(k):
        kk = max(k, 1.0e-3)                    # Qᴵ/k at k = 0, as the solver takes it
        a = q_of_rf(2.0 * kk / refc)
        return a.real + 1j * a.imag / kk

    def root(speed, _omega):
        roots, _ = pk_roots(np.eye(n), np.zeros((n, n)), stiff, q_form, refc, RHO, speed,
                            eps=1.0e-10)
        return max((r.eigenvalue for r in roots), key=lambda p: p.real)

    lo, hi = 100.0, 220.0
    p_lo, p_hi = root(lo, 2 * np.pi * 10.0), root(hi, 2 * np.pi * 10.0)
    assert p_lo.real < 0.0 < p_hi.real
    p_mid = p_lo
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        p_mid = root(mid, p_lo.imag)
        if p_mid.real < 0.0:
            lo, p_lo = mid, p_mid
        else:
            hi = mid
    return 0.5 * (lo + hi), p_mid.imag / (2.0 * np.pi)


def test_the_deck_is_flaps_model(goland):
    """Flaps prints the coupled modes of goland.fp as 7.370 and 14.119 Hz; the table is
    goland.fp's rf = 0.001, 0.1, 0.3, 2.0 with the k = 0 block ahead."""
    bulk, _gi, aero, _sym, freqs = goland
    assert freqs == pytest.approx([7.370, 14.119], abs=1e-3)
    b = bulk.aero.refc / 2.0
    assert [(m, round(k / b, 9)) for m, k in gaf_table(bulk)] == [
        (0.5, 0.0), (0.5, 0.001), (0.5, 0.1), (0.5, 0.3), (0.5, 2.0)]
    assert len(aero.boxes) == 2 * 12 * 4


def test_kernel_with_flaps_choices_gives_flaps_flutter_point(goland):
    """Same mesh, Flaps' two choices applied here and nowhere in sbeam: within 1 % of the
    speed and frequency Flaps prints for its own doublet lattice."""
    bulk, gi, aero, sym, freqs = goland
    centred = [copy.copy(b) for b in aero.boxes]
    for b in centred:
        b.force_point = 0.25 * np.sum(np.array(b.corners, dtype=float), axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ops = build_spline_operators(bulk, centred, gi)
    assert ops is not None
    load = ops.g_load.T @ aero.skj
    slope, plunge = aero.require_g_slope() @ sym, aero.require_g_cp() @ sym

    def q_of_rf(rf):
        d = kernel_matrix(aero.boxes, 0.5, rf)                 # whole kernel, steady part too
        return sym.T @ (load @ np.linalg.solve(d, aero.djk @ (slope - 1j * rf * plunge)))

    speed, hz = _flutter(q_of_rf, freqs, bulk.aero.refc)
    assert speed == pytest.approx(FLAPS_4X12[0], rel=0.01)
    assert hz == pytest.approx(FLAPS_4X12[1], rel=0.01)


def test_sbeam_on_the_coarse_mesh_gives_flaps_converged_speed(goland):
    """sbeam as shipped, on goland.fp's 4 × 12 mesh, against the speed Flaps' own method
    converges to with mesh refinement: within 1 %.  The frequency is held to 2 % of
    Flaps' fine-mesh value, which is not extrapolated (it does not move monotonically)."""
    bulk, _gi, aero, sym, freqs = goland
    refc = bulk.aero.refc

    def q_of_rf(rf):
        return sym.T @ build_qgg_unsteady(aero, rf * refc / 2.0, refc) @ sym

    speed, hz = _flutter(q_of_rf, freqs, refc)
    assert FLAPS_CONVERGED_SPEED == pytest.approx(149.375, abs=1e-3)
    assert speed == pytest.approx(FLAPS_CONVERGED_SPEED, rel=0.01)
    assert hz == pytest.approx(FLAPS_16X48[1], rel=0.02)
    # and it is not Flaps' coarse-mesh number: the two methods differ by 12 % there
    assert speed < 0.9 * FLAPS_4X12[0]
