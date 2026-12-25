"""GAF export driver: Q_hh(M, k) over the MKAERO1 table (#12).

Gates of the design note ``docs/25_notes/matrix_gaf_export.md`` §6:
  G3   HA144A full-span, M 0.9, k = 0: the rigid heave and pitch columns of Q_hh give the
       rigid-airplane C_Zα = 5.071 and C_Mα = −2.871 that MSC printed
       ([DTIC-ADA370433] Table 3.1.1).  The independent gate.
  G4   The same Q_hh(M 0.9, 0) on HA144A's elastic modes against the a-set product the
       SOL 144 ROM path forms, ``build_gaf(Q_aa, phi_free)`` (two routes).  The ROM
       path's own ``Sol144Result.q_hh`` needs a static solve, which HA144A (free in
       plunge and pitch) does not have, so that result is compared on the restrained
       wing deck.
  G4b  Block order for two cards that share a Mach; the k = 0 block is real.
  G5   One mode set for every Mach.
"""
import warnings

import numpy as np
import pytest

from sbeam.aero.aero_model import build_aero_model
from sbeam.aero.coupling import build_gaf, build_qaa
from sbeam.assembly.reduction import reduce_to_aset
from sbeam.assembly.load_vector import build_grid_index
from sbeam.assembly.rigid_body import build_rigid_vectors_g
from sbeam.model.aero import Aero, Mkaero1
from sbeam.model.load import Eigrl
from sbeam.parser.bdf_reader import parse_bdf
from sbeam.parser.case_control import SubcaseControl
from sbeam.solver.gaf import build_gaf_set, gaf_table, qgg_at
from sbeam.solver.sol103 import run_sol103
from sbeam.solver.sol144_static import run_aeroelastic_static
from tests.samples import sample_path

BDF_DIR = __import__("pathlib").Path(__file__).parents[1] / "integration" / "bdf"
WING = BDF_DIR / "gaf_table_wing.bdf"


def _quiet(fn, *a, **k):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return fn(*a, **k)


def _steady_only(bulk, machs):
    """The table with no k > 0: the steady blocks alone.

    MSC's card cannot say this (its continuation is required), so it is set in memory.
    """
    bulk.mkaero1s = [Mkaero1(machs=list(machs), ks=[])]


# ---------------------------------------------------------------------------
# G3, G4: HA144A at M 0.9
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def ha144a():
    _cc, bulk = _quiet(parse_bdf, str(sample_path("ha144a_fullspan_sbeam.bdf")))
    bulk.aero = Aero(acsid=0, velocity=None, refc=bulk.aeros.cref, rhoref=1.0,
                     symxz=0, symxy=0)
    _steady_only(bulk, [0.9])
    return bulk, build_grid_index(bulk)


def test_g3_rigid_columns_give_mscs_rigid_derivatives(ha144a):
    """Unit heave (T3) and unit pitch (R2) about the AEROS RCSID origin as the mode set.

    Q_hh[heave, pitch] is the lift per radian of incidence over q: S·C_Zα.
    Q_hh[pitch, pitch] is the pitching moment about that point per radian: S·c·C_Mα.
    The heave column is zero: a steady translation changes no incidence.
    """
    bulk, gi = ha144a
    s_ref, c_ref = bulk.aeros.sref, bulk.aeros.cref
    origin = np.array(bulk.cord2rs[bulk.aeros.rcsid].a, dtype=float)
    phi = build_rigid_vectors_g(bulk, gi, [3, 5], origin)
    gaf = _quiet(build_gaf_set, bulk, gi, phi)
    assert [(b.mach, b.k) for b in gaf.blocks] == [(0.9, 0.0)]
    q = gaf.blocks[0].q_hh
    # ADA370433 Table 3.1.1, "Value for Rigid Airplane"; 0.5 % as in
    # tests/aero/test_ha144a_rigid_derivs.py (the table prints four figures)
    assert q[0, 1].real / s_ref == pytest.approx(5.071, rel=0.005)
    assert q[1, 1].real / (s_ref * c_ref) == pytest.approx(-2.871, rel=0.005)
    assert np.abs(q[:, 0]).max() <= 1e-9 * abs(q[0, 1])
    assert np.all(q.imag == 0.0)


def _material(q_hh, q_gg, phi):
    """Q_hh is far above round-off: a gate on a zero matrix compares noise with noise."""
    floor = 1e-6 * np.abs(q_gg).max() * np.abs(phi).max() ** 2
    assert np.abs(q_hh).max() > floor, (np.abs(q_hh).max(), floor)


def test_g4_driver_equals_the_a_set_product_on_ha144a(ha144a):
    """Φ_gᵀ Q_gg Φ_g (driver) against Φ_aᵀ Q_aa Φ_a (``sol144_static`` line
    ``q_hh = build_gaf(Q_aa, phi_free)``) at M 0.9 on the modes of SOL 103."""
    bulk, gi = ha144a
    bulk.eigrls[900] = Eigrl(sid=900, nd=8, norm="MASS")
    modes = _quiet(run_sol103, bulk, SubcaseControl(subcase_id=1, spc_sid=1, method_sid=900))
    aero = _quiet(build_aero_model, bulk, grid_index=gi, mach=0.9)
    q_gg = build_qaa(aero, aero.require_g_load(), aero.require_g_slope())
    q_aa = reduce_to_aset(bulk, gi, 1).reduce_matrix(q_gg)
    ref = build_gaf(q_aa, modes.phi_free)
    got = _quiet(build_gaf_set, bulk, gi, modes.mode_shapes).blocks[0].q_hh
    _material(ref, q_gg, modes.mode_shapes)
    assert np.abs(got.real - ref).max() <= 1e-12 * np.abs(ref).max()


# ---------------------------------------------------------------------------
# The cantilever wing deck: table order, refusal, one mode set
# ---------------------------------------------------------------------------

@pytest.fixture()
def wing():
    cc, bulk = _quiet(parse_bdf, str(WING))
    return cc, bulk, build_grid_index(bulk)


def test_g4_driver_equals_the_sol144_rom_result(wing):
    """The driver against ``Sol144Result.q_hh`` of the SOL 144 ROM path at M 0.5, on the
    restrained wing (its modes couple bending and torsion, so Q_hh is not zero)."""
    cc, bulk, gi = wing
    sc = cc.subcases[0]
    modes = _quiet(run_sol103, bulk, sc)
    aero = _quiet(build_aero_model, bulk, grid_index=gi, mach=0.5)
    rom = _quiet(run_aeroelastic_static, bulk, sc, aero, q=100.0, use_rom=True,
                 sol103_result=modes)
    _steady_only(bulk, [0.5])
    gaf = _quiet(build_gaf_set, bulk, gi, modes.mode_shapes)
    _material(rom.q_hh, build_qaa(aero, aero.require_g_load(), aero.require_g_slope()),
              modes.mode_shapes)
    assert np.abs(gaf.blocks[0].q_hh.real - rom.q_hh).max() <= 1e-12 * np.abs(rom.q_hh).max()


def test_g4b_block_order_two_cards_sharing_a_mach(wing):
    _cc, bulk, _gi = wing
    assert gaf_table(bulk) == [(0.5, 0.0), (0.5, 0.1), (0.5, 0.3), (0.5, 1.0), (0.5, 0.05),
                               (0.0, 0.0), (0.0, 0.05)]


def test_g4b_csv_rows_and_matrix_columns_follow_that_order(wing, tmp_path):
    """The csv and the QHHL columns for the two cards that share Mach 0.5.  The k > 0
    blocks cannot be computed before #14, so each block is a marker matrix here: what is
    under test is where a block lands, not its value."""
    from sbeam.results.modal_export import write_qhh_csv
    from sbeam.results.results import GafBlock, GafSet
    _cc, bulk, _gi = wing
    table = gaf_table(bulk)
    n = 3
    blocks = [GafBlock(m, k, np.full((n, n), (j + 1) + 1j * k)) for j, (m, k) in
              enumerate(table)]
    gaf = GafSet(refc=bulk.aero.refc, blocks=blocks, corrections={})
    write_qhh_csv(str(tmp_path / "q.csv"), gaf)
    rows = [ln.split(",") for ln in (tmp_path / "q.csv").read_text().splitlines()
            if not ln.startswith("#")][1:]
    assert [(int(r[0]), float(r[1]), float(r[2])) for r in rows] == [
        (1, 0.5, 0.0), (2, 0.5, 0.1), (3, 0.5, 0.3), (4, 0.5, 1.0), (5, 0.5, 0.05),
        (6, 0.0, 0.0), (7, 0.0, 0.05)]
    q = gaf.qhhl()
    assert q.shape == (n, 7 * n)
    for j, (_m, k) in enumerate(table):
        assert np.all(q[:, j * n:(j + 1) * n] == (j + 1) + 1j * k)
        assert (k == 0.0) == bool(np.all(q[:, j * n:(j + 1) * n].imag == 0.0))


#: Frobenius norms of the real and imaginary parts of each block of the wing deck: free
#: of the sign and the order of the modes.  A regression snapshot (D9 of
#: ``dlm_rfa_flutter_gust.md``), not a gate: the values are sbeam's own.
WING_BLOCK_NORMS = [
    (0.5, 0.0, 0.007670292746550901, 0.0),
    (0.5, 0.1, 0.006865607214987264, 0.029788904906081506),
    (0.5, 0.3, 0.009958991891021486, 0.08263624993554668),
    (0.5, 1.0, 0.190143535344149, 0.24882022401053297),
    (0.5, 0.05, 0.00745251855141532, 0.015157092308776172),
    (0.0, 0.0, 0.007274331626485662, 0.0),
    (0.0, 0.05, 0.00707547330133686, 0.014071221465820927),
]


def test_the_deck_as_written_gives_every_block(wing):
    """k > 0 runs since #14: seven blocks, the k = 0 block of each Mach real."""
    cc, bulk, gi = wing
    modes = _quiet(run_sol103, bulk, cc.subcases[0])
    gaf = _quiet(build_gaf_set, bulk, gi, modes.mode_shapes)
    assert [(b.mach, b.k) for b in gaf.blocks] == gaf_table(bulk)
    for blk, (mach, k, re_norm, im_norm) in zip(gaf.blocks, WING_BLOCK_NORMS):
        assert (blk.mach, blk.k) == (mach, k)
        assert blk.q_hh.dtype == np.complex128
        assert np.linalg.norm(blk.q_hh.real) == pytest.approx(re_norm, rel=1e-7)
        assert np.linalg.norm(blk.q_hh.imag) == pytest.approx(im_norm, rel=1e-7, abs=0.0)
        assert (k == 0.0) == bool(np.all(blk.q_hh.imag == 0.0))


def test_qgg_at_is_real_at_k_zero_and_complex_above(wing):
    _cc, bulk, gi = wing
    aero = _quiet(build_aero_model, bulk, grid_index=gi, mach=0.5)
    assert not np.iscomplexobj(qgg_at(aero, 0.0, bulk.aero.refc))
    assert np.iscomplexobj(qgg_at(aero, 0.2, bulk.aero.refc))


def test_g5_one_mode_set_for_every_mach(wing):
    """K_hh, M_hh and Φ are the modal model's before and after the Mach loop, and each
    Q_hh(M) is the matrix of a run with that Mach alone."""
    from sbeam.results.modal_export import build_modal_model
    cc, bulk, gi = wing
    sc = cc.subcases[0]
    modes = _quiet(run_sol103, bulk, sc)
    mm = _quiet(build_modal_model, cc, bulk, sc, modes)
    before = [a.copy() for a in (mm.khh, mm.mhh, mm.phi_g, mm.phia)]
    _steady_only(bulk, [0.0, 0.5, 0.8])
    together = _quiet(build_gaf_set, bulk, gi, mm.phi_g)
    for a, b in zip(before, (mm.khh, mm.mhh, mm.phi_g, mm.phia)):
        assert np.array_equal(a, b)
    assert [(b.mach, b.k) for b in together.blocks] == [(0.0, 0.0), (0.5, 0.0), (0.8, 0.0)]
    for blk in together.blocks:
        _steady_only(bulk, [blk.mach])
        alone = _quiet(build_gaf_set, bulk, gi, before[2]).blocks[0].q_hh
        aero = _quiet(build_aero_model, bulk, grid_index=gi, mach=blk.mach)
        _material(alone, build_qaa(aero, aero.require_g_load(), aero.require_g_slope()),
                  before[2])
        assert np.abs(blk.q_hh - alone).max() <= 1e-12 * np.abs(alone).max()


def test_the_mach_of_a_block_is_the_mach_of_its_matrix(wing):
    """The rigid lift slope from the pitch column of each block rises with Mach, between
    no effect (the slender-wing limit) and 1/β (the two-dimensional Prandtl–Glauert
    rule): ``docs/20_theory/01_aeroelastics_theory.md`` §2.8.  At M 0.8, 1/β = 1.667."""
    _cc, bulk, gi = wing
    n = len(gi)
    heave, pitch = np.zeros(6 * n), np.zeros(6 * n)
    for gid, i in gi.items():
        heave[6 * i + 2] = 1.0
        pitch[6 * i + 4] = 1.0
        pitch[6 * i + 2] = -bulk.grids[gid].x
    _steady_only(bulk, [0.0, 0.8])
    gaf = _quiet(build_gaf_set, bulk, gi, np.column_stack([heave, pitch]))
    cl0, cl8 = (blk.q_hh[0, 1].real / bulk.aeros.sref for blk in gaf.blocks)
    assert 3.0 < cl0 < 2.0 * np.pi                 # a finite wing: below the 2-D slope
    assert 1.05 < cl8 / cl0 < 1.0 / np.sqrt(1.0 - 0.8 ** 2)


def test_qhhl_is_the_blocks_side_by_side(wing):
    cc, bulk, gi = wing
    modes = _quiet(run_sol103, bulk, cc.subcases[0])
    _steady_only(bulk, [0.0, 0.5])
    gaf = _quiet(build_gaf_set, bulk, gi, modes.mode_shapes)
    n = modes.mode_shapes.shape[1]
    q = gaf.qhhl()
    assert q.shape == (n, 2 * n) and q.dtype == np.complex128
    assert np.array_equal(q[:, n:], gaf.blocks[1].q_hh)
    assert gaf.b == pytest.approx(0.5) and gaf.refc == pytest.approx(1.0)


def test_phi_of_the_wrong_size_is_refused(wing):
    _cc, bulk, gi = wing
    _steady_only(bulk, [0.0])
    with pytest.raises(ValueError, match="six per grid"):
        build_gaf_set(bulk, gi, np.zeros((7, 2)))


def test_a_run_of_the_table_warns_of_k_above_the_box_limit(wing):
    """Through the driver, on the deck as written (#143 item 8)."""
    cc, bulk, gi = wing
    modes = _quiet(run_sol103, bulk, cc.subcases[0])
    with pytest.warns(UserWarning, match=r"1 is above REFC/\(4·Δx\) = 0\.5 for CAERO1 200"):
        build_gaf_set(bulk, gi, modes.mode_shapes)


def test_a_strip_body_is_refused_by_the_driver_too(wing):
    """Not only by the precheck: so every correction the f06 block lists is one the
    aerodynamic model applies (#143 item 6)."""
    _cc, bulk, gi = wing
    bulk.pstrips[bulk.caero1s[200].pid] = object()          # type: ignore[assignment]
    try:
        with pytest.raises(ValueError, match="build_gaf_set: CAERO1 200 is a PSTRIP strip"):
            build_gaf_set(bulk, gi, np.zeros((6 * len(gi), 1)))
    finally:
        del bulk.pstrips[bulk.caero1s[200].pid]


def test_k_above_the_box_limit_warns_by_panel(wing):
    """REFC/(4·Δx) = 1/(4·0.5) = 0.5 for the two-box chord; the deck lists k = 1.0."""
    cc, bulk, gi = wing
    from sbeam.solver.gaf import _warn_k_limit
    aero = _quiet(build_aero_model, bulk, grid_index=gi, mach=0.5)
    with pytest.warns(UserWarning, match=r"1 is above REFC/\(4·Δx\) = 0\.5 for CAERO1 200"):
        _warn_k_limit(bulk, aero, bulk.aero.refc)
