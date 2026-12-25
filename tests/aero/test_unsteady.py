"""Unsteady Q_gg(M, k) on the structure (#14): gates G6 and G7 of
``docs/25_notes/dlm_rfa_flutter_gust.md``, and the k → 0 limit."""
import warnings
from pathlib import Path

import numpy as np
import pytest

from sbeam.aero.aero_model import build_aero_model
from sbeam.aero.coupling import build_qaa
from sbeam.aero.unsteady import (
    build_qgg_unsteady, control_point_displacement, corrected_inverse,
)
from sbeam.assembly.load_vector import build_grid_index
from sbeam.assembly.rigid_body import build_rigid_vectors_g
from sbeam.parser.bdf_reader import parse_bdf
from tests.samples import sample_path

WING = Path(__file__).parents[1] / "integration" / "bdf" / "gaf_table_wing.bdf"


def _model(path, mach, extra=()):
    text = Path(path).read_text()
    if extra:
        text = text.replace("ENDDATA", "\n".join(extra) + "\nENDDATA")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            deck = Path(tmp) / "d.bdf"
            deck.write_text(text)
            _cc, bulk = parse_bdf(str(deck))
        gi = build_grid_index(bulk)
        return bulk, gi, build_aero_model(bulk, grid_index=gi, mach=mach)


def test_g7_control_point_displacement_of_rigid_motion():
    """HA144A (swept wing and canard): for each of the six rigid motions about a point,
    ``H·u`` is the displacement of every ¾-chord control point along its box normal."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _cc, bulk = parse_bdf(str(sample_path("ha144a_fullspan_sbeam.bdf")))
        gi = build_grid_index(bulk)
        aero = build_aero_model(bulk, grid_index=gi, mach=0.9)
    origin = np.array([15.0, 0.0, 0.0])
    rigid = build_rigid_vectors_g(bulk, gi, [1, 2, 3, 4, 5, 6], origin)
    h = control_point_displacement(aero) @ rigid
    splined = np.abs(aero.require_g_slope()).sum(axis=1) > 0.0
    assert splined.sum() >= 0.9 * len(aero.boxes)
    for j in range(6):
        t, theta = np.zeros(3), np.zeros(3)
        (t if j < 3 else theta)[j % 3] = 1.0
        exact = np.array([(t + np.cross(theta, b.colloc - origin)) @ b.normal
                          for b in aero.boxes])
        scale = max(np.abs(exact).max(), 1.0)
        assert np.abs(h[splined, j] - exact[splined]).max() <= 1e-12 * scale, j
    assert np.all(h[~splined] == 0.0)


@pytest.mark.parametrize("deck", [str(sample_path("ha144a_fullspan_sbeam.bdf")),
                                  str(WING.with_name("v29_bah_plane_qhh.bdf"))])
def test_control_point_displacement_is_the_spline_at_the_control_point(deck):
    """For any structural motion, not only a rigid one (#144): ``H`` equals the
    displacement operator of a spline build whose load points are moved to the ¾-chord
    control points.  HA144A's spline axes are swept 30°, so a chord is not a rigid
    streamwise line there and the ¼-chord value less slope × distance is not exact."""
    import copy
    from sbeam.aero.spline import build_spline_operators
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _cc, bulk = parse_bdf(deck)
        gi = build_grid_index(bulk)
        aero = build_aero_model(bulk, grid_index=gi, mach=0.2)
        moved = [copy.copy(b) for b in aero.boxes]
        for b in moved:
            b.force_point = np.array(b.colloc, dtype=float)
        ops = build_spline_operators(bulk, moved, gi)
    assert ops is not None
    n = len(moved)
    normal = np.array([b.normal for b in moved])
    exact = np.einsum("bc,bcg->bg", normal, ops.g_disp.reshape(n, 3, -1))
    h = control_point_displacement(aero)
    assert np.abs(exact).max() > 0.5
    assert np.abs(h - exact).max() <= 1e-12 * np.abs(exact).max()


def test_k_to_zero_is_the_steady_matrix():
    bulk, _gi, aero = _model(WING, 0.5)
    steady = build_qaa(aero, aero.require_g_load(), aero.require_g_slope())
    near = build_qgg_unsteady(aero, 1e-7, bulk.aero.refc)
    scale = np.abs(steady).max()
    assert np.abs(near.real - steady).max() <= 1e-6 * scale
    # the imaginary part is first order in k: the damping of the plunge velocity
    assert 0.0 < np.abs(near.imag).max() <= 1e-5 * scale
    assert np.abs(corrected_inverse(aero, 1e-9, bulk.aero.refc) - aero.ajj_inv_corr).max() \
        <= 1e-7 * np.abs(aero.ajj_inv_corr).max()


def test_plunge_damping_has_the_sign_of_a_stable_wing():
    """A wing rising at ż loses incidence ż/U: the force on a heave motion is against the
    velocity, so Im Q[heave, heave] < 0 for e^{+iωt}; and to first order in k it is
    −k_len × (lift per unit incidence), the steady pitch column's lift."""
    bulk, gi, aero = _model(WING, 0.0)
    n = len(gi)
    heave, pitch = np.zeros(6 * n), np.zeros(6 * n)
    for gid, i in gi.items():
        heave[6 * i + 2] = 1.0
        pitch[6 * i + 4] = 1.0
        pitch[6 * i + 2] = -bulk.grids[gid].x
    steady = build_qaa(aero, aero.require_g_load(), aero.require_g_slope())
    lift_per_rad = heave @ steady @ pitch
    k = 1e-3
    q = build_qgg_unsteady(aero, k, bulk.aero.refc)
    damping = (heave @ q @ heave).imag
    assert lift_per_rad > 0.0 and damping < 0.0
    assert damping == pytest.approx(-(2.0 * k / bulk.aero.refc) * lift_per_rad, rel=1e-3)


@pytest.mark.parametrize("k", [0.05, 0.8])
def test_g6_a_wkk_of_two_doubles_the_matrix_at_every_k(k):
    bulk, _gi, plain = _model(WING, 0.5)
    _b, _g, doubled = _model(WING, 0.5, extra=["WKK, 7, 200, 2., 2., 2., 2., 2., 2.",
                                               "+, 2., 2."])
    q1 = build_qgg_unsteady(plain, k, bulk.aero.refc)
    q2 = build_qgg_unsteady(doubled, k, bulk.aero.refc)
    assert np.abs(q1.imag).max() > 1e-3 * np.abs(q1.real).max()
    assert np.abs(q2 - 2.0 * q1).max() <= 1e-12 * np.abs(q1).max()


def test_refusals():
    bulk, _gi, aero = _model(WING, 0.5)
    with pytest.raises(ValueError, match="k = 0.0 must be > 0"):
        build_qgg_unsteady(aero, 0.0, bulk.aero.refc)
    with pytest.raises(ValueError, match="REFC = 0.0 must be > 0"):
        build_qgg_unsteady(aero, 0.1, 0.0)
    aero.boxes[0].is_strip = True
    with pytest.raises(ValueError, match="CAERO1 200 is a PSTRIP strip body"):
        build_qgg_unsteady(aero, 0.1, bulk.aero.refc)
