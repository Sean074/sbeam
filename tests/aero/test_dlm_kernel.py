"""Doublet-lattice kernel (#14): gates G1, G2 and G4 of ``docs/25_notes/dlm_rfa_flutter_gust.md``.

G2  Blair's printed benchmark ([WL-TR-92-3028] p. 103 for the case, p. 140 for the
    output): rectangular wing of aspect ratio 2, 3 × 3 boxes on each half, M = 0.5,
    ωb/U = 1 with b = 6 the semichord, plunge w/U = −i.  ``kernel_matrix`` alone: Blair's
    program has no vortex lattice in it.
G4  The two-dimensional limit against Theodorsen's lift ([NACA-R-496]; Eq. (31), (32) of
    ``docs/20_theory/01_aeroelastics_theory.md``), with the steady vortex lattice in.
G1  The increment over the steady flow is zero at k = 0.
"""
import warnings

import numpy as np
import pytest
from scipy.special import hankel2

from sbeam.aero import dlm, vlm
from sbeam.aero.panel import mesh_caero1
from sbeam.parser.bdf_reader import _read_cards


def _mesh(cards):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        bulk = _read_cards(["PAERO1,1"] + cards)
        boxes = []
        for eid in sorted(bulk.caero1s):
            boxes += mesh_caero1(bulk.caero1s[eid], bulk.paero1s[1], bulk.aefacts,
                                 bulk.cord2rs, start_k=len(boxes))
    return boxes


def _steady_cp_matrix(boxes, mach):
    """The vortex-lattice matrix in ΔCp units: w = A₀·ΔCp (``aero/unsteady.py``)."""
    beta = np.sqrt(1.0 - mach ** 2)
    return beta * vlm.build_ajj(vlm.prandtl_glauert_boxes(boxes, mach)) \
        * (dlm.box_chords(boxes) / 2.0)[np.newaxis, :]


BLAIR = ["CAERO1,100,1,0,3,3,,,1", "+,0.,0.,0.,12.,0.,12.,0.,12.",
         "CAERO1,200,1,0,3,3,,,1", "+,0.,-12.,0.,12.,0.,0.,0.,12."]
#: ΔCp of the nine boxes, strip by strip from the root, leading edge first
#: ([WL-TR-92-3028] p. 140).  The page is a scan; box 1 reads "-3.0862" in its text
#: layer and is -3.8862 on the page: with it the nine values give the printed C_L.
BLAIR_CP = [-0.54900 + 6.2682j, -3.8862 + 2.4495j, -3.8736 + 1.1745j,
            -0.59144 + 5.8092j, -3.6405 + 2.1530j, -3.6234 + 1.0281j,
            -0.58286 + 4.5474j, -2.8983 + 1.4663j, -2.8893 + 0.71186j]
BLAIR_CL = -2.5038 + 2.8453j          # magnitude 3.7901, phase 131.3471°


def test_g2_printed_values_are_consistent():
    """Rule 7: the printed table is checked against the page's own invariants first."""
    assert np.mean(BLAIR_CP) == pytest.approx(BLAIR_CL, rel=2e-5)
    assert abs(BLAIR_CL) == pytest.approx(3.7901, rel=2e-5)
    assert np.degrees(np.angle(BLAIR_CL)) == pytest.approx(131.3471, abs=2e-3)


def test_g2_blair_benchmark():
    boxes = _mesh(BLAIR)
    d = dlm.kernel_matrix(boxes, 0.5, 1.0 / 6.0)
    cp = np.linalg.solve(d, np.full(18, -1.0j))
    area = np.array([b.area for b in boxes])
    assert (cp * area).sum() / area.sum() == pytest.approx(BLAIR_CL, rel=1e-3)
    for got, printed in zip(cp[:9], BLAIR_CP):
        assert got == pytest.approx(printed, rel=1e-3)
    assert cp[9:].reshape(3, 3)[::-1].ravel() == pytest.approx(cp[:9], rel=1e-10)  # port = starboard


NONPLANAR = ["CAERO1,100,1,0,5,3,,,1", "+,0.,0.,0.,3.,1.,6.,0.,2.",
             "CAERO1,200,1,0,5,3,,,1", "+,1.,-6.,0.,2.,0.,0.,0.,3.",
             "CAERO1,300,1,0,3,2,,,1", "+,9.,0.,.7,1.5,9.5,2.5,.7,1.",
             "CAERO1,400,1,0,3,2,,,1", "+,9.5,-2.5,.7,1.,9.,0.,.7,1.5",
             "CAERO1,500,1,0,3,2,,,1", "+,8.5,0.,.7,2.,9.5,0.,3.,1.2"]


@pytest.mark.parametrize("mach", [0.0, 0.5, 0.8])
def test_g1_increment_is_zero_at_k_zero(mach):
    boxes = _mesh(NONPLANAR)
    assert np.all(dlm.kernel_matrix(boxes, mach, 0.0, remove_steady=True) == 0.0)
    # and it is the difference of the two matrices it stands for
    full = dlm.kernel_matrix(boxes, mach, 0.7) - dlm.kernel_matrix(boxes, mach, 0.0)
    inc = dlm.kernel_matrix(boxes, mach, 0.7, remove_steady=True)
    assert np.abs(full - inc).max() <= 1e-12 * np.abs(inc).max()


def test_increment_vanishes_smoothly_as_k_goes_to_zero():
    boxes = _mesh(NONPLANAR)
    scale = np.abs(dlm.kernel_matrix(boxes, 0.5, 0.0)).max()
    small = np.abs(dlm.kernel_matrix(boxes, 0.5, 1e-6, remove_steady=True)).max()
    assert 0.0 < small < 1e-4 * scale


@pytest.mark.parametrize("mach", [0.0, 0.6])
def test_steady_doublet_line_has_the_sign_and_size_of_the_vortex_lattice(mach):
    """The convention of ``w = D·ΔCp`` is the steady chain's, block by block: wing on
    wing, fin on wing, wing on fin.  The doublet line with a parabola is not the horseshoe
    vortex, so the two agree to the quadrature error, not to round-off."""
    boxes = _mesh(NONPLANAR)
    d0 = dlm.kernel_matrix(boxes, mach, 0.0)
    assert np.all(d0.imag == 0.0)
    a0 = _steady_cp_matrix(boxes, mach)
    wing = [i for i, b in enumerate(boxes) if b.caero_eid == 100]
    fin = [i for i, b in enumerate(boxes) if b.caero_eid == 500]
    for rows, cols, tol in ((wing, wing, 0.15), (fin, fin, 0.15), (fin, wing, 0.02),
                            (wing, fin, 0.02)):
        ref = a0[np.ix_(rows, cols)]
        assert np.abs(d0.real[np.ix_(rows, cols)] - ref).max() <= tol * np.abs(ref).max()


def test_a_panel_drawn_tip_to_root_gives_the_same_matrix():
    """P1 at the tip and P4 at the root: the same surface, the same normal, so the same
    matrix once the boxes are matched by position."""
    fwd = _mesh(["CAERO1,100,1,0,4,3,,,1", "+,0.,0.,0.,3.,1.,6.,0.,2."])
    rev = _mesh(["CAERO1,100,1,0,4,3,,,1", "+,1.,6.,0.,2.,0.,0.,0.,3."])
    assert np.allclose([b.normal for b in rev], [b.normal for b in fwd])
    order = [int(np.argmin([np.linalg.norm(r.colloc - f.colloc) for r in rev])) for f in fwd]
    assert sorted(order) == list(range(len(fwd)))
    a = dlm.kernel_matrix(fwd, 0.5, 0.8)
    b = dlm.kernel_matrix(rev, 0.5, 0.8)[np.ix_(order, order)]
    assert np.abs(a - b).max() <= 1e-10 * np.abs(a).max()


def test_the_direction_of_the_bound_line_does_not_matter():
    """The kernel orients each doublet line from the box normal, not from the order of
    its two ends: with the ends of every other box exchanged the matrix is the same.
    (The mesher never writes a line the other way round, so this is the only test of
    that branch; review of #14.)"""
    import copy
    boxes = _mesh(NONPLANAR)
    swapped = [copy.copy(b) for b in boxes]
    for b in swapped[::2]:
        b.bound_a, b.bound_b = b.bound_b, b.bound_a
    a = dlm.kernel_matrix(boxes, 0.5, 0.8)
    assert np.abs(dlm.kernel_matrix(swapped, 0.5, 0.8) - a).max() <= 1e-13 * np.abs(a).max()


def test_refusals():
    boxes = _mesh(BLAIR)
    with pytest.raises(ValueError, match="Mach 1.0 is outside"):
        dlm.kernel_matrix(boxes, 1.0, 0.1)
    with pytest.raises(ValueError, match="is negative"):
        dlm.kernel_matrix(boxes, 0.5, -0.1)
    assert dlm.kernel_matrix([], 0.5, 0.1).shape == (0, 0)


def test_control_point_on_another_panels_edge_line_is_refused():
    """A tail of two strips behind a wing of one: the wing's strip centre is on the line
    of the tail's middle edge, where the integral does not exist."""
    boxes = _mesh(["CAERO1,100,1,0,1,2,,,1", "+,0.,0.,0.,1.,0.,4.,0.,1.",
                   "CAERO1,200,1,0,2,2,,,1", "+,-3.,0.,0.,1.,-3.,4.,0.,1."])
    with pytest.raises(ValueError, match=r"control point of CAERO1 100 strip 1 lies on the "
                                         r"edge line of CAERO1 200"):
        dlm.kernel_matrix(boxes, 0.0, 0.5)


def _wing_and_tail(y0, y1):
    """A wing of four strips over y = 0..4 (edges at 1, 2, 3) and a tail of three."""
    return _mesh(["CAERO1,100,1,0,4,2,,,1", "+,0.,0.,0.,1.,0.,4.,0.,1.",
                  "CAERO1,200,1,0,3,2,,,1", f"+,5.,{y0},0.,1.,5.,{y1},0.,1."])


@pytest.mark.parametrize("y0, y1", [(1.7, 2.3), (0.1, 1.9), (0.7, 1.3),
                                    (1.7 + 1e-12, 2.3 + 1e-12)])
def test_edge_line_met_only_to_round_off_is_refused(y0, y1):
    """The tail's middle strip centre is y = 1 or 2 to round-off, not exactly: the
    integral is finite in floating point and of order 1e11 to 1e15 (review of #14).
    The refusal is geometric, so it does not depend on the arithmetic overflowing."""
    with pytest.raises(ValueError, match="lies on the edge line of CAERO1 100"):
        dlm.kernel_matrix(_wing_and_tail(y0, y1), 0.5, 0.2)


def test_control_point_near_an_edge_line_warns():
    """0.6 % of a tail half-width from the line: the matrix exists and is sensitive."""
    with pytest.warns(UserWarning, match="within 5 % of a strip half-width of the edge"):
        d = dlm.kernel_matrix(_wing_and_tail(0.501, 1.501), 0.5, 0.2)
    assert np.all(np.isfinite(d))


@pytest.mark.parametrize("cards", [
    # aligned wing and tail
    ["CAERO1,100,1,0,4,2,,,1", "+,0.,0.,0.,1.,0.,4.,0.,1.",
     "CAERO1,200,1,0,3,2,,,1", "+,5.,0.,0.,1.,5.,3.,0.,1."],
    # a tail clear of every wing edge
    ["CAERO1,100,1,0,4,2,,,1", "+,0.,0.,0.,1.,0.,4.,0.,1.",
     "CAERO1,200,1,0,3,2,,,1", "+,5.,.8,0.,1.,5.,1.6,0.,1."],
    # two panels sharing a side edge, and a flap behind the first
    ["CAERO1,100,1,0,2,2,,,1", "+,0.,0.,0.,1.,0.,2.,0.,1.",
     "CAERO1,200,1,0,2,2,,,1", "+,0.,2.,0.,1.,0.,4.,0.,1.",
     "CAERO1,300,1,0,2,1,,,1", "+,1.,0.,0.,.3,1.,2.,0.,.3"],
    # a fin on the centre line of a wing split at y = 0
    ["CAERO1,100,1,0,2,2,,,1", "+,0.,0.,0.,1.,0.,2.,0.,1.",
     "CAERO1,200,1,0,2,2,,,1", "+,0.,-2.,0.,1.,0.,0.,0.,1.",
     "CAERO1,300,1,0,2,2,,,1", "+,4.,0.,0.,1.,4.,0.,1.5,1."],
])
def test_legal_meshes_neither_refuse_nor_warn(cards):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert np.all(np.isfinite(dlm.kernel_matrix(_mesh(cards), 0.5, 0.2)))


# ---------------------------------------------------------------------------
# G4: Theodorsen
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def strip_wing():
    """Aspect ratio 20, chord 1: 8 boxes on the chord, 81 strips (box aspect ratio 2)."""
    boxes = _mesh(["CAERO1,1000,1,0,81,8,,,1", "+,0.,-10.,0.,1.,0.,10.,0.,1."])
    return boxes, _steady_cp_matrix(boxes, 0.0)


@pytest.mark.parametrize("k", [0.1, 0.3, 1.0])
def test_g4_mid_span_section_lift_is_theodorsens(strip_wing, k):
    """Plunge and pitch about the ¼-chord, M = 0.  With z up and b the semichord,
    Eq. (31) gives  c_l/(z/b) = πk² − 2πik·C(k)  and, for a = −½,
    c_l/α = π(ik − k²/2) + 2π·C(k)(1 + ik).

    What is left is the finite span (about 1° of phase at k = 0.1) and the eight boxes on
    the chord; with four boxes the pitch case at k = 1 is 3 % and 2.4° out.
    """
    boxes, a0 = strip_wing
    chord, b = 1.0, 0.5
    k_len = k / b
    a = a0 + dlm.kernel_matrix(boxes, 0.0, k_len, remove_steady=True)
    mid = [i for i, bx in enumerate(boxes) if bx.i_span == 40]
    dx = dlm.box_chords(boxes)
    xc = np.array([bx.colloc[0] for bx in boxes])
    c_k = hankel2(1, k) / (hankel2(1, k) + 1j * hankel2(0, k))                 # Eq. (32)

    def section_lift(incidence):
        # the steady chain: ΔCp = A⁻¹·D_jk·incidence, with D_jk = −I (integration.build_djk)
        cp = np.linalg.solve(a, -incidence)
        return (cp[mid] * dx[mid]).sum() / chord

    # a box rising at ż sees its incidence reduced by ż/U: incidence = α − i(ω/U)·z
    plunge = section_lift(-1j * k_len * b * np.ones(len(boxes)))
    pitch = section_lift(1.0 - 1j * k_len * -(xc - chord / 4.0))
    for got, exact in ((plunge, np.pi * k * k - 2j * np.pi * k * c_k),
                       (pitch, np.pi * (1j * k - 0.5 * k * k) + 2.0 * np.pi * c_k * (1 + 1j * k))):
        assert abs(got) == pytest.approx(abs(exact), rel=0.03)
        assert abs(np.degrees(np.angle(got / exact))) < 2.0
