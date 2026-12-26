"""Gust column of the doublet lattice (#16, design note ``dynamic_gust_sol146.md`` G1).

A section in a sinusoidal gust has Sears' lift.  [NASA-CR-172232] Table I p. 27 prints
Sears' in-phase and out-of-phase parts over the steady value 2π·(w_g/V), at M = 0, taken
from Kemp (1952).  The table's phase reference is the mid-chord: with Theodorsen's C(k)
([NACA-R-496] Eq. (32)) the same numbers are  S(k) = C(k)[J₀(k) − iJ₁(k)] + iJ₁(k),
which the first test checks before the lattice is compared with either.
"""
import numpy as np
import pytest
from scipy.special import hankel2, jv

from types import SimpleNamespace

from sbeam.aero import dlm
from sbeam.aero.unsteady import gust_incidence
from tests.aero.test_dlm_kernel import _mesh, _steady_cp_matrix

#: [NASA-CR-172232] Table I p. 27, columns "Sears": k, C_lr/C_l0, C_li/C_l0
SEARS_TABLE = [
    (0.02, 0.963, -0.075), (0.04, 0.924, -0.114), (0.06, 0.887, -0.139),
    (0.08, 0.852, -0.154), (0.10, 0.821, -0.164), (0.20, 0.702, -0.160),
    (0.40, 0.568, -0.085), (0.60, 0.488, -0.005), (1.00, 0.369, 0.126),
    (2.00, 0.082, 0.268),
]


def sears(k: float) -> complex:
    """Sears' function about the mid-chord, e^{+iωt}; k on the semichord."""
    c_k = hankel2(1, k) / (hankel2(1, k) + 1j * hankel2(0, k))
    return complex(c_k * (jv(0, k) - 1j * jv(1, k)) + 1j * jv(1, k))


@pytest.mark.parametrize("k, re, im", SEARS_TABLE)
def test_closed_form_is_the_printed_table(k, re, im):
    """The table is printed to three decimals; at k = 0.08 it reads 0.852 where the
    closed form gives 0.8526 (and the report's own method, in the next column, 0.85266)."""
    assert sears(k).real == pytest.approx(re, abs=1.0e-3)
    assert sears(k).imag == pytest.approx(im, abs=1.0e-3)


@pytest.fixture(scope="module")
def strip_wing():
    """Aspect ratio 20, chord 1: 8 boxes on the chord, 81 strips (box aspect ratio 2)."""
    boxes = _mesh(["CAERO1,1000,1,0,81,8,,,1", "+,0.,-10.,0.,1.,0.,10.,0.,1."])
    return boxes, _steady_cp_matrix(boxes, 0.0)


@pytest.mark.parametrize("k, re, im", [r for r in SEARS_TABLE if r[0] in (0.1, 0.4, 1.0, 2.0)])
def test_g1_mid_span_section_lift_is_sears(strip_wing, k, re, im):
    """G1: the gust downwash of [MSC-AAUG-2021-3] Eq. 2-184 p. 83, referred to the
    mid-chord, through the kernel; lift over 2π per unit gust angle.

    The note's tolerance is 5 % of the steady lift.  Measured: 0.018, 0.009, 0.013 and
    0.024 at the four k.  At k = 0.1 the gust wavelength is 31 chords on a span of 20,
    so the flow at mid-span is not yet two-dimensional; at k = 2 it is the eight boxes
    on the chord.  Asserted at 3 %.
    """
    boxes, a0 = strip_wing
    chord, b = 1.0, 0.5
    k_len = k / b
    a = a0 + dlm.kernel_matrix(boxes, 0.0, k_len, remove_steady=True)
    mid = [i for i, bx in enumerate(boxes) if bx.i_span == 40]
    dx = dlm.box_chords(boxes)
    xc = np.array([bx.colloc[0] for bx in boxes])
    # the production gust column, reference point at mid-chord (ω/V = k/b)
    incidence = gust_incidence(SimpleNamespace(boxes=boxes), k_len,
                               np.array([0.0, 0.0, 1.0]), chord / 2.0)
    assert np.allclose(incidence, np.exp(-1j * k_len * (xc - chord / 2.0)))
    cp = np.linalg.solve(a, -incidence)             # ΔCp = A⁻¹·D_jk·incidence, D_jk = −I
    ratio = (cp[mid] * dx[mid]).sum() / chord / (2.0 * np.pi)
    assert ratio.real == pytest.approx(re, abs=0.03)
    assert ratio.imag == pytest.approx(im, abs=0.03)
    assert abs(ratio - sears(k)) < 0.03
