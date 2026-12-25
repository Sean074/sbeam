"""`docs/20_theory/03_unsteady_aerodynamics.md` states what the kernel code computes (#146).

Each test recomputes one statement of the page by a route the code does not take:
numerical quadrature for the integrals and for the line integral, the printed steady
kernels, a two-dimensional lattice for the centre of lift.
"""
import warnings

import numpy as np
import pytest
from scipy.integrate import quad

from sbeam.aero import dlm
from tests.aero.test_dlm_kernel import NONPLANAR, _mesh


@pytest.mark.parametrize("u1", [-1.5, -0.2, 0.0, 0.7, 3.0])
@pytest.mark.parametrize("k1", [0.0, 0.3, 2.0])
def test_i1_and_i2_are_the_integrals_of_section_5(u1, k1):
    """Eq. (9): I₁ = ∫ e^{−ik₁u}(1+u²)^{−3/2} du and I₂ the same with −5/2, from u₁ up.
    Laschka's fit holds them to 5e-3."""
    i1, i2 = dlm._integrals(np.array([u1]), np.array([k1]))
    for power, got in ((1.5, i1[0]), (2.5, i2[0])):
        def f(t, power=power):
            return (1.0 + t * t) ** -power
        if k1 == 0.0:
            ref = quad(f, u1, np.inf)[0] + 0.0j
        else:
            ref = (quad(f, u1, 80.0, weight="cos", wvar=k1, limit=400)[0]
                   - 1j * quad(f, u1, 80.0, weight="sin", wvar=k1, limit=400)[0])
        assert abs(got - ref) < 5e-3


def test_laschka_fit_error():
    """§5: the eleven-term fit is within 1.4e-3 of 1 − u/√(1+u²) for u ≥ 0."""
    u = np.linspace(0.0, 40.0, 40001)
    fit = sum(a * np.exp(-n * dlm._LASCHKA_C * u) for n, a in enumerate(dlm._LASCHKA_A, 1))
    err = np.abs(fit - (1.0 - u / np.sqrt(1.0 + u * u))).max()
    assert 1.0e-3 < err < 1.4e-3


def _pair_geometry(boxes):
    """x̄, ȳ, z̄, e, tan Λ, γ_s − γ_r and Δx of §3, formed here from the box corners."""
    n = len(boxes)
    out = {}
    for s in range(n):
        line = boxes[s].bound_b - boxes[s].bound_a
        if np.dot(np.cross([1.0, 0.0, 0.0], line), boxes[s].normal) < 0.0:
            line = -line
        e = 0.5 * np.hypot(line[1], line[2])
        cg, sg = line[1] / (2 * e), line[2] / (2 * e)
        for r in range(n):
            lr = boxes[r].bound_b - boxes[r].bound_a
            if np.dot(np.cross([1.0, 0.0, 0.0], lr), boxes[r].normal) < 0.0:
                lr = -lr
            d = boxes[r].colloc - boxes[s].force_point
            out[r, s] = (d[0], d[1] * cg + d[2] * sg, d[2] * cg - d[1] * sg, e,
                         line[0] / (2 * e), np.arctan2(sg, cg) - np.arctan2(lr[2], lr[1]),
                         dlm.box_chords(boxes)[s])
    return out


def test_matrix_element_is_the_line_integral_of_the_two_parabolas():
    """Eq. (11) to (13): D_rs = Δx/(8π) ∫ [(A₁η²+B₁η+C₁)/r² + (A₂η²+B₂η+C₂)/r⁴] dη with
    r² = (ȳ−η)² + z̄², integrated here numerically wherever the integrand is regular
    (every pair but a control point in the plane and within the width of the sender)."""
    boxes = _mesh(NONPLANAR)
    mach, k_len = 0.5, 0.8
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d = dlm.kernel_matrix(boxes, mach, k_len)
    scale = np.abs(d).max()
    checked = off_plane = 0
    for (r, s), (x, yb, zb, e, tan, gsr, dx) in _pair_geometry(boxes).items():
        if abs(zb) / e <= 0.001 and abs(yb) < 1.001 * e:
            continue
        arr = [np.array([[v]]) for v in (x, yb, zb, gsr, tan)]
        p = [dlm._numerators(*arr, eta, k_len, mach, False) for eta in (-e, 0.0, e)]
        coef = []
        for i in (0, 1):
            m, c, q = (complex(p[j][i][0, 0]) for j in (0, 1, 2))
            coef.append(((m - 2 * c + q) / (2 * e * e), (q - m) / (2 * e), c))

        def f(eta):
            r2 = (yb - eta) ** 2 + zb ** 2
            (a1, b1, c1), (a2, b2, c2) = coef
            return (a1 * eta * eta + b1 * eta + c1) / r2 + (a2 * eta * eta + b2 * eta + c2) / r2 ** 2
        ref = dx / (8 * np.pi) * (quad(lambda t: f(t).real, -e, e, limit=200)[0]
                                  + 1j * quad(lambda t: f(t).imag, -e, e, limit=200)[0])
        assert abs(d[r, s] - ref) < 2e-6 * scale, (r, s)
        checked += 1
        off_plane += abs(zb) / e > 0.001
    assert checked > 100 and off_plane > 50


@pytest.mark.parametrize("mach", [0.0, 0.6])
def test_steady_kernels_are_the_printed_limits(mach):
    """Eq. (8): at k = 0, K₁ = −1 − x₀/R and K₂ = 2 + (x₀/R)(2 + β²r₁²/R²)."""
    x, yb, zb = np.array([[0.7]]), np.array([[0.4]]), np.array([[0.3]])
    zero = np.zeros((1, 1))
    p1, p2 = dlm._numerators(x, yb, zb, zero, zero, 0.0, 0.0, mach, False)
    r1sq = 0.4 ** 2 + 0.3 ** 2
    big_r = np.sqrt(0.7 ** 2 + (1 - mach ** 2) * r1sq)
    k1 = -1.0 - 0.7 / big_r
    k2 = 2.0 + 0.7 / big_r * (2.0 + (1 - mach ** 2) * r1sq / big_r ** 2)
    # the numerators are −K₁T₁ and −K₂T₂r₁² with T₁ = 1, T₂r₁² = z̄² for parallel boxes
    assert p1[0, 0] == pytest.approx(-k1, abs=2e-3)
    assert p2[0, 0] == pytest.approx(-k2 * 0.3 ** 2, abs=2e-3)


@pytest.mark.parametrize("m", [1, 2, 4, 8])
def test_centre_of_lift_of_a_flat_plate_with_m_boxes(m):
    """§13: in two dimensions, a vortex at the ¼-chord and a control point at the
    ¾-chord of each of m equal boxes give the lift 2πα and its centre at c/4 exactly;
    the same forces placed at the box mid-chords have their centre at c/4 + c/(4m)."""
    dx = 1.0 / m
    xv = (np.arange(m) + 0.25) * dx
    xc = (np.arange(m) + 0.75) * dx
    gamma = np.linalg.solve(1.0 / (2 * np.pi * (xc[:, None] - xv[None, :])), np.ones(m))
    assert 2.0 * gamma.sum() == pytest.approx(2 * np.pi, rel=1e-12)          # C_L / α
    assert (gamma @ xv) / gamma.sum() == pytest.approx(0.25, abs=1e-12)
    mid = (np.arange(m) + 0.5) * dx
    assert (gamma @ mid) / gamma.sum() == pytest.approx(0.25 + 0.25 / m, abs=1e-12)


def test_box_chord_limit_is_twelve_boxes_a_wavelength():
    """§12: Δx < 0.08 V/f ([MSC-AAUG-2021-3] p. 107) is k < 0.08π c/Δx, which the
    program rounds to REFC/(4Δx)."""
    assert 0.08 * np.pi == pytest.approx(0.25, rel=0.01)
    assert 1.0 / 0.08 == pytest.approx(12.5)


@pytest.mark.parametrize("mach", [0.0, 0.5, 0.8])
@pytest.mark.parametrize("gsr", [0.0, 0.6])
def test_the_kernel_numerators_are_equations_4_to_7(mach, gsr):
    """Eq. (4) to (7) as the page prints them, with I₁ and I₂ by quadrature, against the
    numerators the code forms: P₁ = −K₁T₁e^{−iωx₀/U}, P₂ = −K₂T₂r₁²e^{−iωx₀/U}."""
    x, yb, zb, tan, eta, k_len = 0.9, 0.5, 0.35, 0.3, 0.2, 1.3
    arr = [np.array([[v]]) for v in (x, yb, zb, gsr, tan)]
    p1, p2 = dlm._numerators(*arr, eta, k_len, mach, False)
    x0, y0 = x - eta * tan, yb - eta
    r1 = np.hypot(y0, zb)
    beta2 = 1.0 - mach ** 2
    big_r = np.sqrt(x0 ** 2 + beta2 * r1 ** 2)
    u1, k1 = (mach * big_r - x0) / (beta2 * r1), k_len * r1

    def integral(power):
        def f(t):
            return (1.0 + t * t) ** -power
        return (quad(f, u1, 80.0, weight="cos", wvar=k1, limit=400)[0]
                - 1j * quad(f, u1, 80.0, weight="sin", wvar=k1, limit=400)[0])
    ex, root, mr = np.exp(-1j * k1 * u1), np.sqrt(1.0 + u1 * u1), mach * r1 / big_r
    k_1 = -integral(1.5) - mr * ex / root
    k_2 = (3.0 * integral(2.5) + 1j * k1 * mr ** 2 * ex / root
           + mr * ((1.0 + u1 * u1) * beta2 * r1 ** 2 / big_r ** 2 + 2.0 + mr * u1)
           * ex / root ** 3)
    t1 = np.cos(gsr)
    t2 = zb * (zb * np.cos(gsr) + y0 * np.sin(gsr)) / r1 ** 2
    phase = np.exp(-1j * k_len * x0)
    assert p1[0, 0] == pytest.approx(-k_1 * t1 * phase, abs=6e-3)
    assert p2[0, 0] == pytest.approx(-k_2 * t2 * r1 ** 2 * phase, abs=6e-3)
