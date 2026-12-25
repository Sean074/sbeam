# Unsteady aerodynamics: the doublet-lattice matrix and Q(M, k)

This page derives the aerodynamic matrix of a lifting surface in harmonic motion, as
`sbeam/aero/dlm.py` and `sbeam/aero/unsteady.py` compute it, and follows it to the
generalized aerodynamic forces $Q_{hh}(M,k)$ that the GAF export writes
(`10_standard/10_export_schemas.md` §7). It extends the steady chain of
`01_aeroelastics_theory.md` §2 to §4 and keeps its symbols. Sources are cited by key
(`00_sources.md`). Each statement about the code names the test that holds it (§14).

**What is modelled.** Thin lifting surfaces (`CAERO1` boxes) in subsonic flow,
$0 \le M < 1$, oscillating harmonically with small amplitude about a mean position.
Surfaces may lie in different planes (a fin, a tail above the wing) and interfere with one
another. The model is full span: there is no symmetry plane.

**What is not.** Bodies (a `PSTRIP` strip body has no unsteady aerodynamics and is
refused), thickness, viscous effects, transonic and supersonic flow, the downwash of a
gust, and control-surface rotations as columns of $Q$. The matrix is for motion of the
structure only. sbeam does not solve the flutter equation (§11).

## 1. Symbols and conventions

| Symbol | Meaning |
|---|---|
| $U$, $M$, $\beta^2 = 1 - M^2$ | Freestream speed, Mach number |
| $\omega$ | Circular frequency of the motion; time factor $e^{+i\omega t}$ |
| $k = \omega\,c_{ref}/(2U)$ | Reduced frequency, $c_{ref}$ = `AERO` REFC ([MSC-QRG-2024-1] p. 1118). The kernel takes $\omega/U = 2k/c_{ref}$ |
| $\Delta C_p$ | Lifting pressure of a box over $q = \tfrac12\rho U^2$, positive for a force along the box normal |
| $w$ | Normalwash: velocity along the box normal over $U$ |
| $D$ | Doublet-line normalwash matrix, $w = D\,\Delta C_p$ (§3 to §6) |
| $A_0$, $A$ | Steady vortex-lattice matrix in $\Delta C_p$ units; the matrix used at frequency $k$ (§7) |
| $r$, $s$ | Receiving box (its control point) and sending box (its doublet line) |
| $\Delta x_s$, $e$, $\lambda$, $\gamma_s$ | Of the sending box: mean chord, semi-width of the line, its sweep, its dihedral |
| $\bar x$, $\bar y$, $\bar z$ | Position of the control point from the middle of the sending line: streamwise, along the line's span direction, along its normal |
| $\eta$ | Distance along the sending line from its middle, $-e \le \eta \le e$ |
| $x_0$, $y_0$, $r_1$ | $x_0 = \bar x - \eta\tan\lambda$, $y_0 = \bar y - \eta$, $r_1 = \sqrt{y_0^2 + \bar z^2}$ |
| $R$, $u_1$, $k_1$ | $R = \sqrt{x_0^2 + \beta^2 r_1^2}$, $u_1 = (MR - x_0)/(\beta^2 r_1)$, $k_1 = \omega r_1/U$ |

![Sending box, doublet line and control point](figures/dlm_box_geometry.svg)

## 2. From the potential equation to an integral equation

Small disturbances of a uniform stream obey the linear equation for the velocity
potential $\phi$ ([WL-TR-92-3028] Eq. 42 p. 21), and the pressure follows from it
(Eq. 52 p. 25):

$$
\beta^2\phi_{xx} + \phi_{yy} + \phi_{zz} - \frac{2U}{a^2}\phi_{xt} - \frac{1}{a^2}\phi_{tt} = 0,
\qquad p - p_\infty = -\rho\,(\phi_t + U\phi_x).
\tag{1}
$$

The equation has constant coefficients, so the pressure, a derivative of $\phi$,
satisfies it too. A lifting surface
carries a jump of pressure and no jump of normal velocity, so it is represented by a
sheet of *pressure doublets*, elementary solutions of Eq. (1) whose pressure is
discontinuous across the sheet ([WL-TR-92-3028] §XI p. 67). This is the acceleration
potential method: the unknown is the lifting pressure itself, the wake carries no
unknown, and the Kutta condition is met by construction, since the pressure doublets
end at the trailing edge.

Integrating the pressure along the stream gives the velocity that a sheet induces. For
harmonic motion, $\Delta p = \Delta\bar p\,e^{i\omega t}$, the normal velocity at a point of
the surface is ([WL-TR-92-3028] Eq. 224 p. 77; Eq. 276 p. 91 for a plane wing)

$$
\bar w(x, y) = -\frac{1}{4\pi\rho U}\int\!\!\int_S \Delta\bar p(\xi,\eta)\;
K\big(x - \xi,\; y - \eta\big)\,d\xi\,d\eta .
\tag{2}
$$

$K$ is the kernel function (§4). The boundary condition fixes $\bar w$ on the surface
from its motion (§9); Eq. (2) is then solved for $\Delta\bar p$. In the units of §1,
$w = \bar w/U$ and $\Delta C_p = \Delta\bar p/q$, the factor in front is $-1/(8\pi)$.

## 3. The doublet-lattice discretisation

The surface is divided into trapezoidal boxes with two edges along the stream. In each
box the lifting pressure is taken constant and its sheet of doublets is replaced by a
line of doublets on the ¼-chord of the box. Eq. (2) is satisfied at one point per box,
the mid-span of its ¾-chord line ([WL-TR-92-3028] p. 93–95; [MSC-AAUG-2021-3] p. 17).
The two positions are those of the steady vortex lattice. Blair notes that they are a
rule that works, not a result: "by no means is there any mathematical proof that this
is the correct location" (p. 94). §13 shows what the rule buys in two dimensions.

The area integral of Eq. (2) becomes, for each sending box, its chord times an integral
along the line ([WL-TR-92-3028] Eq. 282 p. 95):

$$
w_r = \sum_s D_{rs}\,\Delta C_{p,s}, \qquad
D_{rs} = -\frac{\Delta x_s}{8\pi}\int_{-e}^{+e} K(x_0, y_0, \bar z)\,d\eta .
\tag{3}
$$

`kernel_matrix` forms the geometry of every pair at once. The line of a box is taken in
the direction that makes $\hat x \times$ (line) the box normal, so the order of a
panel's corners does not matter. $\Delta x_s$ is the box area over the width of the line
normal to the stream (`box_chords`), the same length that turns a circulation into a
pressure in the steady chain.

## 4. The kernel

For boxes in any two planes the kernel has two terms
([WL-TR-92-3028] Eq. 277 p. 91 for the first; both as Rodden, Giesing and Kálmán
give them, quoted by equation number in [PANELAERO] `kernelfunction`):

$$
K = e^{-i\omega x_0/U}\;\frac{K_1T_1 + K_2T_2}{r_1^2},
\tag{4}
$$

$$
T_1 = \cos(\gamma_s - \gamma_r), \qquad
T_2 = \frac{\bar z\,\big[\bar z\cos(\gamma_s - \gamma_r) + y_0\sin(\gamma_s - \gamma_r)\big]}{r_1^2}.
\tag{5}
$$

$T_1$ and $T_2$ depend only on the directions of the two normals. $T_2$ vanishes when
the control point is in the plane of the sending box ($\bar z = 0$), so a plane wing
uses $K_1$ alone. The kernel functions are ([WL-TR-92-3028] Eq. 278 p. 91 for $K_1$)

$$
K_1 = -I_1 - \frac{M r_1}{R}\,\frac{e^{-ik_1u_1}}{\sqrt{1+u_1^2}},
\tag{6}
$$

$$
K_2 = 3I_2 + \frac{i k_1 M^2 r_1^2}{R^2}\,\frac{e^{-ik_1u_1}}{\sqrt{1+u_1^2}}
 + \frac{M r_1}{R}\left[(1+u_1^2)\frac{\beta^2 r_1^2}{R^2} + 2 + \frac{M r_1 u_1}{R}\right]
   \frac{e^{-ik_1u_1}}{(1+u_1^2)^{3/2}} .
\tag{7}
$$

At $k = 0$ they reduce to the steady kernels, which contain no integral:

$$
K_1^{0} = -1 - \frac{x_0}{R}, \qquad
K_2^{0} = 2 + \frac{x_0}{R}\left(2 + \frac{\beta^2 r_1^2}{R^2}\right).
\tag{8}
$$

On the axis of the line ($r_1 = 0$) the limits are $K_1 = -2$, $K_2 = +4$ downstream of
the point ($x_0 \ge 0$) and zero upstream: a point directly behind a doublet sees the
whole of its trailing wake, and a point ahead of it sees none.

The reading of the terms: the factor $e^{-i\omega x_0/U}$ is the time the stream takes
to carry a disturbance the distance $x_0$; $1/r_1^2$ is the downwash of a doublet in the
cross-flow plane; $K_1$ and $K_2$ hold the wake that has been shed upstream, through
$I_1$ and $I_2$, and the compressible near field, through the terms in $M$.

## 5. The integrals $I_1$ and $I_2$

$$
I_1 = \int_{u_1}^{\infty}\frac{e^{-ik_1u}}{(1+u^2)^{3/2}}\,du, \qquad
I_2 = \int_{u_1}^{\infty}\frac{e^{-ik_1u}}{(1+u^2)^{5/2}}\,du .
\tag{9}
$$

They have no closed form. Integration by parts moves the frequency onto the function
$1 - u/\sqrt{1+u^2}$, which Laschka fitted with eleven exponentials
([WL-TR-92-3028] Eq. 273 p. 89, with the table of $a_n$):

$$
1 - \frac{u}{\sqrt{1+u^2}} \approx \sum_{n=1}^{11} a_n e^{-ncu}, \quad c = 0.372,
\qquad
I_1 \approx \left[1 - \frac{u_1}{\sqrt{1+u_1^2}}
 - i k_1\sum_{n=1}^{11}\frac{a_n e^{-ncu_1}}{n^2c^2 + k_1^2}\,(nc - ik_1)\right] e^{-ik_1u_1}
\tag{10}
$$

(Eq. 274 p. 89), valid for $u_1 \ge 0$. The fit is within 1.4e-3 of the function. For
$u_1 < 0$ the integrand's symmetry gives $I_1(u_1) = 2\,\mathrm{Re}\,I_1(0) -
\mathrm{Re}\,I_1(-u_1) + i\,\mathrm{Im}\,I_1(-u_1)$ (Eq. 275 p. 90). $I_2$ is treated the
same way with one more integration by parts ([PANELAERO] `laschka_approximation`). The
code's $I_2$ is Eq. (9); the paper's is three times it, which is the 3 of Eq. (7).

## 6. Integration along the line

The kernel is singular like $1/r_1^2$, so Eq. (3) cannot be integrated numerically
across a line that the control point lies behind. The method removes the singular
factor and approximates what is left. Write

$$
P_1(\eta) = -K_1T_1\,e^{-i\omega x_0/U}, \qquad
P_2(\eta) = -K_2T_2\,r_1^2\,e^{-i\omega x_0/U},
$$

which are smooth along the line, and replace each by the parabola through its values at
the two ends and the middle ([WL-TR-92-3028] p. 95–99):

$$
P_i(\eta) \approx A_i\eta^2 + B_i\eta + C_i, \quad
A_i = \frac{P_i(-e) - 2P_i(0) + P_i(e)}{2e^2},\;
B_i = \frac{P_i(e) - P_i(-e)}{2e},\;
C_i = P_i(0).
\tag{11}
$$

Then

$$
D_{rs} = \frac{\Delta x_s}{8\pi}\int_{-e}^{+e}\left[
\frac{A_1\eta^2 + B_1\eta + C_1}{(\bar y - \eta)^2 + \bar z^2}
+ \frac{A_2\eta^2 + B_2\eta + C_2}{\big[(\bar y - \eta)^2 + \bar z^2\big]^2}\right] d\eta
\tag{12}
$$

is integrated in closed form. The first term gives

$$
D_{1} = \frac{\Delta x_s}{8\pi}\left\{\big[(\bar y^2 - \bar z^2)A_1 + \bar yB_1 + C_1\big]F
+ \big(\tfrac12 B_1 + \bar yA_1\big)\ln\frac{(\bar y - e)^2 + \bar z^2}{(\bar y + e)^2 + \bar z^2}
+ 2eA_1\right\},
\tag{13}
$$

$$
F = \frac{1}{|\bar z|}\tan^{-1}\frac{2e|\bar z|}{\bar y^2 + \bar z^2 - e^2}
\;\to\; \frac{2e}{\bar y^2 - e^2}\ \text{ as } \bar z \to 0 .
\tag{14}
$$

The second term, $D_2$, is a longer expression of the same kind in $A_2$, $B_2$, $C_2$
and $F$; the code carries it with the paper's equation numbers beside each line
(`kernel_matrix`, "R71 (40)" and "(41)"). $D = D_1 + D_2$.

**In the plane of the sender,** and within its width ($|\bar y| < e$), the integrand of
Eq. (12) is not integrable in the ordinary sense. Eq. (13) with the limit of Eq. (14) is
its finite part, which is what the lifting-surface integral means there
([WL-TR-92-3028] p. 92). This is the case of a box acting on itself and on the boxes
ahead of and behind it.

**Ranges.** The closed forms lose digits in parts of their range, so the code switches
between equivalent forms at the values NASTRAN uses, as [PANELAERO] records them:

| Condition | Form used |
|---|---|
| $\bar z$ within $0.001\,e$ of the plane | In plane: $F = 2e/(\bar y^2 - e^2)$, $D_2 = 0$ |
| else, $2e\bar z/(\bar y^2 + \bar z^2 - e^2)$ at most 0.3 in magnitude | $F$ from the first six terms of the series of the arctangent |
| else | $F$ from the arctangent, Eq. (14) |
| $(\bar y^2 + \bar z^2 - e^2)/(2e\bar z)$ at most 0.1 in magnitude | $D_2$ in its direct form; otherwise a rearranged form that does not divide by $\bar z^2$ |

**The edge line.** In plane, $F$ has the factor $1/(\bar y^2 - e^2)$: the integral does
not exist for a control point on the streamwise line through an end of a doublet line.
Control points sit at strip centres, so this arises only between two panels whose strip
edges are not aligned. `kernel_matrix` refuses a control point within 1e-6 of a
half-width of such a line and warns within 5 %.

**The parabola is the approximation of the method.** It degrades as the numerator
varies faster along the line: with frequency (the phase $e^{-i\omega x_0/U}$ on a swept line), and with the
width of the box against its distance. This is why box aspect ratio is limited (§12).
It is the quadrature MSC NASTRAN uses unless its quartic option is switched on
([RODDEN-DLM]); sbeam has no quartic option.

## 7. The steady part comes from the vortex lattice

At $k = 0$ Eq. (3) is a steady lifting line integrated with a parabola; the horseshoe
vortex of `01_aeroelastics_theory.md` §2.2 integrates the same line exactly. The
doublet line therefore supplies only the change with frequency:

$$
A(M,k) = A_0(M) + \big[D(M,k) - D(M,0)\big], \qquad
A_0 = \beta\,A_\Gamma\,\mathrm{diag}(\Delta x/2),
\tag{15}
$$

([WL-TR-92-3028] p. 102; [PANELAERO] `calc_Qjj`), where $A_\Gamma$ is the vortex-lattice
matrix in circulation units on the compressed geometry and the factor turns it into
$\Delta C_p$ units ($\Delta C_p = 2\Gamma/\Delta x$, Göthert's $1/\beta$).

Two consequences. The matrix at $k = 0$ is SOL 144's matrix, so the steady block of the
export and a trim solution use one aerodynamic model. And the error of the parabola in
steady flow never enters, only its error in the increment: between boxes of one surface
the steady doublet line differs from the vortex lattice by several per cent of the
largest element (the test allows 15 %). The bracket is formed inside the
kernel, from $K_i\,e^{-i\omega x_0/U} - K_i^0$ with Eq. (8), before the line integral,
so it is exactly zero at $k = 0$ and no difference of two large numbers is taken.

## 8. Corrections

SOL 144 applies its corrections (`WKK`, `AECORR`) to the steady inverse, giving
$A^{*}(0)^{-1}$ (`01_aeroelastics_theory.md` §3). The same correction at frequency $k$ is

$$
A^{*}(k)^{-1} = A^{*}(0)^{-1}\,A_0\,A(k)^{-1}
            = A^{*}(0)^{-1}\,\big[I + \Delta D\,A_0^{-1}\big]^{-1},
\qquad \Delta D = D(M,k) - D(M,0).
\tag{16}
$$

A correction that multiplies the pressures, as both cards do, therefore multiplies them
at every $k$ by the factor found in steady flow. The factor is real: the out-of-phase
pressure is scaled by a number fitted to in-phase data. This is the known limit of a
steady correction in unsteady flow; it is exact at $k = 0$ and an approximation that
grows with $k$.

## 9. Downwash of a moving surface

The steady chain drives the matrix with the incidence $\alpha$ that the spline takes from
the structure, $w = D_{jk}\,\alpha$ with $D_{jk} = -I$. A box that also moves along its
normal at $\dot h$ sees its incidence reduced by $\dot h/U$, so for harmonic motion

$$
w = D_{jk}\Big(\alpha - i\,\frac{2k}{c_{ref}}\,h\Big),
\tag{17}
$$

which is MSC's $w = (D^1 + ik\,D^2)u$ ([MSC-AAUG-2021-3] Eq. 2-2 p. 16) with $D^2 =
-(2/c_{ref})\,D_{jk}H$. $h$ is the displacement of the ¾-chord control point along the
normal: the spline is evaluated there, as it is at the ¼-chord point for the loads
(`spline.SplineOperators.g_cp`). On a swept spline axis the two points lie at different
stations of the axis, so a chord is not a rigid streamwise line and the ¼-chord
displacement less $\alpha$ times the distance between the points would not be exact.

## 10. The matrix on the structure

$$
Q_{gg}(M,k) = G_{load}^{T}\,S_{kj}\,A^{*}(k)^{-1}\,D_{jk}
\Big(G_{slope} - i\,\frac{2k}{c_{ref}}\,H\Big),
\qquad Q_{hh} = \Phi^{T} Q_{gg}\,\Phi ,
\tag{18}
$$

the form of [MSC-AAUG-2021-3] Eq. 2-4 p. 16 with the splines on either side.
$G_{slope}$ and $H$ take the structure's motion to the incidence and the plunge of each
control point; $S_{kj}$ turns pressures into box forces; $G_{load}^{T}$ puts each force
on the structure at the ¼-chord point of its box (§13). $\Phi$ holds the modes of the
SOL 103 subcase (`04_modal_model.md` §5).

$q\,Q_{hh}$ adds to the right-hand side of the equations of motion, as in the steady
case: a positive real part acts as a negative stiffness. For a wing in plunge the
imaginary part of the heave term is negative: the force opposes the velocity.

## 11. How $Q_{hh}$ is used

sbeam writes $Q_{hh}$ at the Mach numbers and reduced frequencies of `MKAERO1` and stops
there. The consumer, Flaps, solves the flutter equation. In MSC's p-k form it is
([MSC-AAUG-2021-3] Eq. 2-172 p. 78)

$$
\Big[M_{hh}\,p^2 + \Big(B_{hh} - \tfrac14\rho\,c_{ref}U\,\frac{Q^{I}_{hh}}{k}\Big)p
 + \Big(K_{hh} - \tfrac12\rho U^2\,Q^{R}_{hh}\Big)\Big]u_h = 0,
\qquad k = \frac{c_{ref}}{2U}\,\mathrm{Im}\,p ,
\tag{19}
$$

so the real part of $Q_{hh}$ is an aerodynamic stiffness and its imaginary part over $k$
an aerodynamic damping. The equation is nonlinear in $p$ through $k$: the solver
iterates, and it needs $Q_{hh}$ between the tabulated $k$. That interpolation is the
consumer's.

Three things follow for the table.

- **$Q^{I}_{hh}/k$ must be finite as $k \to 0$.** It is: Eq. (17) makes the imaginary
  part proportional to $k$ at low frequency.
- **A block at $k = 0$** gives the interpolation its end point and is exact
  (§7). MSC's card cannot list $k = 0$; sbeam writes the block first for every Mach
  (`10_standard/12_deviation_register.md`).
- **The table should bracket the flutter frequency closely.** What lies between two
  tabulated $k$ is the consumer's interpolation, not this page's aerodynamics. The Goland
  gate solves Eq. (19) with $Q$ evaluated at each iterated $k$, so it does not depend on
  the table; the runs through Flaps with the table of its demonstration are recorded in
  flaps_env `docs/demo_results.md`.

## 12. Mesh and frequency limits

| Limit | Reason | Source |
|---|---|---|
| Box chord $\Delta x < 0.08\,U/f$: about 12 boxes to the shortest wavelength $U/f$ | The pressure is constant over a box and the downwash is met at one point of it | [MSC-AAUG-2021-3] p. 107 |
| At least four boxes on the chord | The chordwise loading of a section | same |
| Box aspect ratio near one; under three acceptable | The parabola of §6 along a wide line | same |
| Strip edges of a surface in another's wake aligned with it | The edge line of §6 | same |

The first limit in terms of $k$ is $k < 0.08\pi\,c_{ref}/\Delta x$, which the program
rounds to $c_{ref}/(4\Delta x)$ and reports as a warning naming the panel
(`solver/gaf.py`; MKAERO1 remark 5, [MSC-QRG-2024-1] p. 2257). Rodden, Taylor and
McIntosh later found twelve boxes a wavelength too few for converged pressures and
recommend fifty ([RODDEN-DLM]); integrated quantities such as $Q_{hh}$ of the lower
modes are less demanding than pressures.

## 13. Where the box force acts

The force of a box acts on its doublet line, at the ¼-chord of the box: "at subsonic
speeds the box force acts at the box quarter-chord and causes a moment about the box
reference midchord" ([MSC-AAUG-2021-3] p. 217). A two-dimensional flat plate shows why
the two positions belong together. With a vortex at the ¼-chord and the control point
at the ¾-chord of each of $m$ equal boxes, the lift slope ($2\pi$) and the centre of
lift ($c/4$) are exact for every $m$, one box included. A code that spreads the box
pressure over the box, so that the force acts at the box mid-chord, has the same lift
and its centre at $c/4 + c/(4m)$: an error of a quarter of a box chord, first order in
the mesh.

Flaps' own doublet lattice does this. On the Goland wing with four boxes on the chord
its flutter speed is 14 % above the value it converges to with refinement, which is the
value sbeam gives on the coarse mesh (`tests/integration/test_goland_flutter.py`).

## 14. Checks

| Statement | Held by |
|---|---|
| Eq. (9), (10): the integrals and the accuracy of the fit | `tests/docs/test_unsteady_theory.py` (numerical quadrature) |
| Eq. (4) to (7): the kernel as printed here, with the integrals by quadrature | same |
| Eq. (8): the steady kernels | same |
| Eq. (11) to (14): the matrix element is the line integral of the two parabolas, in and out of plane | same (numerical quadrature of Eq. (12) on a swept wing, a raised tail and a fin) |
| Eq. (3) to (7) as a whole | Blair's printed benchmark, `tests/aero/test_dlm_kernel.py`; element by element against PanelAero, `tests/compat/test_panelaero_dlm.py` |
| Eq. (15): zero increment at $k = 0$; the size of the parabola's steady error | `tests/aero/test_dlm_kernel.py` |
| Eq. (15) and (17) together | Theodorsen's lift at mid-span of a long wing, `tests/aero/test_dlm_kernel.py` |
| Eq. (16) | A `WKK` of two doubles the matrix at every $k$, `tests/aero/test_unsteady.py` |
| Eq. (17): $H$ is the spline at the control point; sign of plunge damping | `tests/aero/test_unsteady.py` |
| Eq. (18) | The `QHH` MSC NASTRAN wrote for the BAH wing with a tail, `tests/integration/test_verification.py` (V29) |
| §11, §13: the flutter point through Eq. (19); the centre of lift of a flat plate | `tests/integration/test_goland_flutter.py`; `tests/docs/test_unsteady_theory.py` |

The tolerances and the printed numbers are in the verification table of
`10_standard/00_program_overview.md`.
