# Unsteady aerodynamics: the doublet-lattice matrix and Q(M, k)

The equations behind `sbeam/aero/dlm.py` and `sbeam/aero/unsteady.py`: the aerodynamic
matrix of harmonic motion at reduced frequency k, which the GAF export projects on the
modes (`10_standard/10_export_schemas.md` §7). The steady chain it extends is
`01_aeroelastics_theory.md` §2 to §4. Sources are cited by key (`00_sources.md`).

## 1. Conventions

| | |
|---|---|
| Time factor | $e^{+i\omega t}$ |
| Reduced frequency | $k = \omega\,c_{ref}/(2U)$, $c_{ref}$ = `AERO` REFC ([MSC-QRG-2024-1] p. 1118). The kernel takes $\omega/U = 2k/c_{ref}$ |
| Pressure | $\Delta C_p$ on $q = \tfrac12\rho U^2$, positive for a force along the box normal |
| Normalwash | $w$, the velocity along the box normal over $U$: $w = A\,\Delta C_p$ |

## 2. The doublet line

Each box carries a line of pressure doublets on its ¼-chord and one control point at
mid-span of its ¾-chord line ([MSC-AAUG-2021-3] p. 17). The normalwash at control point
$r$ from the box $s$ is

$$
D_{rs} = -\frac{\Delta x_s}{8\pi}\int_{-e}^{+e} K\,d\eta ,
\qquad K = e^{-i\omega x_0/U}\;\frac{K_1T_1 + K_2T_2}{r_1^2},
\tag{1}
$$

with $\Delta x_s$ the mean chord of the sending box, $e$ its semi-width, $x_0$ the
streamwise distance from the point $\eta$ of the line to the control point and $r_1$ the
distance between them normal to the stream ([WL-TR-92-3028] Eq. 276 p. 91 for the planar
form). $K_1$ and $K_2$ are Landahl's kernel functions,

$$
K_1 = -I_1 - \frac{M r_1}{R}\,\frac{e^{-ik_1u_1}}{\sqrt{1+u_1^2}}, \qquad
u_1 = \frac{MR - x_0}{\beta^2 r_1},\quad k_1 = \frac{\omega r_1}{U},\quad
R = \sqrt{x_0^2 + \beta^2 r_1^2},
\tag{2}
$$

([WL-TR-92-3028] §XIII p. 79–92); $K_2$, and the direction factors $T_1 = \cos(\gamma_s -
\gamma_r)$ and $T_2$ for boxes that are not in one plane, are the forms of Rodden, Giesing
and Kálmán as [PANELAERO] `kernelfunction` codes them. $T_2$ vanishes when the control
point is in the plane of the sending box, so a planar wing uses $K_1$ alone.

The integral $I_1(u_1, k_1) = \int_{u_1}^{\infty} e^{-ik_1u}(1+u^2)^{-3/2}\,du$ is
evaluated with Laschka's fit $1 - u/\sqrt{1+u^2} \approx \sum_{n=1}^{11} a_n e^{-ncu}$,
$c = 0.372$ ([WL-TR-92-3028] p. 88–89, which prints the $a_n$), and for $u_1 < 0$ by
reflection (Eq. 275 p. 90). $I_2$ is treated the same way ([PANELAERO]
`laschka_approximation`).

Along the line, the numerators $K_1T_1e^{-i\omega x_0/U}$ and $K_2T_2r_1^2e^{-i\omega x_0/U}$
are replaced by the parabola through their values at $\eta = -e, 0, +e$, and Eq. (1) is then integrated in closed form ([WL-TR-92-3028]
p. 95–99; the out-of-plane closed forms from [PANELAERO] `calc_Ajj`). This is the
quadrature MSC NASTRAN uses unless its quartic option is switched on ([RODDEN-DLM]).

In the plane of the sending box the closed form has the factor $1/(\bar y^2 - e^2)$: the
integral does not exist for a control point on the streamwise line through an end of
the doublet line. Control points sit at strip centres, so this arises only between two
panels whose strip edges are not aligned. `kernel_matrix` refuses a control point within
1e-6 of a half-width of that line and warns within 5 %.

## 3. The steady part comes from the vortex lattice

At $k = 0$ Eq. (1) is a steady lifting line integrated with a parabola; the horseshoe
vortex of §2 of the aeroelastic theory page integrates the same line exactly. The
doublet line therefore supplies only the change with frequency:

$$
A(M,k) = A_0(M) + \big[D(M,k) - D(M,0)\big], \qquad
A_0 = \beta\,A_\Gamma\,\mathrm{diag}(\Delta x/2),
\tag{3}
$$

([WL-TR-92-3028] p. 102; [PANELAERO] `calc_Qjj`), where $A_\Gamma$ is the vortex-lattice
matrix in circulation units on the compressed geometry and the factor turns it into
$\Delta C_p$ units ($\Delta C_p = 2\Gamma/\Delta x$, Göthert's $1/\beta$). The bracket is
formed inside the kernel, from $K_i e^{-i\omega x_0/U} - K_i(k{=}0)$, so it is exactly zero at
$k = 0$ and SOL 144's matrix is the limit.

## 4. Corrections

SOL 144 applies its corrections (`WKK`, `AECORR`) to the steady inverse, giving
$A^{*}(0)^{-1}$. The same correction at frequency $k$ is

$$
A^{*}(k)^{-1} = A^{*}(0)^{-1}\,A_0\,A(k)^{-1}
            = A^{*}(0)^{-1}\,\big[I + \Delta D\,A_0^{-1}\big]^{-1},
\qquad \Delta D = D(M,k) - D(M,0).
\tag{4}
$$

A correction that multiplies the pressures, as both cards do, therefore multiplies them
at every $k$ by the factor found in steady flow. The factor is real: the out-of-phase
pressure is scaled by a number fitted to in-phase data, which is the known limit of
steady corrections in unsteady flow.

## 5. Downwash of a moving surface

The steady chain drives the matrix with the incidence $\alpha$ that the spline takes from
the structure, $w = D_{jk}\,\alpha$ with $D_{jk} = -I$. A box that also moves along its
normal at $\dot h$ sees its incidence reduced by $\dot h/U$, so for harmonic motion

$$
w = D_{jk}\Big(\alpha - i\,\frac{2k}{c_{ref}}\,h\Big),
\tag{5}
$$

which is MSC's $w = (D^1 + ik\,D^2)u$ ([MSC-AAUG-2021-3] Eq. 2-2 p. 16) with $D^2 =
-(2/c_{ref})\,D_{jk}H$. $h$ is the displacement of the ¾-chord control point along the
normal: the spline is evaluated there, as it is at the ¼-chord point for the loads
(`spline.SplineOperators.g_cp`). On a swept spline axis the two points lie at different
stations of the axis, so a chord is not a rigid streamwise line and the ¼-chord
displacement less $\alpha$ times the distance between the points would not be exact.

## 6. The matrix on the structure

$$
Q_{gg}(M,k) = G_{load}^{T}\,S_{kj}\,A^{*}(k)^{-1}\,D_{jk}
\Big(G_{slope} - i\,\frac{2k}{c_{ref}}\,H\Big),
\qquad Q_{hh} = \Phi^{T} Q_{gg}\,\Phi ,
\tag{6}
$$

and $q\,Q_{hh}$ adds to the right-hand side of the equations of motion, as in the steady
case. For a wing in plunge the imaginary part of the heave term is negative: the force
opposes the velocity.

## 7. Checks

The verification table of `10_standard/00_program_overview.md` lists the gates: Blair's
printed benchmark for Eq. (1) and (2), PanelAero element by element for the out-of-plane
terms, Theodorsen's lift for Eq. (3) and (5) together, the `QHH` that MSC NASTRAN
wrote for the BAH wing with a tail for Eq. (6), and the Goland wing's flutter point as
Flaps solves it.

## 8. Where the box force acts

The force of a box acts on its doublet line, at the ¼-chord of the box: "at subsonic
speeds the box force acts at the box quarter-chord and causes a moment about the box
reference midchord" ([MSC-AAUG-2021-3] p. 217). A two-dimensional flat plate shows why
it matters: with the line at the ¼-chord and the control point at the ¾-chord of each of
$m$ equal boxes, the lift and the centre of lift ($c/4$) are exact for every $m$. A code
that spreads the box pressure over the box, so that the force acts at the box mid-chord,
has the same lift and its centre at $c/4 + c/(4m)$: an error of a quarter of a box chord,
first order in the mesh. Flaps' own doublet lattice does this, and on the Goland wing with
four boxes on the chord its flutter speed is 14 % above the value it converges to with
refinement, which is the value sbeam gives on the coarse mesh
(`tests/integration/test_goland_flutter.py`).
