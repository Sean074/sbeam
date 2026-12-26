# Dynamic response to a gust

`03_unsteady_aerodynamics.md` derives the doublet-lattice matrix. This page holds what
SOL 146 builds on it: the equation of motion in the frequency domain, the gust column,
the loads, the Fourier method for a discrete gust and the statistics of continuous
turbulence. Behaviour, cards and the report are in `10_standard/05d_sol146_gust.md`; the
decisions are in the design note `25_notes/dynamic_gust_sol146.md`. The method is MSC's
([MSC-AAUG-2021-3] §2 p. 82–90); where sbeam differs the difference is stated here and
listed in `10_standard/12_deviation_register.md`.

A time-domain model of the same system is on `06_rational_function_fit.md`.

## 1. Symbols and conventions

Time dependence is $e^{+i\omega t}$, as on the unsteady page. $\omega = 2\pi f$ and the
reduced frequency is $k = \omega\bar c/(2V)$ with $\bar c$ the `AERO REFC`. $\Phi$ holds
the normal modes of the subcase, $m_h$ and $\omega_h$ their generalized masses and
natural frequencies, $u_h$ the modal coordinates. $q$ is the dynamic pressure (`PARAM,Q`).
The *gust angle* is the gust velocity over the flight speed; every transfer function on
this page is per unit gust angle at the gust reference point $x_0$.

## 2. The equation of motion

MSC's equation ([MSC-AAUG-2021-3] Eq. 2-183 p. 82, with the load of Eq. 2-185 p. 83) is

$$
\left[-\omega^{2}M_{hh} + i\omega B_{hh} + K_{hh} - q\,Q_{hh}(M, k)\right]u_h
 = q\,w_g\,PP(\omega)\,Q_{hj}(M, k)\,w_j(\omega).
\tag{1}
$$

$M_{hh}$ and $K_{hh} = M_{hh}\,\omega_h^{2}$ are diagonal. The damping is modal and
viscous: a mode with structural damping coefficient $g_h$ from `TABDMP1` has

$$
b_h = g_h\,\omega_h\,m_h ,
\tag{2}
$$

the value that gives the same energy loss per cycle as $g_h$ at the mode's own frequency
([MSC-QRG-2024-1] p. 2856, `TABDMP1` remark 10, with `PARAM,KDAMP` = 1). A rigid-body mode
has $\omega_h = 0$ and no damping.

The aerodynamic terms are the chain of the unsteady page. With $P(k) = A^{*}(M, k)^{-1}D_{jk}$
the operator from incidence at the control points to pressure coefficient (its Eq. 16),
$S$ the integration matrix from pressures to box forces and $G$ the spline from the
structure to the boxes,

$$
Q_{hh} = (G\Phi)^{T} S\,P(k)\left[G_{s} - i\,\frac{2k}{\bar c}\,H\right]\Phi ,
\qquad
Q_{hj}\,w_j = (G\Phi)^{T} S\,P(k)\,w_j .
\tag{3}
$$

The bracket is the incidence of a moving surface: its slope less the normal velocity of
the control point over $V$ (Eq. 17 of the unsteady page). sbeam evaluates $P(k)$ at
every analysis frequency. MSC computes $Q_{hh}$ and $Q_{hj}$ on the `MKAERO1` table and
interpolates in $k$ ([MSC-AAUG-2021-3] p. 83); the cost of not interpolating is one
kernel evaluation per frequency, and the gain is that no table has to resolve the gust's
phase.

## 3. The gust column

A one-dimensional gust is frozen in the air and varies along the stream only. A point at
$x$ meets what the reference point $x_0$ met a time $(x - x_0)/V$ earlier, so a harmonic
gust of unit angle gives box $j$ the incidence

$$
w_j(\omega) = \cos\gamma_j\; e^{-i\omega (x_j - x_0)/V}
\tag{4}
$$

([MSC-AAUG-2021-3] Eq. 2-184 p. 83). $x_j$ is the box's ¾-chord control point, where the
kernel takes its downwash. $\cos\gamma_j = n_j\cdot\hat g$ is the component of the gust
direction $\hat g$ on the box normal: air moving along the normal loads the box as an
incidence does. $\hat g$ is the z axis of the aerodynamic coordinate system
([MSC-QRG-2024-1] p. 1917, `GUST` remark 2), so a vertical gust loads a wing and not a
fin, and a lateral one the reverse.

Two limits check Eq. (4). At $\omega = 0$ it is a uniform incidence, and the gust force
is the column the trim solution uses for `ANGLEA` (or `SIDES`). On a wing of high aspect
ratio the section lift is Sears' function: the lattice reproduces the printed values of
[NASA-CR-172232] Table I p. 27 within 3 % from $k = 0.1$ to $2$ on the semichord.

The phase of Eq. (4) turns once for every gust wavelength between $x_0$ and the box.
That turning is why a rational-function fit of the gust column is hard ([ZAERO-TM-9-2]
p. 10-4) and why the frequency domain, which needs no fit, is the method here.

## 4. Loads by summation of forces

A monitor load is the sum of every force outboard of it. For the response $u_h$ of
Eq. (1) at one frequency the forces on the structure are

$$
F = \underbrace{q\,G^{T}S\,P(k)\left(\left[G_s - i\tfrac{2k}{\bar c}H\right]\Phi u_h + w_j\right)}_{\text{aerodynamic}}
 \;+\; \underbrace{\omega^{2}M\Phi u_h}_{\text{inertia}}
 \;-\; \underbrace{i\omega\,M\Phi\,g_h\omega_h u_h}_{\text{modal damping}} ,
\tag{5}
$$

The damping term is Eq. (2) laid on the structure with the shape of the mode's inertia
force, $M\Phi$. The monitor and section-cut evaluators are linear in the forces, so each
load is a row vector on $F$, found once per subcase.

**Support reactions.** A monitor that includes a constrained degree of freedom also
takes the reaction there. With $f$ the free and $s$ the constrained degrees of freedom,
the reaction is that of the structure carrying $F$ statically,

$$
R_s = K_{sf}\,K_{ff}^{-1}\,F_f - F_s ,
\tag{5a}
$$

which is again linear in $F$ and balances it exactly: the sum of $F$ and $R_s$ over the
whole structure is zero whatever the number of modes. The alternative, $K\Phi u_h$ at
the supports, balances only when every mode is kept. When the constraints leave
rigid-body motions $\Phi_r$ free, $K_{ff}$ is singular; $F$ is then in balance over those
motions, because their rows of Eq. (1) have no stiffness, and $K_{ff} + \alpha ZZ^{T}$
with $Z = M_{ff}\Phi_r$ gives the same reaction. $\Phi_r$ is built from the geometry.

**Rigid-body modes** are recognised by shape: a mode is one when it is a combination of
the six geometric rigid motions. A test on frequency would mistake a slow elastic mode
for one.

**Convergence in the modes.** Summation of forces sums the forces of the motion that
was solved; it does not replace the modes left out. The aerodynamic load of the elastic
deformation needs the modes that carry that deformation: on the Goland wing in a
0.2 s gust, 8 modes give a peak root shear 17 % below that of 16, which is within 1 %
of 64. At $\omega = 0$ on a restrained structure with every mode kept, Eq. (5) gives
the static aeroelastic load of the direct solution.

## 5. A discrete gust: the Fourier method

A `TLOAD1` gust has a time function $T(t)$. On a period $P = 1/\Delta f$ it is the series

$$
T(t) = \sum_{n=-\infty}^{\infty} c_n\,e^{i\omega_n t},
\qquad
c_n = \frac{1}{P}\int_0^{P} T(t)\,e^{-i\omega_n t}\,dt,
\qquad \omega_n = 2\pi n\,\Delta f .
\tag{6}
$$

$T$ is a table of straight lines, so each $c_n$ is a closed form: on a piece from $t_a$
to $t_b$ with slope $s$,

$$
\int_{t_a}^{t_b} T\,e^{-i\omega t}\,dt
 = \left[\frac{T\,e^{-i\omega t}}{-i\omega} + \frac{s\,e^{-i\omega t}}{\omega^{2}}\right]_{t_a}^{t_b} .
\tag{7}
$$

A response $y$ with transfer function $H_y(\omega)$ per unit gust angle is then, for a
real $T$ (so that $c_{-n}$ and $H_y(-\omega_n)$ are the conjugates),

$$
y(t) = y_0 + 2\,\operatorname{Re}\sum_{n=1}^{N} w_g\,c_n\,H_y(\omega_n)\,e^{i\omega_n t} .
\tag{8}
$$

**The constant.** $y_0$ is the term at $\omega = 0$. With a free rigid-body mode the
matrix of Eq. (1) is singular there, and the mean of a displacement is not defined by a
periodic problem at all. sbeam does not solve it: it sets $y(0) = 0$,

$$
y_0 = -\,2\,\operatorname{Re}\sum_{n=1}^{N} w_g\,c_n\,H_y(\omega_n),
\tag{9}
$$

which is exact when the gust has not yet reached the aircraft at $t = 0$ and the
response to the gust before it in the periodic train has died away. The first is
enforced (the reference point must be upstream of every control point); the second is
measured and reported (§6). ZAERO states the same about its own singular point: it
"does not affect the accuracy of the component loads" ([ZAERO-TM-9-2] p. 10-4).

## 6. What the period must hold

Eq. (8) is the response to a train of gusts $P$ apart, not to one gust. It is the
response to one gust on $0 \le t \le P$ when these hold ([MSC-AAUG-2021-3] p. 84,
the guidelines of the Fourier method):

| Condition | What sbeam does |
|---|---|
| The system is stable | Not checked: no flutter or divergence solution is run. Above either speed the response does not decay, which the decay measure below reports |
| The gust is over inside the period | Refused otherwise: $T(P) = 0$ and no later table point is non-zero |
| The output times lie inside the period | Refused otherwise: a later time shows the next gust of the train |
| The response has decayed by $t = P$ | Measured: the movement of each load over the last tenth of the period, over its range. Above 1 % a warning names the load |
| The frequency list reaches the gust's content | Measured: the largest harmonic $c_n$ in the top tenth of the list, over the largest of all. Above 10 % a warning is given (sbeam's limit) |

A lightly damped mode or a slow rigid-body response needs a smaller $\Delta f$; the cost
is more frequencies for the same top frequency.

## 7. Continuous turbulence

For a stationary random gust with one-sided power spectral density $S_a(f)$, the
spectrum of a response is

$$
S_y(f) = \left|H_y(f)\right|^{2} S_a(f)
\tag{10}
$$

([MSC-AAUG-2021-3] Eq. 2-193 p. 86), and its root mean square and mean frequency of
zero crossings with positive slope are

$$
\sigma_y^{2} = \int_0^{\infty} S_y\,df ,
\qquad
N_0^{2} = \frac{\int_0^{\infty} f^{2}\,S_y\,df}{\int_0^{\infty} S_y\,df}
\tag{11}
$$

(Eq. 2-190 p. 85 and Eq. 2-191 p. 86, written for frequency in cycles and a one-sided
spectrum per unit of it). Both are evaluated as MSC does (p. 88): the
spectrum is taken as straight between the analysis frequencies and zero outside them,
so the mean square is the trapezoid (Eq. 2-199) and the second moment is the exact
integral of $f^{2}$ times a straight line (Eq. 2-201 to 2-203): the frequency list must reach
down to the knee of the gust spectrum and up past the modes that respond. The report
prints the same two numbers for the input, so a list that misses part of the gust shows
as an input RMS below the one asked for.

`TABRNDG` gives $S_a$ in closed form ([MSC-QRG-2024-1] p. 2894): with $\tau = L/U$,

$$
S_a(\omega) = \frac{2\,w_g^{2}\,\tau\left[1 + 2(p+1)\,k^{2}\tau^{2}\omega^{2}\right]}
                   {\left[1 + k^{2}\tau^{2}\omega^{2}\right]^{p + 3/2}} ,
\tag{12}
$$

$p = \tfrac13$, $k = 1.339$ for von Kármán's spectrum and $p = \tfrac12$, $k = 1$ for
Dryden's. Its integral over $f$ is $w_g^{2}$.

**Correlation of two loads.** Two loads driven by the same gust have the cross spectrum
$H_i\,\bar H_j\,S_a$ ([MSC-AAUG-2021-3] Eq. 2-197 p. 87, for one source). Their correlation coefficient,

$$
\rho_{ij} = \frac{1}{\sigma_i\,\sigma_j}\int_0^{\infty}\operatorname{Re}\left(H_i\,\bar H_j\right)S_a\,df ,
\tag{13}
$$

is what the equal-probability design ellipse of two loads is drawn with ([ZAERO-TM-9-2]
§11.3 p. 11-5): $\rho = \pm 1$ for loads that move together or opposed, 0 for loads in
quadrature at every frequency.

## 8. Checks

| What | Against | Where |
|---|---|---|
| Section lift in a sinusoidal gust | Sears, [NASA-CR-172232] Table I p. 27 | `tests/aero/test_gust_column.py` |
| Gust force at $\omega = 0$ | The trim solution's incidence column (vertical on a wing, lateral on a fin) | `tests/solver/test_sol146.py` |
| Loads at $\omega = 0$, every mode kept | The direct static solution | same |
| Eq. (6) to (9) | A one-mode oscillator under a $1 - \cos$ force, integrated in time | same |
| Eq. (5a) | Forces and reactions over the whole structure sum to zero with 8 and with 16 modes, restrained and free in plunge | same |
| Eq. (11), (12) | $\int S_a\,df = w_g^{2}$; RMS and $N_0$ of a one-mode system | same |
| Free aircraft in a long gust | The quasi-steady plunge equation, integrated outside the solver | same |
| The discrete-gust solution as a whole, Eq. (1) to (9) | The modal equations integrated in time with the pressure operator at $k = 0$, at a speed where the run has $k < 2\cdot10^{-4}$: 16 modes, tip deflection and root loads | same |
| Free in plunge and pitch with elastic modes, at the flight speed | The same time integration: the solver's peaks are smaller by the lag of the lift, and the difference halves when the gust is twice as long | same |
| Lateral gust on a model with a fin; a section cut over aerodynamic boxes | The same time integration | same |
| Eq. (13) | $\rho = \pm 1$ and 0 on constructed transfer functions | same |

No printed MSC or ZAERO result gates the response itself: MSC's example HA146C uses
cards sbeam does not read (design note, gate G6).
