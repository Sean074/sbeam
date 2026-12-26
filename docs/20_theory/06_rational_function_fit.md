# Rational-function fit and the aeroelastic state space

`03_unsteady_aerodynamics.md` gives the generalized aerodynamic forces $Q(M, k)$ at
chosen reduced frequencies, and `05_dynamic_gust.md` uses them in the frequency domain.
A time-domain model (a simulation with a nonlinear element or a control law) needs $Q$ as
a function of the Laplace variable. This page holds the fit that provides it and the
state-space equations built on it. The card is `RFAFIT` (`10_standard/02_card_reference.md`),
the files are in `10_standard/10_export_schemas.md` §8, the decisions and the study behind
them in the design note `25_notes/rfa_state_space.md`. MSC NASTRAN has no such fit; the
form and the state space are ZAERO's ([ZAERO-TM-9-2] §8 p. 8-1 to 8-8).

## 1. The form

With $b = \bar c/2$ the reference semichord, $k = \omega b/V$ and $p = s\,b/V$ the
non-dimensional Laplace variable ($p = ik$ on the imaginary axis), Roger's form is
([ZAERO-TM-9-2] Eq. 8.5 p. 8-2 with $D$ and $R$ of Eq. 8.11 p. 8-4)

$$
Q(p) \approx A_0 + A_1\,p + A_2\,p^{2} + \sum_{n=1}^{N} E_n\,\frac{p}{p + \beta_n},
\qquad \beta_n > 0 .
\tag{1}
$$

The coefficient matrices are real. Each lag term is a pole at $p = -\beta_n$ on the
negative real axis, where the exact $Q$ has a branch cut ([ZAERO-TM-9-2] p. 8-3). The
roots are the user's, or by default ([ZAERO-TM-9-2] Eq. 8.6 p. 8-3)

$$
\beta_n = 1.7\,k_{max}\left(\frac{n}{N+1}\right)^{2}, \tag{2}
$$

with $k_{max}$ the largest reduced frequency of the table.

## 2. The least squares, and the two constraints at k → 0

Each element of $Q$ is fitted on its own: Eq. (1) is linear in the coefficients, and the
equations are its real and imaginary parts at every tabulated $k > 0$
([ZAERO-TM-9-2] Eq. 8.7, 8.8 p. 8-3, 8-4, Eq. 8.9 p. 8-4 with unit weights).

**$A_0 = Q(0)$, always** ([ZAERO-TM-9-2] p. 8-6, constraint 1). $A_0$ is not an unknown.
A rigid translation produces no incidence, so its column of $Q(0)$ is zero; a fitted
$A_0$ is not, and the difference is an aerodynamic spring on a free mode: the state
matrix loses a zero eigenvalue and gains a real one, which is unstable when the spring
is negative. This is the low-frequency drift a Roger fit is known for.

**The damping slope** ([ZAERO-TM-9-2] Eq. 8.14 p. 8-6). At small $k$ the imaginary part of
Eq. (1) over $k$ is

$$
\frac{\operatorname{Im} Q(ik_1)}{k_1} = A_1 + \sum_n E_n\,\frac{\beta_n}{k_1^{2} + \beta_n^{2}},
\tag{3}
$$

a sum of fitted terms that nearly cancel. sbeam imposes Eq. (3) at $k_1 = 0.001$, with
the left side from the doublet lattice evaluated there (not a table entry), which
eliminates $A_1$. The slope is the rate derivative of each mode (plunge and pitch
damping), and it governs the slow response of a free aircraft. On a finite wing
$\operatorname{Im}Q/k$ has a finite limit; in two dimensions it has not ($\operatorname{Im}C/k$
of Theodorsen's function, [NACA-R-496] Eq. (32), grows without bound as $k \to 0$), so the
constraint belongs to lifting-surface data and `SLOPE = NO` switches it off.

A constraint raises the error elsewhere ([ZAERO-TM-9-2] p. 8-7). The report and
`<stem>_rfa.csv` give, for each matrix, the largest distance of the fit from the table
over the largest tabulated element, and the slope error.

## 3. The state space

Define a lag state for each root, with $\xi$ the modal coordinates. It is ZAERO's
augmented state ([ZAERO-TM-9-2] Eq. 8.16 p. 8-7) with the matrix $E$ left outside it,
which is equivalent and lets the gust and monitor rows of §4 and §5 share the states:

$$
\dot x_n = \dot\xi - \frac{V}{b}\,\beta_n\,x_n . \tag{4}
$$

Then $E_n\,p/(p+\beta_n)\,\xi$ is $E_n x_n$, and the equation of motion is
([ZAERO-TM-9-2] Eq. 8.17 p. 8-7; Eq. 8.21, 8.23 p. 8-8)

$$
\bar M\,\ddot\xi + \left(B - q\frac{b}{V}A_1\right)\dot\xi + \left(K - qA_0\right)\xi
 = q\sum_n E_n x_n + f_g + f,
\qquad \bar M = M - q\frac{b^{2}}{V^{2}}A_2 . \tag{5}
$$

The state vector is $\{\xi,\ \dot\xi,\ x_1 \dots x_N\}$: $N$ lag states per mode. The
matrices depend on $V$ and $q$, so they are assembled at a flight point from the
coefficients, which depend on the Mach number only.

## 4. The gust column

The gust column of `05_dynamic_gust.md` Eq. (3) carries the phase
$e^{-i\omega(x_j - x_0)/V}$, which winds round the origin as $k$ grows and which a few lag
terms cannot follow ([ZAERO-TM-9-2] p. 10-5). sbeam therefore fits one column per
`CAERO1`, about that panel's own reference point $x_{ref}$ (the mean $x$ of its control
points), and leaves the transport from the gust origin to $x_{ref}$ to the reader as a
pure delay. With $w(t)$ the gust angle at $x_{ref}$, $A_2 = 0$ so that no second
derivative of the gust is needed ([ZAERO-TM-9-2] p. 10-5), and gust lag states
$\dot x^{g}_n = \dot w - (V/b)\beta^{g}_n x^{g}_n$ on roots $\beta^{g}_n$ of their own (`NGUST`;
Eq. 2 with their count):

$$
f_g = q\left[A^{g}_0\,w + \frac{b}{V}A^{g}_1\,\dot w + \sum_n E^{g}_n\,x^{g}_n\right]. \tag{6}
$$

The slope constraint is not applied to a gust column. A gust lag state costs one state
per gust input, where a lag state of the modes costs one per mode, so the gust columns
take more roots than the modes at little cost: on the Goland wing four gust roots leave
the root torque 4.6 % from the frequency-domain result at its peak, eight 1.4 %.

The delay removes the transport from the gust origin to each surface. It does not remove
the transport between surfaces: the downwash of a wing reaches a tail $\Delta x/V$ later,
and that phase is inside $Q_{hh}$ and inside the tail's load from the gust on the wing.
Surfaces in tandem therefore need more roots of both kinds (`02_card_reference.md`, RFAFIT).

## 5. Monitor loads

A monitor load is linear in the box pressures and in the inertia forces
(`05_dynamic_gust.md` Eq. 5, 5a). Its aerodynamic part is a row of the same kind as a
row of $Q$, so it is fitted with Eq. (1) on the same roots, and it needs no state beyond
those of Eq. (4):

$$
L = q\left[A^{l}_0\xi + \frac{b}{V}A^{l}_1\dot\xi + \frac{b^{2}}{V^{2}}A^{l}_2\ddot\xi
      + \sum_n E^{l}_n x_n\right]
  + q\left[A^{lg}_0 w + \frac{b}{V}A^{lg}_1\dot w + \sum_n E^{lg}_n x^{g}_n\right]
  - A_m\left(\ddot\xi + M^{-1}B\,\dot\xi\right). \tag{7}
$$

$A_m$ is the inertia operator of the load (matrix `ALM`); the last term is the inertia
and modal-damping force, as SOL 146 sums them.

## 6. What the fit is not

- It is not exact at any $k > 0$: a response computed from it differs from the
  frequency-domain one by the fit error, largest in what a gust drives at high reduced
  frequency, because the gust column is the hardest to fit.
- The fit error is measured two ways. Of a matrix: the largest $|fit - table|$ over the
  largest element of the matrix. Of a monitor load: the same over the largest value of
  that load's own row, because a load that is small in the matrix (a tail's beside a
  wing's) can be poorly fitted while the matrix is well fitted. On a wing with a tail
  5.5 m behind it the default roots leave the matrices 0.3 and 1.0 % out and the tail's
  rows 2.6 to 4.9 % out, and its loads 5 to 6 % from the frequency-domain ones; the
  cause is the transport lag between the surfaces (§4). A row more than 2 % out is
  warned.
- Mode-set convergence is as in SOL 146: the loads are those of the modes kept.
- sbeam assembles the matrices; it does not integrate them in time.
- Roots far outside the table's range of $k$ make the lag terms copies of one another
  on the table: the least squares is refused above a condition number of $10^{9}$
  (ZAERO's roots give $10^{2}$ with four and $10^{7}$ with twelve).

## 7. Checks

| Check | Reference outside the fit |
|---|---|
| $A_0$ is the $k = 0$ block of `QHHL`; one zero eigenvalue on an aircraft free in plunge; a fitted $A_0$ gives a positive real root | The exported table; the count of free translations |
| Slope of the fit against $\operatorname{Im}Q(0.001)/0.001$ | The doublet lattice |
| Fit of Theodorsen's $C(k)$ with the default roots; the slope constraint degrades it | [NACA-R-496], closed form |
| Gust response of the free aircraft: peak and rebound acceleration, no drift, final displacement | SOL 146 (`05_dynamic_gust.md`) |
| Gust force history from Eq. (6) | Inverse Fourier transform of the exact column |
| Goland flutter point from the eigenvalues of the state matrix | p-k on the exact $Q$; Flaps' mesh-converged speed |
| Monitor-load transfer functions of Eq. (5) to (7), on the wing and on a wing with a tail (two gust delays) | SOL 146 |
| A, B, C, D assembled from the written files by the equations of the export guide | `state_space`, to round-off (`tests/results/test_rfa_export.py`); pyNastran reads the OP4 |

Tests: `tests/solver/test_rfa.py`.
