# Flutter by the PK method

`03_unsteady_aerodynamics.md` gives the generalized aerodynamic forces $Q(M, k)$ of a
harmonic motion. This page holds the flutter equation built on them and its solution by
the PK method, as SOL 145 runs it (`10_standard/05e_sol145_flutter.md`; cards in
`10_standard/02_card_reference.md`; decisions in the design note
`25_notes/flutter_sol145_pk.md`). The method is MSC NASTRAN's ([MSC-AAUG-2021-3] "The
PK-Methods of Flutter Solution", p. 78 to 81).

## 1. The equation

On the normal modes, with generalized mass, damping and stiffness $M$, $B$, $K$, the
motion $u_h e^{pt}$ in air of density $\rho$ at speed $V$ satisfies
([MSC-AAUG-2021-3] Eq. 2-172 p. 78)

$$
\Big[M p^{2} + \big(B - \tfrac14 \rho \bar c V\, Q^{I}/k\big)\,p
      + \big(K - \tfrac12 \rho V^{2}\, Q^{R}\big)\Big] u_h = 0 , \tag{1}
$$

with $Q = Q^{R} + iQ^{I}$ evaluated at the reduced frequency of the motion
([MSC-AAUG-2021-3] Eq. 2-173 p. 78)

$$
k = \frac{\bar c}{2V}\,\operatorname{Im} p . \tag{2}
$$

Every matrix in (1) is real. The step from the harmonic aerodynamics to (1) is this: for
$p = i\omega$ the aerodynamic force is $\tfrac12\rho V^2 (Q^R + iQ^I)u_h$, and
$iQ^I = (Q^I/\omega)\,p = (\bar c/2Vk)\,Q^I\,p$, so the imaginary part acts as a damping
$-\tfrac14\rho\bar cV\,Q^I/k$. Equation (1) uses that damping for a $p$ with a real part
as well: the aerodynamics of a growing or decaying motion are taken to be those of the
harmonic motion at the same frequency. The roots are exact where the real part is zero,
that is at a flutter point, and approximate away from it.

$Q^I/k$ is finite at $k = 0$: the imaginary part of $Q$ is odd in $k$. SOL 145 takes it
at $k = 0.001$ for any $k$ below that.

## 2. The state matrix

With $u_h$ and $\dot u_h$ as the unknowns, (1) is the eigenproblem $[A - pI]\{u\} = 0$ of
the real matrix ([MSC-AAUG-2021-3] Eq. 2-174, 2-175 p. 79)

$$
A = \begin{bmatrix} 0 & I \\
 -M^{-1}\big(K - \tfrac12\rho V^2 Q^R\big) & -M^{-1}\big(B - \tfrac14\rho\bar cV\,Q^I/k\big)
\end{bmatrix}. \tag{3}
$$

Its eigenvalues are real or complex conjugate pairs. $A$ depends on $k$ through $Q$, so
an eigenvalue of (3) is a root of (1) only when (2) holds for it.

## 3. The iteration

([MSC-AAUG-2021-3] p. 79 to 81, Eq. 2-177 to 2-182.)

**Real roots.** $A$ is formed at $k = 0$. Its real eigenvalues satisfy (2) as they stand:
$\operatorname{Im} p = 0$. They are the non-oscillatory motions: a divergence, or a
rigid-body motion such as roll subsidence.

**Oscillatory roots.** Let the complex eigenvalues of one solution, with
$\operatorname{Im} p > 0$, be ordered by frequency, $\omega_1 \le \omega_2 \le \dots$. For
the $s$-th root an estimate $k_s^{(j)}$ gives a solution whose $s$-th frequency gives the
next estimate,

$$
k_s^{(j+1)} = \omega_s^{(j)}\,\frac{\bar c}{2V}, \tag{4}
$$

until ([MSC-AAUG-2021-3] Eq. 2-179, 2-182)

$$
\big|k_s^{(j+1)} - k_s^{(j)}\big| < \varepsilon \quad (k_s^{(j)} < 1), \qquad
\big|k_s^{(j+1)} - k_s^{(j)}\big| < \varepsilon\,k_s^{(j)} \quad (k_s^{(j)} \ge 1), \tag{5}
$$

with $\varepsilon$ the `FLUTTER EPS`, 0.001 by default. The first estimate of the first
root is its frequency in the $k = 0$ solution (Eq. 2-178); the first estimate of root
$s$ is the frequency of the $s$-th root in the solution that converged root $s - 1$
(Eq. 2-181). The stated reason for the method is that it finds "stability at a given
speed independently of the stability at lower or higher speeds" and that "the
aerodynamic terms … are slowly varying functions of the reduced frequency" (p. 80).

The number of oscillatory roots of (3) is not the same at every $k$: a pair that
oscillates with the aerodynamics of one reduced frequency may be two real roots with
those of another. The guide does not say what is done then. sbeam follows the root
nearest in frequency to the estimate and counts the next root from its place in that
solution (`sol145.pk_roots`).

## 4. Damping

For an oscillatory root $p = \omega(\gamma \pm i)$ the summary prints the structural
damping that would hold the motion neutral ([MSC-AAUG-2021-3] p. 78),

$$
g = 2\gamma = \frac{2\operatorname{Re} p}{\operatorname{Im} p}, \tag{6}
$$

positive for an unstable root.

For a real root there is no frequency to refer the decay to. An amplitude $e^{pt}$ halves
(or doubles) in the time $\ln 2/|p|$, in which the aircraft travels $V\ln 2/|p|$, that is
$V \ln 2/(|p|\,\bar c)$ chord lengths. sbeam prints the reciprocal of that distance, with
the sign of $p$:

$$
\text{DAMPING} = \frac{p\,\bar c}{\ln 2\; V}. \tag{7}
$$

This is the number MSC NASTRAN prints in the DAMPING column for a real root: it holds to
five figures on every real root of an MSC flutter summary
(`tests/solver/test_sol145.py`, G3). Three statements of it differ by factors of two, and
a reader comparing sources needs all three:

| Where | Real-root damping | Against (7) |
|---|---|---|
| MSC's flutter summary, as printed | $p\,\bar c/(\ln 2\,V)$ | 1 |
| [MSC-AAUG-2021-3] Eq. 2-176 p. 79: $g = 2\gamma = 2p\bar c/((\ln 2)V)$ | $2p\,\bar c/(\ln 2\,V)$ | 2 |
| [ZAERO-TM-9-2] Eq. 7.32 p. 7-11, for $k = 0$: $2\gamma = \mathrm{Re}(g)\,(L/V)/\ln 2$, $L$ the reference length, in general the semichord | written with $L$ where MSC has $\bar c$ | ½ when $L = \bar c/2$ and $\mathrm{Re}(g)$ is the decay rate in 1/s |

MSC's guide describes the quantity in words as "the decay rate coefficient, which is the
distance travelled (measured in chord lengths) to half (or double) amplitude" (p. 79):
that is (7), the $\gamma$ of a real root, and its equation doubles it to $g = 2\gamma$ as
for an oscillatory root. The summary prints it undoubled. sbeam follows the summary, so
that its numbers compare with an MSC run; (7) is half the $g$ of Eq. 2-176. The guide
itself calls that $g$ "a mathematical artifice" (p. 79).

**Roots at zero.** An aircraft free in plunge and pitch has two roots at zero that are
not independent: its height, and a steady climb at zero incidence, in which the height
grows linearly. A repeated root of that kind is split by round-off into a pair
$\pm\sqrt{\varepsilon}$, with $\varepsilon$ the relative error of the matrices, so its
computed value is far above the round-off itself and has either sign. On matrices held
in single precision the pair is of order $10^{-4}$ to $10^{-3}$ in $|p|\bar c/2V$ (the
root MSC prints as POINT 1 for the BAH wing with a tail); in double precision it is of
order $10^{-7}$. SOL 145 counts a root below $10^{-4}$ as such a root and does not list
it (`10_standard/05e_sol145_flutter.md` §3).

## 5. Flutter and divergence speeds

MSC prints no flutter speed: it is read off the summary "by linear interpolation"
([MSC-AAUG-2021-3] example HA145B) or off the V-g plot. sbeam follows each root from one
listed speed to the next and, where its damping changes sign, interpolates the speed
linearly in $g$:

$$
V^{*} = V_1 + (V_2 - V_1)\,\frac{-g_1}{g_2 - g_1}. \tag{8}
$$

A real root through zero is a divergence. At $p = 0$ equation (1) is
$[K - \tfrac12\rho V^2 Q^R(0)]u_h = 0$, the static divergence eigenproblem of SOL 144
(`01_aeroelastics_theory.md`) on the modes kept.

## 6. Q between table points

MSC computes $Q$ at the reduced frequencies of the `MKAERO1` table and interpolates. For
the PK method the default is not linear interpolation between neighbours but a fit over
all the table points ([MSC-AAUG-2021-3] Eq. 2-158 to 2-161 p. 74):

$$
Q(k) = \sum_{j} C_j(k)\,\Big[Q^R(k_j) + \frac{i}{k_j}\,Q^I(k_j)\Big], \qquad
\{C\} = [A]^{-1}\{B\}, \tag{9}
$$

$$
A_{ij} = |k_i - k_j|^3 + |k_i + k_j|^3, \qquad B_i = |k - k_i|^3 + |k + k_i|^3 ,
$$

bordered by a row and a column of ones (and a zero) so that the $C_j$ sum to one. $Q^I/k$
is fitted, not $Q^I$, and the kernel is even in $k$.

sbeam does not interpolate: the doublet lattice is solved at each $k$ of (4). The two
differ by the error of the fit, which is the user's choice of table. On the BAH wing with
a tail, MSC's flutter speed with its fifteen-point table and sbeam's with the exact $Q$
are 0.06 % apart on the same modes. With (9) applied to MSC's own matrices, `pk_roots`
returns MSC's printed roots to 6e-5 (gate G1), so the solution of (1) to (5) is MSC's.
