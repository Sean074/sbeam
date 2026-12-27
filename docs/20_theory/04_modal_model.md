# Concentrated mass, springs, the eigenproblem and the reduced modal model

`00_beam_methods.md` derives the `CBAR` element. This page derives what stands beside
it in a stick model of an airplane and what is made from the two: the `CONM2` mass
block, the `CBUSH` spring with its rigid links, the eigenproblem with motions
that carry no mass, and the reduced modal model that goes to sgear and Flaps. Behaviour,
fields and file layouts are in the guides (`10_standard/03_static_analysis.md`,
`04_modal_analysis.md`, `10_export_schemas.md` §7); this page holds the equations. Each
derivation is written out; where a vendor defines the convention the source is cited by
key (`00_sources.md`).

Throughout, $[r]_\times$ is the matrix of the cross product, $[r]_\times a = r \times a$,
and a grid's six degrees of freedom are ordered $(u, \theta)$: three translations, three
rotations, small.

## 1. A point rigidly offset from a grid

A point $P$ carried rigidly by a grid, at $r$ from it, moves with

$$
u_P = u + \theta \times r = u - [r]_\times\theta, \qquad \theta_P = \theta,
\qquad\text{that is}\qquad
\begin{Bmatrix} u_P \\ \theta_P \end{Bmatrix} = E(r)\begin{Bmatrix} u \\ \theta \end{Bmatrix},
\quad E(r) = \begin{bmatrix} I & -[r]_\times \\ 0 & I \end{bmatrix}.
\tag{1}
$$

By virtual work a force and moment $(F, M)$ applied at $P$ are $E^{T}(F, M)$ at the grid:
the same force, and the moment $M + r \times F$. Every offset on this page is Eq. (1)
used once for motion and once, transposed, for force. The spline's rigid attachment and
`RBE2` use the same relation.

## 2. The `CONM2` mass block

A `CONM2` is a rigid body of mass $m$ whose centre of gravity is at $r$ from its grid and
whose inertia about that centre is $I_c$. Its kinetic energy is that of the centre's
translation and of the rotation about it,

$$
T = \tfrac12 m\,\dot u_c\cdot\dot u_c + \tfrac12\,\dot\theta^{T} I_c\,\dot\theta,
\qquad \dot u_c = \dot u - [r]_\times\dot\theta ,
$$

and with $[r]_\times^{T} = -[r]_\times$ the mass matrix on the grid's degrees of freedom,
$T = \tfrac12\,\dot q^{T} M_c\,\dot q$, is

$$
M_c = E(r)^{T}\begin{bmatrix} mI & 0 \\ 0 & I_c \end{bmatrix}E(r)
= \begin{bmatrix} mI & -m[r]_\times \\ m[r]_\times & I_c + m\big(r\cdot r\,I - r\,r^{T}\big) \end{bmatrix}.
\tag{2}
$$

The lower right block is the parallel-axis theorem; the off-diagonal blocks couple a
translation of the grid to a moment about it. That coupling is what makes a bending
mode twist a wing whose mass centres lie off its elastic axis. It is lost when the
offset mass is hung on an `RBE3`, which interpolates each degree of freedom on its own
and does not apply Eq. (1) (`10_standard/04_modal_analysis.md`, RBE3 and Offset Mass):
give the offset on the `CONM2`.

The card gives the products of inertia themselves, $I_{21} = \int\rho\,x_1x_2\,dV$, and
the matrix takes them negated:

$$
I_c = \begin{bmatrix} I_{11} & -I_{21} & -I_{31} \\ -I_{21} & I_{22} & -I_{32} \\ -I_{31} & -I_{32} & I_{33} \end{bmatrix}
\tag{3}
$$

("the negative signs for the off-diagonal terms are supplied automatically",
[MSC-QRG-2024-1] CONM2 remark 5 p. 1416–1417). With a `CID`, $r$ and $I_c$ are given in
that system and rotated to basic, $r \to Rr$, $I_c \to R\,I_c R^{T}$, before Eq. (2).

Held by `tests/assembly/test_conm2_products_of_inertia.py` (one `CONM2` against the point
masses it stands for, in basic and in a rotated system) and the verification cases V8
and V12.

## 3. The `CBUSH` spring

A `CBUSH` is six uncoupled springs, $k = \mathrm{diag}(K_1 \dots K_6)$, three in
translation and three in rotation, in the element's own axes. With $R$ the rotation
whose rows are those axes in basic ([MSC-QRG-2024-1] CBUSH remarks 3 to 6 p. 1347) and
$T = \mathrm{diag}(R, R)$, a spring between two coincident grids $A$ and $B$ stores the
energy $\tfrac12\,\Delta^{T}k\,\Delta$ of their relative motion $\Delta = T(q_B - q_A)$:

$$
K_{AB} = \begin{bmatrix} T^{T}kT & -T^{T}kT \\ -T^{T}kT & T^{T}kT \end{bmatrix}.
\tag{4}
$$

When the grids are not coincident the spring sits at a point $P = x_A + S\,(x_B - x_A)$
of the line between them (field `S`; [MSC-QRG-2024-1] Fig. 9-20 p. 1348) and "internal
rigid links connect the bush location to the grid locations" (remark 11 p. 1349). The
spring sees the relative motion of the two link ends, each given by Eq. (1):

$$
K = \mathbf{E}^{T} K_{AB}\,\mathbf{E}, \qquad
\mathbf{E} = \begin{bmatrix} E(P - x_A) & 0 \\ 0 & E(P - x_B) \end{bmatrix}.
\tag{5}
$$

A rigid motion of the pair moves both link ends identically, so $\Delta = 0$ and
$K\,q_{rigid} = 0$: the element puts no force on a structure that moves without
straining. Eq. (4) alone does not have this property for separated grids: a rotation
of the pair would stretch a translational spring whose ends are apart. A grounded
`CBUSH` has one grid and the matrix $T^{T}kT$.

Held by `tests/assembly/test_cbush_rigid_link.py` (every rigid motion gives no force;
a lateral spring against a hand-derived matrix; two masses on a spring against their
closed-form frequencies) and `tests/assembly/test_cbush.py`.

## 4. The eigenproblem, and motions with no mass

Free vibration of the constrained model is $K\phi = \omega^2 M\phi$ on the free degrees
of freedom, with $K$ and $M$ symmetric. With the consistent mass of the beam page, $M$
is positive definite and the problem is solved as it stands.

A loads model often has no density on its beams and all its mass in `CONM2`s. Then some
motions $n$ of the model move no mass, $Mn = 0$, and $M$ is singular. They are of two kinds:

- **One degree of freedom.** Every degree of freedom of a grid with no `CONM2`, and the
  rotations of a `CONM2` with neither inertia nor offset: a zero row of $M$.
- **A direction.** A `CONM2` with an offset $r$ and no inertia is a point mass. By Eq. (1)
  the point stands still when the grid turns by $\theta$ and moves by $u = [r]_\times\theta$,
  so the three motions $n = ([r]_\times\theta, \theta)$ carry no mass: put into Eq. (2) with
  $I_c = 0$ they give $M_c\,n = 0$. The block has rank 3, and none of its rows need be zero.

Let the columns of $N$ span the massless motions and those of $R$ complete them to a basis,
$\phi = Ra + Nb$. Since $MN = 0$, multiplying the eigenproblem by $N^{T}$ leaves no inertia
term at any frequency:

$$
b = -\big(N^{T}KN\big)^{-1}N^{T}KR\,a, \qquad
\phi = T a, \quad T = R - N\big(N^{T}KN\big)^{-1}N^{T}KR, \qquad
\big(T^{T}KT\big)\,a = \omega^2\big(R^{T}MR\big)\,a .
\tag{6}
$$

When every massless motion is one degree of freedom, $N$ and $R$ are columns of the unit
matrix and Eq. (6) is the partitioned form, with $o$ the massless degrees of freedom and
$m$ the others: $\phi_o = -K_{oo}^{-1}K_{om}\,\phi_m$ and
$(K_{mm} - K_{mo}K_{oo}^{-1}K_{om})\,\phi_m = \omega^2 M_{mm}\,\phi_m$.

This is static condensation, and here it is exact: Guyan's reduction is the same
transformation applied to degrees of freedom that do have mass, where it neglects their
inertia. The reduced problem has a positive definite mass matrix and as many modes as $M$
has rank; a model cannot have more.

The rank is read block by block, after each degree of freedom is scaled by
$1/\sqrt{s}$, where $s$ is the largest mass of the three translations, or of the three
rotations, of its grid. Translations and rotations have different units, and an unscaled
eigenvalue of $M$ would be small or large according to the length unit of the deck.

The scale is not the degree of freedom's own diagonal. With $r = (10,\ 0.001,\ 0)$ the
inertia about axis 1 is $10^{-8}$ of the other two, and its row holds products with them.
Scaling its diagonal to one would magnify the round-off of those products until it looked
like mass, or like negative mass. For the same reason $s$ is taken before the rigid links
are reduced, from $|T|^{T}|M|\,|T|$ with $T$ their transformation: a link that takes an
offset mass back to its master leaves a diagonal that is all round-off. A massless motion
has a scaled eigenvalue near machine precision, whatever the offsets and the units.

$N^{T}KN$ is scaled in the same way, by the diagonal of $|N|^{T}|K|\,|N|$: the stiffness of
each massless motion before its terms cancel. A mechanism is such a cancellation.

Two things follow from Eq. (6).

- **$N^{T}KN$ must be invertible.** If a massless motion has no stiffness either, Eq. (6)
  has no solution: the motion has neither a restoring force nor inertia, and its frequency
  is undefined. Examples are the twist of a beam that has no torsional restraint and no
  rotary inertia, and the spin of a free model about a line that holds all its point
  masses. sbeam refuses the model and names the grids and components.
- **A small mass is not a substitute.** Giving the massless motions a mass
  $\varepsilon$ makes them modes of frequency of order $1/\sqrt\varepsilon$. A dense symmetric
  eigensolver resolves each eigenvalue to about machine precision times the largest, so
  those modes destroy the digits of the lowest ones. The modal guide records what was
  lost before the condensation was introduced.

The modes are scaled to unit generalized mass, $\phi_i^{T}M\phi_j = \delta_{ij}$, so that
$\phi_i^{T}K\phi_j = \omega_i^2\,\delta_{ij}$, unless `NORM = MAX` is asked for.

Held by `TestMasslessDofsCondensed`, `TestMasslessDirectionCondensed` and `TestSmallOffsetComponent` (`tests/solver/test_sol103.py`), `TestBeamVibTipMass`
(`tests/integration/test_sample_verification.py`) and V28 (the BAH wing against MSC's printed modes).

## 5. The reduced modal model

Take the first $n$ modes as the columns of $\Phi$ and write the motion as $u = \Phi q$.
Substituting into the equations of motion and multiplying by $\Phi^{T}$ gives $n$
equations in the generalized coordinates $q$:

$$
M_{hh}\,\ddot q + K_{hh}\,q = \Phi^{T} f(t), \qquad
M_{hh} = \Phi^{T}M\Phi, \quad K_{hh} = \Phi^{T}K\Phi .
\tag{7}
$$

With mass-normalised modes $M_{hh} = I$ and $K_{hh} = \mathrm{diag}(\omega_i^2)$. The
export forms both products explicitly and writes what it finds, so a consumer can check
the two properties instead of assuming them. No damping matrix is written: structural
damping is the consumer's to add.

A consumer needs the modes only where it applies loads and reads motion. `PHIA` holds
them on the whole analysis set; `PHIX` holds them at the grids of the `MODEXP` set, six
rows a grid, in basic axes. A force $F$ at one of those grids enters Eq. (7) as
$\Phi_x^{T}F$ and the grid's motion is $\Phi_x q$, which is what a consumer that
attaches something at interface grids needs (sgear's landing gear). Aerodynamic forces enter as $q_\infty\,Q_{hh}(M,k)\,q$ with the matrix of
`03_unsteady_aerodynamics.md` §10, which is projected on the same $\Phi$.

**Truncation.** Eq. (7) with $n$ modes is exact for motion that those modes span and
approximate otherwise. The static part of what the dropped modes would carry is not
added: sbeam computes no residual vectors. For recovered internal loads the remedy is
the mode-acceleration method (`01_aeroelastics_theory.md` §6.2); for flutter and landing
the remedy is enough modes, and the number is the user's to converge.

**Rigid-body modes.** A free model has six modes of zero frequency. Any combination of
them is again a mode, and an eigensolver returns an arbitrary one. The export replaces
them by the geometric rigid motions about the centre of gravity, the columns of $R$
(three translations and three rotations, each built with Eq. (1)), made orthonormal in
the mass:

$$
\Phi_R = R\,\big(R^{T}MR\big)^{-1/2}, \qquad
\Phi_R^{T}M\,\Phi_R = \big(R^{T}MR\big)^{-1/2}\big(R^{T}MR\big)\big(R^{T}MR\big)^{-1/2} = I .
\tag{8}
$$

The inverse square root is the symmetric one, so the six vectors are treated alike and
none is taken first. About the centre of gravity the first moments of mass vanish, so
$R^{T}MR$ has no coupling between translation and rotation and the three translations
stay pure; the rotations are mixed only by products of inertia. Since $KR = 0$, the rigid
block of $K_{hh}$ is zero, and the elastic modes are orthogonal to $\Phi_R$ in the mass
because they are orthogonal to every rigid motion. The replacement is made only for a
model with no constraint and exactly six such modes; a partly restrained model keeps
the eigensolver's.

Held by `tests/results/test_modal_export.py` (`test_g3_rigid_modes_are_geometric`,
`test_g3_generalized_matrices`, `test_g3_phix_is_the_set_rows`; the Goland wing against the modes Flaps prints) and
`tests/compat/test_op4_roundtrip.py`.
