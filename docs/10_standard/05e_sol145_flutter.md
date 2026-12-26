# SOL 145: flutter by the PK method

How sbeam runs MSC's flutter solution: what a deck needs, what is solved, how the roots
are listed and what is refused. The cards are in `02_card_reference.md` ("Flutter"), the
equations in `20_theory/07_flutter_pk.md`, the decisions in the design note
`25_notes/flutter_sol145_pk.md` (#149), the differences from MSC in
`12_deviation_register.md` §8. Code: `sbeam/solver/sol145.py`,
`sbeam/results/f06_sol145.py`; plots in `sbeam_tools/viewer/flutter_view.py`.

It is a check. Flutter clearance is solved in Flaps on the matrices sbeam exports
(`MODEXP` with `MKAERO1`); SOL 145 here has the PK method and nothing else.

## 1. What it solves

The roots p of the aeroelastic equation on the subcase's normal modes, at every
combination of density ratio, Mach number and velocity of the `FLUTTER` card:

```
[M_hh p² + (B_hh − ¼ρc̄V·Qᴵ_hh/k) p + (K_hh − ½ρV²·Qᴿ_hh)] u_h = 0,    k = (c̄/2V)·Im p
```

([MSC-AAUG-2021-3] Eq. 2-172, 2-173 p. 78). `Q_hh(M, k)` is the doublet lattice evaluated
at the reduced frequency of each root, not interpolated over a table; `c̄` is `AERO REFC`
and ρ is the density ratio × `AERO RHOREF`.

## 2. The deck

```
SOL 145
CEND
SUBCASE 1
  SPC = 1
  METHOD = 1            $ EIGRL: the modes
  SDAMPING = 16         $ TABDMP1 (optional)
  FMETHOD = 10          $ FLUTTER
BEGIN BULK
AERO, 0, , 1.83, 1.225
FLUTTER, 10, PK, 11, 12, 13
FLFACT, 11, 1.0                         $ density ratios
FLFACT, 12, 0.5                         $ Mach numbers
FLFACT, 13, 100.0, THRU, 200.0, 11      $ velocities
EIGRL, 1, , , 20
```

plus the structure, the `CAERO1` panels and their splines. Sample:
`sample/goland_wing/goland_wing_flutter.bdf`.

- **Modes.** Those of `METHOD`, with the subcase's `SPC`. `PARAM,LMODES` keeps the lowest
  of them. A mode the constraints leave free is a rigid-body mode: its stiffness is set to
  zero and it takes no structural damping. Convergence with the number of modes is the
  user's to check: on the BAH wing with a tail the flutter speed moves 2.8 % between 14
  modes and 24.
- **Damping.** `SDAMPING` → `TABDMP1`, viscous: `b = g·ω_n·m` for each mode, as SOL 146.
- **Looping.** Density ratio outermost, then Mach, then velocity ([MSC-AAUG-2021-3]
  Table 3-3 p. 135). One aerodynamic model is built per Mach. The velocities are solved
  and listed in ascending order, whatever their order on the `FLFACT`.
- **`MKAERO1`** may be in the deck, as MSC needs it. It is not used, and the report says so.
- **Cost.** One doublet-lattice solution per iteration of each oscillatory root at each
  speed: about four per root with the default `EPS`.

## 3. The roots at one speed

The steps are MSC's ([MSC-AAUG-2021-3] p. 79–81; `sol145.pk_roots`):

1. The equation is solved with the aerodynamics of k = 0: `Qᴿ(0)` is the steady matrix
   and `Qᴵ/k` is taken at k = 0.001. Its **real roots** are roots of the equation as they
   stand (divergence, or a rigid-body motion such as roll subsidence).
2. Each **oscillatory root** is iterated: the equation is solved again with the
   aerodynamics at the k of the root, until `|k − k_est| < EPS` (`EPS·k_est` at
   k_est ≥ 1). The roots are taken in order of frequency, each starting from its place in
   the solution that converged the one below.
3. Where the number of oscillatory roots changes between two estimates of k (a root has
   become real at that k, or two real roots an oscillation), the root nearest in frequency
   to the estimate is followed, and the next root sought is the one above it.
4. A root that has not converged in 50 solutions stops the run, naming the speed and the
   frequency. From the 26th solution the new estimate is averaged with the last. The run
   also stops where the equation has no oscillatory root at all at the k estimated for
   one: the root is lost to this iteration, and no list of roots without it is returned.

**Roots at zero.** A root with `|p|·c̄/2V < 1e-4` is a rigid-body root at zero: a free
aircraft's position in heave, or a motion in the plane of the lattice, which the air does
not restore. Such roots are counted and the count is printed; they are not listed. A
lattice with no in-plane force does not resolve motion that slow (a phugoid or a spiral
mode), so a small root of either sign there would mean nothing. The size of the floor
is explained in `20_theory/07_flutter_pk.md` §4.

## 4. The report

`<stem>.f06`. It opens with the bulk data the run read and did not use: the `MKAERO1`
table, a `TABDMP1` no `SDAMPING` selects (the run then has no structural damping), a
`FLUTTER` no subcase selects and any `FLFACT` it alone names (#153;
`02_card_reference.md`, "Cards a run does not use"). Then one block per subcase:

- the modes with their damping, and the notes (no `SDAMPING`, `MKAERO1` not used, `LMODES`);
- for each (density ratio, Mach): MSC's **flutter summary**, one table per POINT, with
  MSC's columns and number formats: `KFREQ`, `1./KFREQ`, `VELOCITY` (divided by
  `PARAM,VREF`), `DAMPING`, `FREQUENCY` in Hz, and the complex eigenvalue in rad/s;
- then the **crossings**: every speed at which a root's damping changes sign.

**POINT.** At each speed the roots are ordered real roots first (ascending), then by
frequency; POINT n is the n-th of that order. `FLUTTER NVALUE` limits the points printed.
A POINT is therefore not one mode followed over speed: where two roots pass each other in
frequency, or a root becomes real, the point numbers of the roots change, and a speed
with fewer roots has fewer points. The order is MSC's, but a root's number is MSC's only
where the two list the same roots below it: sbeam leaves out the roots at zero (§3) and
lists the stable real roots.

**Damping.** Positive when unstable. For an oscillatory root it is `g = 2·Re p/Im p`. For
a real root it is `p·c̄/(ln 2·V)`: the reciprocal of the distance, in chords, travelled to
half or double amplitude. That is the number MSC's summary prints, and half the `g` of
[MSC-AAUG-2021-3] Eq. 2-176 p. 79 (`20_theory/07_flutter_pk.md` §4 compares the forms).
The report states both definitions above the summary. A real root has `KFREQ` 0 and
`1./KFREQ` printed as `9.9999996E+24`.

**Crossings.** Roots are followed from one speed to the next by continuity of the
eigenvalue (`follow_branches`: the pairing with the least total |Δp|, real with real and
oscillatory with oscillatory). Where the damping of a followed root changes sign between
two listed speeds, the crossing speed and frequency are interpolated linearly in the
damping, as MSC's guide reads the flutter speed off its summary (example HA145B). The
kind is `FLUTTER`, or `DIVERGENCE` for a real root; the sense is `ONSET` (stable below)
or `END`. The accuracy is that of a straight line between two listed speeds: list them
closely near a crossing. A damping within 1e-9 of zero is no sign (a mode the air does
not load); a crossing is taken between the signed speeds on either side of it. A root already unstable where it is first listed has no crossing and is named
on its own line.

**Count of roots.** The real roots are those of the k = 0 solution and each oscillatory
root is at its own k, so a pair that is real with one set of aerodynamics and oscillatory
with the other is listed twice or not at all. Where the roots found at a speed (listed,
plus those at zero) do not number twice the modes, a line under the crossings names the
speed and the difference.

`<stem>_flutter.csv` holds every listed root (`10_export_schemas.md` §9). The viewer plots
damping and frequency against velocity from the same result (`06_viewer.md`).

## 5. Full-span models

sbeam is full span, so the antisymmetric modes are solved with the symmetric ones. They
do not couple through the air on a symmetric model, and each family has flutter points of
its own: a model MSC ran as a half model with `SYMXZ = 1` shows, in sbeam, the symmetric
points MSC found and the antisymmetric ones beside them.

## 6. Refused

`FLUTTER METHOD` other than `PK`; `SUPORT`; `IMETH` `S` or `TCUB`; a negative velocity (MSC's
request for an eigenvector); a density ratio or velocity not > 0; Mach ≥ 1; a value twice
in one `FLFACT`; a `PSTRIP` strip body; `LOAD`, `TRIM`, `DIVERG`, `MANVR`, `GUSTLF`,
`MODEXP` and the SOL 146 selectors in a SOL 145 subcase (a mass case, `MASSCASE` or
`MASSSET`, is acted on: the modes are of that mass, #157); `FLUTTER`, `FLFACT`,
`FMETHOD`, `PARAM,LMODES` and `PARAM,VREF` in any other solution.

## 7. Verification

Gates of the design note, in `tests/solver/test_sol145.py` and
`tests/results/test_f06_sol145.py`; the reference is the flutter summary MSC.NASTRAN wrote
for the BAH wing with a tail (`tests/integration/data/bah_plane_flutter.f06`).

| Gate | What is compared | Tolerance |
|---|---|---|
| G1 | `pk_roots` on MSC's own `QHH` and eigenvalues, with MSC's interpolation, against every oscillatory root MSC printed at Mach 0.2 (eight points, thirty speeds) | 2e-4 of \|p\| |
| G2 | V29's deck with `FLUTTER` and `FLFACT`, end to end, against MSC's flutter point for the model | 0.5 % in speed and frequency |
| G3 | The real roots MSC printed past divergence at Mach 0, and their damping | 1e-4 |
| G4 | The Goland wing against Flaps (`tests/integration/test_goland_flutter.py`) | 1 %; 2 % |
| G5 | The Goland flutter point against the state space of `RFAFIT` (`tests/solver/test_rfa.py`) | 0.5 % |
| G6 | The speed at which a real root crosses zero against the static eigenproblem `K φ = q·Q φ` | 1 % |
| G7 | MSC's summary rows and headings rebuilt character for character | exact |
