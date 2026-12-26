# SOL 146: dynamic response to a gust

How sbeam runs MSC's dynamic aeroelastic response for a gust: what a deck needs, what
is solved, what the report holds and what is refused. The cards are in
`02_card_reference.md` ("Dynamic gust response"), the equations in
`20_theory/05_dynamic_gust.md`, the decisions in the design note
`25_notes/dynamic_gust_sol146.md` (#16), the differences from MSC in
`12_deviation_register.md`. Code: `sbeam/solver/sol146.py`,
`sbeam/results/f06_sol146.py`; gust column in `sbeam/aero/unsteady.py`.

## 1. What it solves

The response of the aircraft's normal modes to a one-dimensional gust, in the frequency
domain, with doublet-lattice aerodynamics computed at every analysis frequency:

```
[−ω²M_hh + iωB_hh + K_hh − q·Q_hh(M, k)]·u_h = q·w_g·PP(ω)·Q_hj·w_j(ω)
```

([MSC-AAUG-2021-3] Eq. 2-183, 2-185 p. 82–83). One subcase is one of three analyses,
chosen by the cards it selects:

| Subcase selects | Analysis | Result |
|---|---|---|
| `DLOAD` → `TLOAD1`, and `TSTEP` | Discrete gust by the Fourier method | Time histories of the monitor loads, and their envelope |
| `DLOAD` → `RLOAD1` | Harmonic gust | Frequency response of the monitor loads |
| `DLOAD` → `RLOAD1`, and `RANDOM` → `RANDPS` | Continuous turbulence | RMS, N₀ and PSD of each load; correlation coefficients between monitor loads |

## 2. The deck

```
SOL 146
CEND
SUBCASE 1
  SPC = 1
  METHOD = 1            $ EIGRL: the modes of the response
  SDAMPING = 16         $ TABDMP1 (optional)
  GUST = 10             $ GUST
  DLOAD = 11            $ the TLOAD1 or RLOAD1 the GUST card names
  FREQUENCY = 12        $ FREQ1
  TSTEP = 13            $ with a TLOAD1
BEGIN BULK
PARAM, Q, 6125.0
PARAM, MACH, 0.0
AERO, 0, 100.0, 1.83, 1.225
GUST, 10, 11, 0.05, -5.0, 100.0
TLOAD1, 11, 14, , , 15
DAREA, 14, 1, 3, 0.0
TABLED1, 15
+, 0.0, 0.0, 0.1, 0.5, 0.2, 0.0, 0.3, 0.0, ENDT
FREQ1, 12, 0.25, 0.25, 67
TSTEP, 13, 400, 0.01
TABDMP1, 16
+, 0.0, 0.03, 100.0, 0.03, ENDT
```

plus the structure, the `CAERO1` panels and splines of any aeroelastic deck, and at least
one `MONPNT1` or `MONSECT`: SOL 146 has no default output ([MSC-AAUG-2021-3] p. 646),
and a deck with no monitor is refused because nothing would be printed.

- **Flight condition.** `PARAM,Q`, `PARAM,MACH` and `AERO VELOCITY`, all required;
  `GUST V` must equal `AERO VELOCITY`. The dynamic pressure is `PARAM,Q`; a warning is
  given when it differs from ½·RHOREF·VELOCITY² by more than 0.5 %.
- **Modes.** The subcase's `SPC` and `METHOD`, as in SOL 103. A free aircraft keeps its
  rigid-body modes: `SUPORT` is refused in this solution. A mode is a rigid-body mode
  when its shape is a rigid motion, whatever its computed frequency. Keep enough modes
  for the loads to converge (§5). `MKAERO1` is not needed and, when present, is not
  used.
- **Gust direction.** The z axis of the aerodynamic coordinate system, `AERO ACSID`.
  Blank or 0 is a vertical gust along basic +z. For a lateral gust name a `CORD2R` whose
  x axis is basic +x and whose z axis is basic y. `GUST X0` is then measured from that
  system's origin.
- **Gust size.** The gust angle (gust velocity over flight speed) at the reference point
  is `WG` times the `TLOAD1` table, or times `C(f) + i·D(f)` of the `RLOAD1`.
- **Mass.** The mass case of the subcase (`MASSCASE` or `MASSSET`; the base mass without
  one): the modes and the inertia loads are of that mass (#157). `LOAD`, `TRIM`,
  `DIVERG`, `MANVR`, `GUSTLF` and `MODEXP` are refused in a SOL 146 subcase.

Every fault of every subcase is listed before anything is solved
(`solver/precheck.py`), as for SOL 144.

## 3. Discrete gust

The `TLOAD1` table is the gust's time function at the reference point, repeated with
period 1/DF of the `FREQ1`. The frequencies must be the harmonics of that period:
`F1 = DF` (or 0, which is read as the same list; the term at f = 0 is never solved).
The response is the Fourier series on them, and every response is zero at t = 0.

The rules, each from [MSC-AAUG-2021-3] p. 84 unless marked:

| Rule | If broken |
|---|---|
| The system is stable (below its flutter and divergence speeds) | Not checked. The response does not decay, and the decay warning below is the only sign |
| The gust ends inside the period: the table is zero at t = 1/DF and after | Refused |
| `TSTEP` ends at or before t = 1/DF | Refused |
| `X0` is upstream of every aerodynamic control point, so nothing has happened at t = 0 (sbeam's rule) | Refused |
| The response has decayed by the end of the period | Warning, and the measure is printed: the movement of the worst load over the last tenth of the period, as a fraction of its range; the limit is 1 % |
| The top frequency covers the gust's content | Printed: the largest gust harmonic in the top tenth of the list over the largest of all. Warning above 10 % |

Choose DF from the slowest decay (a lightly damped first mode, or the plunge response of
a free aircraft, needs a long period) and NDF from the gust's shortest time scale and
the highest mode that matters. The doublet lattice has its own limit on the reduced
frequency (`20_theory/03_unsteady_aerodynamics.md` §12): a warning is given when the
top analysis frequency is above k = REFC/(4Δx) for a panel, the rule of `MKAERO1`, and
the report prints the range of k.

**Displacement of a free aircraft.** The Fourier method is periodic and has no term at
f = 0, so a rigid-body displacement returns to zero over the period, where the aircraft
in fact keeps the displacement the gust gave it. Accelerations and loads, which are what
this solution prints, are not affected. The modal displacement history of a rigid-body
mode in `Sol146Result` is therefore not the motion of the aircraft; the state space of
`RFAFIT` (`20_theory/06_rational_function_fit.md`) gives it.

## 4. Harmonic gust and turbulence

With an `RLOAD1` the list of frequencies is free. f = 0 is solved on a restrained
structure and refused when the model has a rigid-body mode.

With `RANDOM`, the `RANDPS` entry of the subcase (J = K = the subcase ID) gives the gust
spectrum, `X` times a `TABRNDG` or `TABRND1`. For a result in load per unit of gust
velocity give the harmonic gust a unit velocity, `WG = 1/V` ([MSC-QRG-2024-1] p. 1917,
remark 3), and the spectrum its RMS velocity. RMS and N₀ are integrals over the analysis
frequencies with the spectrum straight between them and zero outside them
([MSC-AAUG-2021-3] Eq. 2-199 to 2-203 p. 88): the list must start below the knee of the
gust spectrum, about U/(2π·1.339·L) for von Kármán's, and `FREQ1` spaces it evenly. The
report prints the RMS of the input over the same list, to be compared with the RMS
asked for.

## 5. Loads

Every `MONPNT1` and every `MONSECT` station of the deck is a load channel, with the
frames, reference points and signs they have in SOL 144 (`09_conventions.md` §9). Loads
are found by summation of forces: aerodynamic (motion and gust), inertia, modal damping
and, at a restrained grid, the support reaction, which is that of the structure carrying
those forces statically, so that forces and reactions balance whatever the number of
modes. A monitor that includes a restrained grid needs every rigid-body mode among the
modes kept. A monitor over aerodynamic boxes
(`AECOMP` of `AELIST` or `CAERO`) is the aerodynamic load alone; one over grids
(`AECOMP` of `SET1`, printed as MONPNT3) is the net load of those grids. Section cuts
are the net internal load at each station.

**Mode convergence.** Summation of forces does not replace the modes left out: the load
of the elastic deformation needs the modes that carry it. On the Goland sample, 8 modes
give a peak root shear 17 % below 16 modes, and 16 are within 1 % of 64. Raise
`EIGRL ND` until the loads stop moving.

Element forces, stresses, displacements and SPC forces are not printed in SOL 146; a
request for one gives a warning.

## 6. The report

The `.f06` opens with the bulk data the run read and did not use, when there is any: the
`MKAERO1` table, a `TABDMP1` no `SDAMPING` selects, a `FREQ1`, `TSTEP`, `GUST` or
`RANDPS` no subcase selects (#153; `02_card_reference.md`, "Cards a run does not use").
Then one block per subcase:

| Part | Holds |
|---|---|
| Flight condition and gust | Mach, q, V, REFC; gust direction and reference point in basic axes; the analysis frequencies and the range of k |
| Modes | Frequency and damping coefficient g of each mode; a rigid-body mode is marked |
| Notes | Damping taken outside its table; the decay warning |
| Discrete gust | Period and output times; the decay measure and the spectrum measure; the envelope of each load (max, min and their times); the time history of each monitor point with the gust angle |
| Harmonic gust | The peak magnitude of each load over the frequencies, its phase and frequency |
| Turbulence | The input spectrum's RMS and N₀; RMS and N₀ of each load; the correlation coefficients of the monitor loads that are not zero |

A value that is round-off against the largest of its table is written as zero (#126).
From Python, `Sol146Result` holds everything printed and the transfer functions behind
it (`11_python_api.md`). The viewer runs a SOL 146 deck and shows
each subcase's report as text, with the f06 export; it has no plots of the response,
and its case-control editor carries the six SOL 146 selectors unchanged.

## 7. Verification

Gates G1 to G8 of the design note; decks `tests/integration/bdf/v30_goland_gust.bdf` and
`v31_goland_turbulence.bdf`; tests `tests/aero/test_gust_column.py`,
`tests/solver/test_sol146.py`, `tests/parser/test_sol146_cards.py`. The table of what
each is checked against is in `00_program_overview.md`. G6, MSC's printed example
HA146C, is not met: its model uses `GENEL`, `CMASS2`, `CONM1`, `CELAS2` and `MPC`, which
sbeam does not read. No result of this solution is checked against a number printed by
MSC or ZAERO.
