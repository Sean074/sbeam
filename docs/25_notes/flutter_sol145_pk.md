# SOL 145 flutter by the PK method (#149)

**Status:** SHIPPED 2026-12-25 after the independent review; departures from this text and the review's open findings are in #152. AGREED 2026-12-25 by the developer (Q1 to Q6 ruled in §6). Wanted by the ruling on
`rfa_state_space.md` Q6: a limited flutter solver shipped in sbeam; Flaps stays the tool for
anything beyond it.

## 1. What MSC and ZAERO do (SB-3)

| | MSC NASTRAN | ZAERO |
|---|---|---|
| Equation | `[M p² + (B − ¼ρc̄V·Qᴵ/k)p + (K − ½ρV²·Qᴿ)]u = 0`, all terms real; `k = (c̄/2V)·Im p` ([MSC-AAUG-2021-3] Eq. 2-172, 2-173 p. 78) | Its flutter module was not read for this note (no ZAERO card is taken). The state-space route of its ASE module is #147 |
| Solution | Real 2n × 2n matrix (Eq. 2-174, 2-175 p. 79); real roots taken at k = 0; each oscillatory root iterated on k until `|k − k_est| < EPS` (< EPS·k_est above 1), roots ordered by frequency, the next mode started from the last converged set (Eq. 2-177 to 2-182 p. 80–81) | — |
| Q between table points | Linear in k by default, or termwise cubic (`FLUTTER IMETH`; [MSC-QRG-2024-1] p. 1833 remark 6); `Qᴵ/k` extrapolated to k = 0 (AAUG p. 80) | — |
| Methods | K, KE, PK, PKNL, PKS, PKNLS (QRG p. 1832) | — |
| Cards | `FLUTTER` (p. 1832), `FLFACT` (p. 1817), case control `FMETHOD` (p. 380), `MKAERO1`, `PARAM,LMODES`, `PARAM,VREF` | — |
| Looping | PK: every combination of density ratio, Mach and velocity (QRG p. 1833 remark 7); density = DENS·RHOREF (remark 2) | — |
| Output | Flutter summary per mode ("POINT"): KFREQ, 1/KFREQ, VELOCITY, DAMPING `g = 2γ`, FREQUENCY, COMPLEX EIGENVALUE; a real root's damping is Eq. 2-176 p. 79. No flutter speed is printed: the user interpolates (AAUG HA145B text) | — |

## 2. Scope

| In | Out |
|---|---|
| SOL 145, `FLUTTER METHOD = PK`, `FLFACT` (list and `THRU` forms), `FMETHOD` | K, KE, PKNL, PKS, PKNLS: refused by name |
| Normal modes of the subcase (`METHOD`, `SPC`, `PARAM,LMODES`); modal damping by `SDAMPING` and `TABDMP1` as SOL 146 reads them | Eigenvectors at a flutter point (a negative velocity on `FLFACT`: refused); flutter sensitivity; control systems; `EPOINT`, `DMIG`, `TF` |
| Real roots (divergence) and oscillatory roots; the flutter summary in MSC's layout | PNG output and printer plots in the f06 (MSC's `XYPLOT` requests are not read) |
| A table of crossings after the summary: each speed at which a root's damping changes sign, by linear interpolation between the listed speeds (an sbeam addition; MSC leaves it to the user) | Matched-point iteration with an atmosphere: the deck gives density, Mach and speed, as in MSC |
| `<stem>_flutter.csv`: the summary's columns for every point; V-g and V-f plots in the viewer, drawn by `sbeam_tools` from the result | |

## 3. Decisions (proposed)

| # | Decision |
|---|---|
| D1 | Eq. 2-172 to 2-175 as printed; `g = 2·Re p/Im p`; a real root's damping by Eq. 2-176 |
| D2 | **Q is the doublet lattice evaluated at each iterated k**, not interpolated over `MKAERO1` (the ruling of `dynamic_gust_sol146.md` Q3, same reason). `MKAERO1` is optional and unused, as in SOL 146. `IMETH` must be blank or `L`; that sbeam does not interpolate is a registered deviation. `Qᴵ/k` at k = 0 is taken at k = 0.001, as #147's slope |
| D3 | MSC's iteration and its ordering by frequency for the summary (so POINT n is MSC's POINT n); `EPS` read, default 1e-3; an iteration that does not converge in 50 steps is an error naming speed and mode (rule 9) |
| D4 | `FLFACT`: list form and `THRU` with `FMID` (QRG p. 1817 remark 4); velocities > 0. `NVALUE` read; `OMAX` is a PKS field: refused. `PARAM,VREF` divides the printed velocity |
| D5 | One aerodynamic model per Mach of the Mach `FLFACT` (`AeroCache`); refused as in the GAF export: strip bodies, Mach ≥ 1 |
| D6 | `sbeam/solver/sol145.py`; f06 block in `results/f06_sol145.py`; the p-k iteration of `tests/integration/test_goland_flutter.py` is replaced by the shipped solver |
| D7 | `CLAUDE.md` scope line: SOL 145 by the PK method in scope; Flaps remains the reference for everything else. `README.md`, guide `05e_sol145_flutter.md`, theory `07_flutter_pk.md`, card reference, export schemas, deviation register |

## 4. Study (2026-12-25; scratch scripts, to be reproduced by the gates)

The public pyNastran model `bah_plane` (BAH wing with a tail), which V29 rebuilds full-span
and on which sbeam's Q_hh equals MSC's `QHH` to 1e-4, has an MSC.NASTRAN f06 with PK flutter
summaries (`bah_plane_qhh.f06`, Mach 0.2, sea level, 30 speeds from 30 to 450 m/s). MSC's
POINT 4 crosses zero damping between 392.07 (g = −0.00149) and 406.55 (g = +0.00952):
**394.03 m/s at 3.178 Hz**, interpolated as MSC's guide does.

| Run | Flutter speed | Against MSC |
|---|---|---|
| A p-k iteration on MSC's own `QHH` (linear in k) and MSC's ten eigenvalues | 392.97 | −0.27 % |
| sbeam's Q at the iterated k, the symmetric modes to 22.2 Hz (MSC's eight) | 394.30, 3.178 Hz | +0.07 % |
| The same, Q linear on MSC's k list | 393.43 | −0.15 % |
| sbeam's Q, all modes to 54 Hz | 382.82, 3.206 Hz | −2.8 % |

The last row is mode convergence of the model, not a difference between programs: MSC's
deck keeps eight modes and two residual vectors. Along POINT 3, 4 and 6 the first run is
within 0.7 % in frequency and 0.005 in g of the printed summary at every speed from 175 m/s
(worst: POINT 3 at 450 m/s, 2.534 against 2.519 Hz). The remainder is not explained yet:
the deck's `TABDMP1` and MSC's interpolation are the candidates, to be settled before G1 is set.

## 5. Gates

| # | Gate | Expected | Tolerance |
|---|---|---|---|
| G1 | The shipped solver on MSC's own matrices (`bah_plane_qhh.op4`, eigenvalues printed in the f06), Q linear in k: POINT 3, 4, 6 of the printed summary, 175 to 450 m/s | f within 0.7 %, g within 0.005 (to be tightened once explained, rule 7) | 1 %; 0.006 |
| G2 | End to end on V29 with `FLUTTER`/`FLFACT`, modes to 22.2 Hz: crossing speed and frequency against MSC's printed 394.03 m/s, 3.178 Hz | +0.07 %, 0.0 % | 0.5 % |
| G3 | A real root: the damping MSC prints for POINT 1 at Mach 0 (g = 3.146e-4 at 4774.3 m/s), on MSC's matrices | to be measured | 1 % |
| G4 | Goland wing against Flaps through the shipped solver (the #145 numbers) | as `test_goland_flutter.py` now | 1 %, 2 % |
| G5 | Goland flutter point against the state space of #147 | 148.63 against 148.77 m/s | 0.5 % |
| G6 | Divergence: the speed at which a real root crosses, against `SOL 144 DIVERG` on the same model (direct, no modes) | equal with modes converged | 1 % |
| G7 | Field dispositions, refusals, f06 layout against MSC's printed block (column for column) | — | exact text |

## 6. Questions

| # | Question | Recommendation and ruling |
|---|---|---|
| Q1 | Q exact at each iterated k (D2), or interpolated over `MKAERO1` as MSC does? | Exact: 0.2 % apart on the BAH plane, no table to choose, and the choice already made for SOL 146. Cost: one aerodynamic solve per iteration (about 5 per root per speed). **Ruled: exact** |
| Q2 | PK only, or PKNL as well (ordered density, Mach, speed triples: the natural form for points along a flight envelope)? | PK only now (rule 10); PKNL is a loop change if a consumer asks. **Ruled: PK only** |
| Q3 | The crossings table (flutter and divergence speeds, interpolated) after MSC's summary? | Yes: it is what the user wants from the run, and MSC makes them read it off. **Ruled: yes** |
| Q4 | Mode following: MSC's ordering by frequency, which swaps POINT numbers where two roots cross, or tracking by eigenvector? | MSC's ordering in the summary, so that it can be laid beside an MSC f06; the crossings table does not depend on it. **Ruled: MSC's ordering** |
| Q5 | Does the release need the viewer to plot V-g and V-f, or is the text report enough? | **Ruled: V-g and V-f plots in the viewer and a CSV of the curves from the solver, in this item; no PNG, no printer plots** |
| Q6 | Wording of the scope line in `CLAUDE.md` | "SOL 145 by the PK method (a check; flutter clearance is solved in Flaps)". **Ruled: agreed; `README.md` and the other documents updated with it** |
