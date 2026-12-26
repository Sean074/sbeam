# Export Schemas — the CSV and load-BDF contract

**Authoritative single source for every file the solver writes besides the f06** (#31,
2026-10-24). The architecture boundary (`00_program_overview.md`, Architecture) makes these
files the seam between `sbeam/` and the post-processing toolchain, so their shape is a
public interface: a column rename, a dtype change or a reordering is a **breaking change**
under `08_release_process.md` §1, exactly like the f06 layout. The headers below are held
by `tests/results/test_export_schema.py`, which asserts the module constants in
`sbeam/results/load_export.py`, the first line of every written file, and that every
column named here is named in this guide.

Solver guides describe *what* each file contains (`05c_sol144_maneuver.md`); this guide
owns the *contract*: names, order, types, sentinels and ordering.

---

## 1. Files and when they are written

All files are written next to the input by `sbeam/main.py`, as `<stem>.<name>`.

| File | Writer (`sbeam/results/`) | Written when |
|------|---------------------------|--------------|
| `aero_loads.bdf` | `load_export.write_aero_load_cards` | any SOL 144 `TRIM` subcase |
| `maneuver_loads.bdf` | `load_export.write_maneuver_load_cards` | any `TRIM` subcase |
| `monitor_loads.csv` | `load_export.write_monitor_csv` | a `TRIM` subcase has `MONPNT1`/`MONPNT3` |
| `section_loads.csv` | `load_export.write_section_loads_csv` | a `TRIM` subcase has `MONSECT` |
| `mldprnt.txt` | `maneuver_output.write_maneuver_outputs` | any `MANVR` subcase (fixed-width text, not a CSV; columns in `05c` §MANPRNT) |
| `maneuver_qs_loads.bdf` | `maneuver_output.write_maneuver_outputs` | any `MANVR` subcase |
| `maneuver_monitor_loads.csv`, `maneuver_monitor_envelope.csv` | `load_export.write_maneuver_monitor_csv`, `..._envelope_csv` | an `MANVR` subcase has monitor points |
| `maneuver_section_loads.csv`, `maneuver_section_envelope.csv` | `load_export.write_maneuver_section_loads_csv`, `..._envelope_csv` | an `MANVR` subcase has `MONSECT` |

| `<stem>.op4`, `<stem>_dofmap.csv`, `<stem>.uf` | `modal_export.export_modal_model` | a SOL 103 subcase has `MODEXP` (§7). With MODEXP in several subcases the stem gains `_sc<id>` |
| `<stem>_qhh.csv`, and `QHHL` inside `<stem>.op4` | `modal_export.write_qhh_csv`, `write_op4` | the deck of that subcase has `MKAERO1` (§7) |
| `<stem>_rfa.csv`, and the fit's matrices inside `<stem>.op4` | `modal_export.write_rfa_csv`, `rfa_matrices` | the deck of that subcase has `RFAFIT` (§8) |
| `<stem>_flutter.csv` | `f06_sol145.write_flutter_csv` | the deck is SOL 145 (§9) |

The viewer's download buttons call the `build_*_text` twin of each maneuver writer, so a
downloaded file is byte-identical to the CLI's. SOL 101/103 write the f06 only, unless a
SOL 103 subcase asks for MODEXP.

---

## 2. Common CSV conventions

| Rule | Contract |
|------|----------|
| Encoding / dialect | `csv.writer` defaults: comma, `\n` line ends, no quoting unless a label needs it, UTF-8 |
| Header | Exactly one header row, the lists in §3; no comment lines, no units row |
| **Identity block** | Every file starts `case, massset, mass_case` (static) or `case, mloads, massset, mass_case` (transient). `case` is the subcase id, `mloads` the `MANVR` SID |
| **`massset`** | **Always an integer.** `0` = the subcase selects no mass case (baseline); otherwise the `MASSCASE` SID or the MSC `MASSSET` ID (#102; the two share one ID space). Never empty, so the column keeps one dtype whether or not a run (or a concatenation of runs) contains a baseline case. Constant `BASELINE_MASSCASE` in `load_export.py` |
| `mass_case` | The mass-case label: `BASELINE` for `massset = 0`, else the `MASSCASE` label, or `MASSSET <ID>` for an MSC combination |
| Reals | `%.6E` (e.g. `-1.234567E+03`); the `parity` column is `%g` |
| Integers | ids, `cid`, `axes`, `sample`, `n_members`, `n_samples`, `comp_index`, `*_sample` |
| Flags | `whole_airplane`, `half_model`, `critical` are `0` / `1` |
| **Residuals** | A value below `NOISE_FLOOR` times the largest value of its kind (force, moment) in its block is written as `0.000000E+00`: a result that is zero by symmetry is written as zero, not as its round-off residual. The block of a CSV is every monitor, or every station, of the subcase, and of a transient every sample; an envelope is reduced from the samples so written, so a component that is zero throughout reports sample 1. The same rule holds for the load BDFs and the f06. Owner, the floor and its reason, and what is not treated: `sbeam/results/noise.py` |
| Empty cell | Only `dc*_ds` at the first station of a cut (no backward difference exists). Never `nan` |
| Row order | Cases in **case-control order** (not sorted, not necessarily contiguous); within a case monitors / cuts sorted by name; stations in `MONSECT` order; samples ascending (`sample` is **1-based**, matching the f06 `SAMPLE` column); envelope rows per name then per component. Consumers must key on the identity columns, never on row position |
| Empty cases | A subcase with nothing to report contributes no rows (the file may hold only the header) |

---

## 3. CSV headers

### 3.1 `monitor_loads.csv` — `_MONITOR_CSV_HEADER`

`case`, `massset`, `mass_case`, `name`, `type`, `label`, `axes`, `cid`, `x_ref`, `y_ref`,
`z_ref`, `Fx`, `Fy`, `Fz`, `Mx`, `My`, `Mz`, `Fz_aero`, `Fz_inertia`, `Fz_react`,
`Fz_applied`, `parity`, `whole_airplane`

One row per monitor per `TRIM` subcase. `type` is `MONPNT1` (aerodynamic: an MSC MONPNT1 on
an AELIST AECOMP) or `MONPNT3` (structural: an MSC MONPNT1 on a SET1 AECOMP — the name of
sbeam's pre-#86 card, kept so the schema did not change; MSC's naming is #103); `Fx..Mz` are the
six totals in the monitor's `cid` frame about (`x_ref`, `y_ref`, `z_ref`); `Fz_*` is the
diagnostic split (`MONPNT1` reports `0.0` for inertia, reaction and applied; `Fz_applied`
is the subcase's applied `LOAD` set, `0.0` when the subcase selected none — #6,
2026-10-24); `parity` is the half-model factor applied and `whole_airplane` whether it was
applied. Physics:
`05c_sol144_maneuver.md` "Output (MON4)".

### 3.2 `section_loads.csv` — `_SECTION_LOADS_CSV_HEADER`

`case`, `massset`, `mass_case`, then the shared **section-cut block**
`_SECTION_CUT_COLUMNS`:

`name`, `label`, `comp`, `listtype`, `cid`, `axis`, `side`, `half_model`, `station`,
`x_ref`, `y_ref`, `z_ref`,
`comp_1`, `comp_2`, `comp_3`, `comp_4`, `comp_5`, `comp_6`,
`c1`, `c2`, `c3`, `c4`, `c5`, `c6`,
`Fx`, `Fy`, `Fz`, `Mx`, `My`, `Mz`,
`c1_aero`, `c2_aero`, `c3_aero`, `c4_aero`, `c5_aero`, `c6_aero`,
`c1_inertia`, `c2_inertia`, `c3_inertia`, `c4_inertia`, `c5_inertia`, `c6_inertia`,
`c1_react`, `c2_react`, `c3_react`, `c4_react`, `c5_react`, `c6_react`,
`c1_applied`, `c2_applied`, `c3_applied`, `c4_applied`, `c5_applied`, `c6_applied`,
`n_members`, `dc1_ds`, `dc2_ds`, `dc3_ds`, `dc4_ds`, `dc5_ds`, `dc6_ds`

One row per cut per station per subcase. `comp_1..comp_6` name the labelled components
(`N`, `Vy`, `Mt`, … depending on `axis`) that `c1..c6` carry; `Fx..Mz` are the same loads
in the raw `cid` frame; the `_aero/_inertia/_react/_applied` blocks split `c1..c6`
(`_applied` is the subcase's applied `LOAD` set, `0.0` when none was selected and on every
`AELIST` cut — #6, 2026-10-24); `dc*_ds` is the backward running-load difference per unit
station. Physics: `05c` "Output" (MONSECT).

### 3.3 `maneuver_section_loads.csv` — `_MANEUVER_SECTION_CSV_HEADER`

`case`, `mloads`, `massset`, `mass_case`, `sample`, `time`, `critical`, then
`_SECTION_CUT_COLUMNS` verbatim, then `c1_elastic`, `c2_elastic`, `c3_elastic`,
`c4_elastic`, `c5_elastic`, `c6_elastic`, `c1_damping`, `c2_damping`, `c3_damping`,
`c4_damping`, `c5_damping`, `c6_damping`

One row per cut per station per output sample. A reader of `section_loads.csv` reads this
file: same names, same order, with the sample identity in front and the two transient
contributions behind (the `_applied` block is carried and is always `0.0`: an `MANVR`
subcase cannot select a `LOAD`, #6). `critical = 1` marks the run's critical sample (DEF-M5).

### 3.4 `maneuver_monitor_loads.csv` — `_MANEUVER_MONITOR_CSV_HEADER`

`case`, `mloads`, `massset`, `mass_case`, `sample`, `time`, `critical`, then the static
monitor block (`name` … `whole_airplane`, §3.1 without its identity), then `Fz_elastic`,
`Fz_damping`, then the full six-component split of all five sources:
`aero_Fx`, `aero_Fy`, `aero_Fz`, `aero_Mx`, `aero_My`, `aero_Mz`,
`inertia_Fx`, `inertia_Fy`, `inertia_Fz`, `inertia_Mx`, `inertia_My`, `inertia_Mz`,
`elastic_Fx`, `elastic_Fy`, `elastic_Fz`, `elastic_Mx`, `elastic_My`, `elastic_Mz`,
`damping_Fx`, `damping_Fy`, `damping_Fz`, `damping_Mx`, `damping_My`, `damping_Mz`,
`react_Fx`, `react_Fy`, `react_Fz`, `react_Mx`, `react_My`, `react_Mz`

Source-first names (`aero_Fx`) cannot collide with the static diagnostics (`Fz_aero`).

### 3.5 `maneuver_monitor_envelope.csv` — `_MANEUVER_MONITOR_ENVELOPE_HEADER`

`case`, `mloads`, `massset`, `mass_case`, `name`, `type`, `label`, `axes`, `cid`,
`whole_airplane`, `n_samples`, `critical_sample`, `comp_index`, `comp_name`, `max`,
`max_sample`, `max_time`, `min`, `min_sample`, `min_time`, `absmax`

One row per monitor per component (`comp_index` 1–6, `comp_name` `Fx` … `Mz`). `max_sample`
/ `min_sample` are the **driving** samples; `critical_sample` is carried beside them so a
consumer sees when they differ.

### 3.6 `maneuver_section_envelope.csv` — `_MANEUVER_SECTION_ENVELOPE_HEADER`

`case`, `mloads`, `massset`, `mass_case`, `name`, `label`, `comp`, `listtype`, `cid`,
`axis`, `side`, `half_model`, `n_samples`, `critical_sample`, `station`, `comp_index`,
`comp_name`, `max`, `max_sample`, `max_time`, `min`, `min_sample`, `min_time`, `absmax`

One row per cut per station per labelled component (`comp_name` is the station-axis
label, e.g. `Mt`).

---

## 4. Load BDFs

All three files are comma free-field bulk-data fragments: one block per subcase, blocks
separated by a blank line, each block a fixed comment header followed by
`emit_force_moment_cards` output.

| Rule | Contract |
|------|----------|
| Cards | `FORCE, SID, GID, 0, 1.0, Fx, Fy, Fz` and `MOMENT, SID, GID, 0, 1.0, Mx, My, Mz`; `SID` = subcase id (the `sid=` argument); CID `0`; unit scale factor so the components carry the load |
| Grid order | Ascending GID; a card is omitted when all three components are below `1e-9` |
| Reals | `parser/bdf_field.fmt_real8` — fits the NASTRAN 8-character field (DEF-M6; precision note in `05c` "Field format") |
| Comment header | Exactly four `$` lines for the trim exports, four for the MANVR export (below). Line 4 is **always** `$ MASSCASE=<int> (<label>)` — `$ MASSCASE=0 (BASELINE)` for a baseline subcase — so a reader can key the block to the CSV identity without special-casing the baseline |

```
$ SOL 144 trimmed aerodynamic flight loads — subcase <case>, SID <sid>          (aero_loads.bdf)
$ TRIM=<trim_sid>  Q=<q>  MACH=<mach>  CZ=<total_cl:.6f>
$ FORCE/MOMENT set sums to the total trimmed lift/moment (plain trim).
$ MASSCASE=<massset> (<mass_case>)  MASS=<total mass>

$ SOL 144 balanced maneuver loads (aero + inertia relief) — subcase <case>, SID <sid>   (maneuver_loads.bdf)
$ TRIM=<trim_sid>  Q=<q>  MACH=<mach>  CZ=<total_cl:.6f>
$ FORCE/MOMENT set is the net (aero + inertial) maneuver load for stress (Step 53).
$ MASSCASE=<massset> (<mass_case>)  MASS=<total mass>

$ Phase G0 critical maneuver loads (aero + inertia + elastic inertia + damping) — subcase <case>, SID <sid>   (maneuver_qs_loads.bdf)
$ MANVR=<mloads>  IC TRIM=<trim_sid>  Q=<q>  MACH=<mach>  t=<time>
$ Full applied load at the peak |net grid force| sample (<critical_sample> of <n_samples>).
$ MASSCASE=<massset> (<mass_case>)
```

`massset_comment()` in `load_export.py` is the single source of line 4.

---

## 5. Reserved: element-force CSV (not yet written)

No element-force export exists (CBAR or rod); forces and stresses are in the f06 and the
viewer only. The schema is fixed here so the first consumer (#36, the per-case applied-loads
delivery to stress) does not have to invent it, and so the rod deferral from #38 has a home.
It is **not built** until that consumer exists (process standard rule 10).

`<stem>.element_forces.csv`, one row per element per `TRIM` subcase (and per SOL 101
subcase when the static path adopts it):

`case`, `massset`, `mass_case`, `eid`, `type`, `m1_a`, `m2_a`, `m1_b`, `m2_b`, `v1`, `v2`,
`axial`, `torque`, `axial_stress`, `torsional_stress`

- `type` is `CBAR`, `CROD` or `CONROD`. `m1_a` … `v2` come from `BarForce` (MSC plane
  signs, +x-face internal resultants, `09_conventions.md` §9) and are **empty** for rods;
  `axial_stress` = `P/A` and `torsional_stress` = `T·C/J` come from `RodStress` and are
  empty for CBARs (whose stresses stay in the f06 `STRESSES IN BAR ELEMENTS` block).
- Source: `sbeam/solver/element_recovery.py::recover_line_elements`, element order as
  `iter_line_elements` (CBARs, then CRODs, then CONRODs, deck order).

---

## 7. Reduced modal model (MODEXP, #100)

**`<stem>.op4`** — MSC OUTPUT4, ASCII, real double precision. Per matrix, a header
`NCOL NROW FORM TYPE NAME FORMAT` written `(4I8, A8, A)` with TYPE 2 and FORMAT
`1P,3E23.16`; then, per column with a non-zero entry, `ICOL IROW NW` `(3I8)` with IROW the
first non-zero row and NW the count to the last non-zero row, and the NW values three per
line (`E23.16`); then a terminator `NCOL+1 1 1` and one value. A value that does not fit
its field (a negative one with a three-digit exponent) stops the write, with the matrix,
row and column named. The layout follows the
MSC-written `flaps_env/work/demo/ha145b.op4`, at higher precision.

| Matrix | Shape | FORM | Content |
|---|---|---|---|
| `MHH` | n × n | 6 (symmetric) | ΦᵀMΦ — the identity for mass-normalised modes |
| `KHH` | n × n | 6 | ΦᵀKΦ — diag(ω²), rigid block zero |
| `PHIA` | n_a × n | 2 (1 if square) | a-set modes; rows in `dofmap.csv` |
| `PHIX` | 6·n_grids × n | 2 (1 if square) | modes at the SET n grids, SET order, T1 T2 T3 R1 R2 R3, basic |

**`QHHL`** (#12) is added to the OP4 when the deck has `MKAERO1`: the generalized
aerodynamic forces Q_hh(M, k) on the modes of `PHIA`, n × n·N, complex double (TYPE 4),
FORM 2 (1 for a single block). Block j is columns (j−1)·n+1 to j·n. q·Q_hh adds to the
right-hand side, (K − q·Q)u = f: MSC's QHH, the A of Flaps' −q·A, with no sign change and
no transpose. In a complex column record each entry is two words, real then imaginary,
and NW counts words; the layout is the one MSC wrote in the `QHHL` of the Flaps 2.3.4
demo `ha145b.op4` and in pyNastran's `models/aero/bah_plane/bah_plane_qhh.op4`.

Block order: each distinct Mach in the order it first appears on the `MKAERO1` cards;
within a Mach, **k = 0 first**, then its k values in card and field order. So N is the
table's pairs plus one block per Mach. The k > 0 blocks are the doublet-lattice matrices
(`20_theory/03_unsteady_aerodynamics.md`). The k = 0 block is the steady matrix; it is
written as complex with a zero imaginary part, because Flaps crashes on a real matrix
whose name starts with `Q`. MSC's own `QHHL` has no k = 0 block
(`12_deviation_register.md` §5).

**`<stem>_qhh.csv`** — three `#` header lines, then `block,mach,k,rf,b`, one row per
block: the authority for the block order. `k` = ω·REFC/(2V) with REFC from `AERO`;
`b` = REFC/2 and `rf` = k/b = ω/V, Flaps' reduced frequency, in the deck's length unit.

**`<stem>_dofmap.csv`** — three `#` header lines (normalisation, units = the deck's, whether
rigid modes were replaced), then `matrix,row,grid,component` for every PHIA and PHIX row
(rows from 1).

**`<stem>.uf`** — Universal file, fixed width, `-1` delimited datasets:
- 15 (grids): `node, 0, 0, 1` `(4I10)` then x, y, z `(3E13.5)`, basic.
- 82 (trace lines): `line, n_entries, 1` `(3I10)`, a title line, then grid pairs of every
  CBAR, CROD, CONROD, PLOTEL and two-grid CBUSH, in that order and by element ID, each pair
  followed by 0 (pen up), `(8I10)`. A trace line holds at most 250 entries, so a large
  model writes several datasets 82, numbered from 1. The 250 is other UFF readers' limit as
  flaps_env reports it (*unverified*: no UFF specification in the library); Flaps ignores
  it. Until #106 every PLOTEL was dropped and all segments went into one line.
- 55 (one per mode): five title lines; `1, 2, 3, 8, 2, 6` (structural, normal mode, 6 DOF,
  displacement, real single, NDV 6); `2, 4, 1, mode` `(4I10)`; frequency (Hz), modal mass,
  0, 0 `(4E13.5)`; then per grid its ID `(I10)` and T1…R3 `(6E13.5)`.

The `.uf` holds every grid of the model, not only the SET grids. A stick model meant for
animation should carry a massless RBE2 + PLOTEL outline (`04_modal_analysis.md`, MODEXP;
#107), because Flaps `amviz` draws translations only. Upstream Flaps 2.3.4 rejects a
real-mode dataset 55; flaps_env's `flaps:2.3.4-local` image reads it (flaps_env#1).

The dataset-55 normal-mode records are *unverified* against a UF specification (none in
the library). They follow the Flaps-written `fma.nodal.uf` (complex modes, analysis type 3);
the manual Flaps `import` is the check.

## 8. Rational-function fit (RFAFIT, #147)

With `RFAFIT` the OP4 of §7 gains the coefficients of Roger's fit
(`20_theory/06_rational_function_fit.md`), after `QHHL`, real double precision, FORM 2:

`Q(p) = A0 + A1·p + A2·p² + Σ_n E_n·p/(p + β_n)`, `p = s·b/V`, `b = REFC/2`.

| Matrix | Rows × columns per Mach | Content |
|---|---|---|
| `AHH0`, `AHH1`, `AHH2` | n × n | Modes. `AHH0` is the k = 0 block of `QHHL`, real part, to the last digit |
| `EHH` | n × n·N | The lag matrices `E_1 … E_N` side by side, root order |
| `AHG0`, `AHG1` | n × n_zone | Gust: one column per zone (a `CAERO1`), about its `x_ref`. There is no `AHG2` |
| `EHG` | n × n_zone·NG | Its lag matrices on the NG gust roots |
| `ALH0`, `ALH1`, `ALH2`, `ELH` | n_ch × n, n_ch × n·N | Aerodynamic part of each monitor load on the modes; written when the deck has monitor points or section cuts |
| `ALG0`, `ALG1`, `ELG` | n_ch × n_zone, n_ch × n_zone·NG | The same on the gust inputs |
| `ALM` | n_ch × n | Inertia operator of the monitor loads; one matrix, no Mach |

With several Machs on `MKAERO1` each matrix but `ALM` holds its Mach blocks side by side,
in `QHHL`'s Mach order: block m of an A matrix is its m-th set of columns, block m of an E
matrix its m-th set of lag blocks. n is the number of modes, N the number of roots of
the modes and NG that of the gust columns.
The names `AHC*` and `EHC` are kept for control-surface columns (#150) and are not written.

**`<stem>_rfa.csv`**: three `#` header lines, then `record,mach,index,id,value,detail`:

| `record` | Rows | `value` |
|---|---|---|
| `b` | one | REFC/2, the deck's length unit |
| `slope_constraint` | one | `YES` or `NO` |
| `gust_direction` | three (`id` x, y, z) | the unit gust direction, basic: +z |
| `k` | per Mach, per table entry | reduced frequency, k = 0 first |
| `root` | per Mach, per root of the modes | β_n, units of k |
| `gust_root` | per Mach, per root of the gust columns | βg_n, units of k |
| `zone` | per Mach, per gust column (`id` = `CAERO1`) | `x_ref`, basic |
| `fit_error` | per Mach, per matrix (`id` HH, HG, LH, LG) | largest distance of the fit from the table over the largest tabulated element |
| `slope_error` | per Mach, `id` HH and LH | error of the fit's slope at k = 0 against `Im Q(0.001)/0.001`, over its largest element |
| `channel` | per monitor-load row (`id` its name and component, `value` the station of a section cut, `detail` the monitor type as the reports print it: `MONPNT1` over aerodynamic boxes, `MONPNT3` for a `MONPNT1` over grids, `MONSECT`) | the row order of `AL*` and `ALM` |

**The state space is the reader's to assemble** at a flight speed V and dynamic pressure q
(`sbeam.solver.rfa.state_space` does it in Python; equations and sources in the theory
page). With `τ = b/V`, generalized mass, stiffness and damping M, K, B:

```
x_n'  = ξ' − (β_n/τ)·x_n                       n = 1 … N     (n modes each)
xg_n' = w' − (βg_n/τ)·xg_n                     n = 1 … NG    (n_zone each)
(M − q·τ²·AHH2)·ξ'' + (B − q·τ·AHH1)·ξ' + (K − q·AHH0)·ξ
      = q·Σ EHH_n·x_n + q·[AHG0·w + τ·AHG1·w' + Σ EHG_n·xg_n] + f
L = q·[ALH0·ξ + τ·ALH1·ξ' + τ²·ALH2·ξ'' + Σ ELH_n·x_n]
  + q·[ALG0·w + τ·ALG1·w' + Σ ELG_n·xg_n] − ALM·(ξ'' + M⁻¹·B·ξ')
```

`w` is the gust angle (gust velocity over V) at each zone's `x_ref`: a gust that is
`w0(t)` at a point x0 is `w0(t − (x_ref − x0)/V)` there. Signs as `QHHL`: `q·Q` adds to
the right-hand side.

## 9. Flutter curves (SOL 145, #149)

`<stem>_flutter.csv` holds every root the PK solution found, one row each, in the order of
the report: subcase, then (density ratio, Mach) in the looping order, then speed, then the
root's place in the summary. Header constant: `f06_sol145.CSV_COLUMNS`. Numbers are
written with `repr`, to the last digit.

| Column | Content |
|---|---|
| `subcase` | Subcase ID |
| `density_ratio`, `mach` | The `FLFACT` values of the curve |
| `point` | Place of the root in the summary at this speed, from 1: real roots first, then by frequency |
| `branch` | The curve this root continues over speed (continuity of the eigenvalue), from 0 within its (density ratio, Mach). Plot damping and frequency against velocity by branch, not by point |
| `kfreq` | k = ω·REFC/(2V); 0 for a real root |
| `velocity` | In the deck's units, not divided by `PARAM,VREF` |
| `damping` | g = 2·Re p/Im p; for a real root p·REFC/(ln 2·V) |
| `frequency_hz` | Im p/2π; 0 for a real root |
| `eig_real`, `eig_imag` | The eigenvalue p in rad/s |

Roots counted as rigid-body roots at zero (`05e_sol145_flutter.md` §3) have no row.

## 6. Changing a schema

1. Edit the header constant in `load_export.py` and the matching table here in the same
   commit; `tests/results/test_export_schema.py` fails until both agree.
2. Record the change in a `breaking` fragment (`changes/<slug>.breaking.md`), which the
   release cut puts under **Breaking changes** in the changelog (pre-1.0: ships in the
   next MINOR; from 1.0.0: MAJOR — `08_release_process.md` §1).
3. Adding a column at the **end** of a file is still a schema change (consumers that
   assert the exact header break) and is recorded the same way.
