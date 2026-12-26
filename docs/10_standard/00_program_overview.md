# sbeam — Program Code Standard, Developer and User Guide

## Purpose

`sbeam` (Simple Beam FEA) is a lightweight Python finite element analysis program for beam structures. It reads NASTRAN-format BDF input, solves SOL 101 (static), SOL 103 (normal modes), and SOL 144 (static aeroelastic trim + divergence) analyses — a SOL 144 subcase with an `MANVR` request additionally runs the Phase G0 quasi-steady transient maneuver-loads solver — and provides a Streamlit/Plotly viewer for pre- and post-processing.

**See also:** [card reference](02_card_reference.md) — BDF card reference (field definitions, variable names, examples for all supported cards).

---

## Architecture — solver core and loads toolchain (2026-09-05)

The repository is **two products with one release**, and the boundary between them is a
rule, not a convention:

> **The solver reads a deck and writes results for the cases it is given. It never
> decides which cases exist, and it never reduces across runs.**

| | `sbeam/` — the solver core | `sbeam_tools/` — pre/post tooling |
|---|---|---|
| Role | NASTRAN-style: one deck in, f06 + CSV out | Pre-processing (case construction), post-processing (cross-case reduction, reporting), and the GUI |
| Units | Never converts; card fields are unit-neutral (`09_conventions.md` §7) | May know units, atmospheres and regulatory constants |
| Owns | Per-case physics; **within-run** reduction (per-sample envelopes, `SECTION CUT ENVELOPE`) — only the solver holds per-sample data | Which cases exist; **cross-run** reduction; the critical-case report; all display |
| Cost of a change | Permanent API: parse, validate, write-back, f06, card reference, charter, gates | A tool with its own gates |

**Element-agnostic loads guardrail (2026-10-02).** Monitor points, section cuts and everything
downstream of them must consume **free-body grid quantities**: aero, inertia and reaction loads
at grids, and the resultants built from them. This covers the v0.7.0 loads process, the
critical-case report and the LRA package. None of it may depend on CBAR internal forces.

This is how the code already works (`results/monitor_points.py`, `results/section_cuts.py`). It
keeps the loads process valid when the structure moves to rods and reduced components, and
later to a rod/shear-panel box with no beam (`docs/30_future/02_parked.md`,
Structural-fidelity route).

### Layout (decided 2026-09-05)

```
sbeam/                    the solver core — no streamlit, no plotly, no unit conversion
sbeam_tools/
    common/               unit systems, ISA atmosphere, deck reader, case index, emitters
    cases/                case construction  →  sbeam-cases      (#4)
    corrections/          external CFD/test data → aero correction cards
    report/               envelope + critical-case report  →  sbeam-report   (#5)
    viewer/               the Streamlit GUI  →  sbeam-view       (relocated by #34)
```

One distribution, so the toolchain ships with every release. The GUI's `streamlit` /
`plotly` become an **extra** (`pip install sbeam[viewer]`) rather than hard dependencies of
everyone who installs the solver, so a batch or CI install pulls no web framework.

**Naming is host-first** (`sbeam_tools.cases`, command `sbeam-cases`), matching Python
convention and keeping the packages together alphabetically. Names say what the tool
*does*: the critical-case selector is `report`, not a coined term a new engineer would
have to be taught.

**The boundary is enforced by a CI gate, not by convention** — relocation alone enforces
nothing, since Python will happily import across it. A test asserts that `sbeam/` never
imports `sbeam_tools/`, `streamlit` or `plotly`. Tools may reach into solver internals;
they ship together, and freezing a public surface would cost more than it protects while
the solver is still growing.

*Migration status (2026-09-05):* `sbeam_tools/{common,cases,corrections,report}` exist;
the gust generator (#1) and the section-data CSV ingestion (#32) have moved into them, and
`scripts/` is retired. The solver is now free of `pandas` as well as `streamlit`/`plotly`,
and the import gate asserts all three. *(2026-10-25, #34):* the viewer moved to
`sbeam_tools/viewer/` as a mechanical import-path change, ahead of #11 rewriting its
authoring layer, and the import gate now covers all of `sbeam/` with no exclusion.

**Why.** sbeam reads a documented subset of the NASTRAN and ZAERO bulk data and refuses
the rest (differences: [`12_deviation_register.md`](12_deviation_register.md)), so adopting NASTRAN's own
decomposition (solver + pre/post) keeps generated decks portable and keeps the solver's
card surface finite. It was validated by issue #1: the FAR/CS 23.341 gust calculation is
irreducibly dimensional, and moving it out dissolved a charter §7 conflict instead of
carving an exception into the solver.

**"Outside the solver" does not mean outside the product.** The toolchain is versioned,
linted, type-checked, gated and released with the solver, and the mission stated in
CLAUDE.md — a FAR/CS-23 loads process — is the **repository's** mission, not the solver
package's. The loads process is delivered by both halves together.

**Consequences to respect:**

- **The exported CSVs and load BDFs are an interface.** Once a tool parses
  `monitor_loads.csv` / `section_loads.csv`, a column rename is a breaking change. The
  contract (headers, `massset` integer sentinel, ordering, BDF comment header) is
  `10_export_schemas.md`; `tests/results/test_export_schema.py` gates it (#31).
- **The case index is the join.** Case-construction tools emit an index keyed by subcase
  ID carrying *why* each case exists; results carry `case`/`massset`/`mass_case`. The
  post-processor joins the two, so the solver needs no case-construction knowledge.
- **Cross-checks beat good intentions.** Where reduction logic exists on both sides, gate
  the tool's reduction of a single run against the solver's own f06 block.

---

## Project Structure

**Authoritative module/file map** — CLAUDE.md and all other docs point here; do not
duplicate this tree elsewhere (2026-08-04 single-source rule).

```
sbeam/
├── main.py               # CLI entry point (SOL routing, f06 + load/monitor/maneuver exports)
├── types.py              # Shared type aliases (FloatArray, SparseMatrix, LuFactor, …)
├── linalg_utils.py       # Shared dense linear-algebra helpers (estimate_cond_1norm — LU + gecon 1-norm condition estimate, DEF-R6)
├── parser/
│   ├── bdf_reader.py     # Entry points (parse_bdf/parse_bulk_file/parse_bulk_data), unsupported-card refusal, keyword dispatch (#48)
│   ├── bulk_fields.py    # Line splitting, field conversion, card + continuation iterator, handler signatures
│   ├── bulk_structural.py # Card handlers: CORD2R, GRID, properties, materials, elements, mass, SPC/SUPORT, static loads, EIGRL, PARAM
│   ├── bulk_aero.py      # Card handlers: AEROS, CAERO1, corrections, splines, AELIST/AECOMP, MONPNT1/3, MONSECT
│   ├── bulk_trim.py      # Card handlers: AESTAT/AESURF, TRIM*, DIVERG, GUSTLF, TABLED1, MANVR family
│   ├── bulk_dynamic.py   # Card handlers of SOL 146: GUST, TLOAD1, RLOAD1, DAREA, FREQ1, TSTEP, TABDMP1, RANDPS, TABRNDG, TABRND1 (#16)
│   ├── bulk_flutter.py   # Card handlers of SOL 145: FLUTTER, FLFACT (#149)
│   ├── bulk_dmi.py       # MSC DMIJ W2GJ / DMIK WKK matrices mapped onto the native W2GJ/WKK data (#104)
│   ├── bulk_xref.py      # Cross-card reference checks, run after every card is read
│   ├── bdf_field.py      # BDF real-field write formatter + matching read (parse_real)
│   └── case_control.py   # Case control section parser → CaseControl object
├── model/
│   ├── bulk_data.py          # BulkData container dataclass
│   ├── grid.py               # Grid dataclass (includes cp, cd fields)
│   ├── element.py            # Cbar, Crod, Conrod, Cbush, Plotel, Rbe3, Rbe2, Rbar dataclasses
│   ├── property.py           # Pbar, Prod, Pbush dataclasses
│   ├── material.py           # Mat1 dataclass
│   ├── load.py               # Force, Moment, Load, Grav dataclasses
│   ├── constraint.py         # Spc, Spc1 dataclasses
│   ├── mass.py               # Conm2, Massset dataclasses
│   ├── mass_overlay.py       # MASSCASE payload/mass-case resolution (Step 60)
│   ├── coordinate_system.py  # Cord2r dataclass
│   ├── aero.py               # Aero/trim card dataclasses (Aeros, Caero1, Paero1, Pstrip, Stripk, Aefact, W2gj, Wkk, Aecorr, Set1, Spline0/1/2, Attach, Aestat, Aesurf, Aelist, Trim, Diverg, …)
│   ├── maneuver.py           # sbeam MANVR card set (Mloads, Mldtrim, Mldcomd, Mldtime, Mldprnt, Tabled1) for Phase G0
│   ├── dynamic.py            # SOL 146 card dataclasses; FREQ1 and TSTEP lists, TABDMP1, TABRNDG and TABRND1 evaluation (#16)
│   ├── flutter.py            # SOL 145 card dataclasses: FLUTTER, FLFACT (#149)
│   └── maneuver_presets.py   # Balanced-maneuver TRIM authoring presets (load factor / steady rate → AESTAT values, Step 53)
├── assembly/
│   ├── elements.py           # Line-element registry: CBAR + CROD/CONROD records, rod frame/stiffness/mass, rod_section (#38)
│   ├── stiffness.py          # Global stiffness matrix assembly (CBAR helpers + CBUSH)
│   ├── mass_matrix.py        # Global consistent mass matrix assembly
│   ├── load_vector.py        # Load vector assembly (FORCE, MOMENT, GRAV)
│   ├── rbe3.py               # RBE3, RBE2, and RBAR DOF transformation matrix
│   ├── reduction.py          # Shared RBE3+SPC g-set → a-set reduction (reduce_to_aset / AsetReduction, Step 59)
│   ├── rigid_body.py         # Geometric rigid-body vectors on the g-set — the single derivation shared by Φ_r (modal_basis) and M_ax (sol144)
│   └── coord_transform.py    # CORD2R rotation matrices; input/output transforms
├── solver/
│   ├── sol101.py         # Static analysis (CBAR recovery, bar_internal_resultants)
│   ├── element_recovery.py # Rod recovery + recover_line_elements, the one loop shared by SOL 101/144/MANVR (#38)
│   ├── sol103.py         # Normal modes
│   ├── sol144.py         # Static aeroelastic trim orchestrator + import facade (P13 split below)
│   ├── sol144_util.py    # AeroCache, URDD frame rotations, load resultants, M_ax, SUPORT indexing
│   ├── precheck.py       # Case control against the model, before any solve: check_case_control, require_runnable (#124)
│   ├── unused.py         # Bulk data a run reads and does not use: what selects each card, the f06 block (#153)
│   ├── sol144_trim_solve.py  # Schur partition + determined/over-determined trim solvers
│   ├── sol144_derivs.py  # Rigid/restrained/unrestrained + hinge-moment derivatives
│   ├── sol144_diverg.py  # Divergence eigenproblems + DIVERG-card sweep
│   ├── sol144_static.py  # Step-50 no-trim reference path (test scaffolding, DEF-R3)
│   ├── gaf.py            # Q_hh(M, k) over the MKAERO1 table on the MODEXP modes (#12, #14)
│   ├── rfa.py            # Roger fit of that table (RFAFIT) and the state space at a flight point (#147)
│   ├── sol146.py         # Dynamic gust response in the frequency domain: Fourier method, frequency response, random (#16)
│   ├── sol145.py         # Flutter by the PK method: roots at each speed, curves followed over speed, crossings (#149)
│   └── maneuver_qs.py    # Phase G0 quasi-steady transient maneuver loads (restrained l-set Newmark-β)
├── results/
│   ├── results.py        # Results dataclass (displacements, forces, modes)
│   ├── f06_writer.py     # .f06-format text output (SOL 101/103/144 trim + divergence blocks)
│   ├── f06_sol146.py     # The SOL 146 report block (#16)
│   ├── f06_sol145.py     # The SOL 145 report block (MSC's flutter summary, crossings) and the flutter CSV (#149)
│   ├── noise.py          # Round-off residuals are written as zero: the one rule every writer applies (#126)
│   ├── load_export.py    # Trimmed aero + net maneuver FORCE/MOMENT card export; monitor-point CSV
│   ├── modal_export.py   # MODEXP: MHH/KHH/PHIA/PHIX OP4, DOF map, Universal file (#100); QHHL and the block csv (#12)
│   ├── monitor_points.py # MONPNT1/MONPNT3 integrated section loads (prepare/evaluate split; static + per transient sample)
│   └── maneuver_output.py # Phase G0 MANPRNT ASCII time histories + critical-step net-load export
├── gpwg.py               # Mass and centre-of-gravity calculation
└── aero/
    ├── __init__.py
    ├── panel.py          # AeroBox dataclass + mesh_caero1() trapezoidal box meshing
    ├── vlm.py            # Biot–Savart, horseshoe influence, vectorized (broadcast) build_ajj, solve_rigid_cl
    ├── integration.py    # build_skj, build_djk, build_wg integration matrices
    ├── corrections.py    # apply_wkk, apply_wt2 AIC corrections
    ├── section_correction.py # W2GJ+WT2 card-pair synthesis matching section force and moment
    ├── body_correction.py # Cruciform (A9) + decoupled-strip (A10) body-panel total-aircraft moment match
    ├── strip.py          # Decoupled strip body panels (PSTRIP/STRIPK; zero-coupling diagonal AIC block)
    ├── spline.py         # build_spline_operators(): g_slope / g_disp / g_load / g_cp from SPLINE2 + BODYATT + LOADINJ
    ├── coupling.py       # build_qaa (flexible aero stiffness), build_fg, build_gaf (modal GAF Qhh)
    ├── dlm.py            # Doublet-lattice kernel: the oscillatory normalwash matrix of the boxes (#14)
    ├── unsteady.py       # Q_gg(M, k) for k > 0: steady matrix + kernel increment, corrections, ik·D² downwash (#14); pressure operator and gust column (#16)
    └── aero_model.py     # AeroModel dataclass + build_aero_model() factory
```

**User documentation in the wheel (#128).** `sbeam_tools/common/user_docs.py` lists the
pages a user needs: the guides of `10_standard/` except the two process guides (`07`, `08`),
all of `20_theory/`, the figures, the verification records and the changelog
(`docs/90_record/CHANGELOG.md`). The backlog,
history and review folders are not listed. `setup.py` copies the listed files into a built
wheel under `sbeam_tools/_docs`, at their repository paths, so relative links hold; nothing
under `docs/` moves and no copy is committed. A source checkout or an editable install has no
copy and reads the pages from the repository (`docs_root`). A link to a shipped page or figure
stays inside the documentation; a link to any other repository file becomes its GitHub address
at the installed version's tag (`resolve_link`). Gates, in `tests/tools/test_user_docs.py`:
every page of the three folders is listed or named as not shipped; every link and every
heading anchor of every shipped page resolves; a wheel built from the tree and installed
outside the checkout carries exactly the listed files and reads its own copy. The same module
cuts a page into heading blocks for the viewer's Documentation page (`page_blocks`, #129;
`06_viewer.md`, Documentation Page).

The **pre/post toolchain** is a sibling package, not part of the solver core (see
Architecture above). `sbeam/` must never import it — `tests/tools/test_import_boundary.py`
asserts that.

```
sbeam_tools/
├── common/
│   ├── atmosphere.py     # ISA standard atmosphere, SI (no dependency on units — one-way)
│   ├── units.py          # UnitSystem / UNIT_SYSTEMS; isa_density in model units
│   ├── deck.py           # Read S, cbar, W per MASSCASE and rigid CZ_alpha out of a deck
│   ├── mirror.py         # mirror_halfspan(): half-span (SYMXZ) deck → full-span unfold
│   └── user_docs.py      # The user documentation: the one page list, where the pages are read from, where each link goes (#128)
├── cases/                # Case construction — what the solver never decides
│   ├── gust.py           # FAR/CS 23.341 Pratt gust family + 23.333(c) U_de schedule (#1); per-case card and subcase builders used by the viewer (#117)
│   ├── maneuver.py       # Trim recipes, command-history shapes, two-pass command builder (#114; from the viewer)
│   └── cli.py            # `sbeam-cases` entry point
├── corrections/          # External CFD/test data → aero correction cards
│   └── section_data.py   # Section-coefficient CSV: schema, validation, deg↔rad, TOTAL block
├── report/               # Cross-run reduction + critical-case report (#5) — placeholder
└── viewer/               # Streamlit GUI (moved from sbeam/viewer/ by #34) — `sbeam-view`
    ├── launch.py         # `sbeam-view` entry point (= streamlit run app.py)
    ├── app.py            # Streamlit app entry point
    ├── geometry.py       # 3D Plotly model display
    ├── results_view.py   # Post-processing display
    ├── case_control_ui.py # Case control form → BDF export
    ├── aero_view.py      # Aero box mesh + cp colour maps, span loading, S&C derivative tables
    ├── aero_correction_view.py # Aero Correction tab: CFD/test section data → correction cards + corrected-BDF export
    ├── sol144_authoring.py / sol144_authoring_ui.py # SOL 144 / MANVR card authoring (logic / UI)
    ├── session_deck.py   # The session's deck as text; every card edit is written into it and re-parsed (#113)
    ├── widget_keys.py    # Widget keys that carry the deck's number in the session (#123)
    ├── monitor_view.py   # Monitors drawn on the model from the solver's plans (#116)
    ├── docs_view.py      # Documentation page: draws the shipped pages (#129)
    └── format_utils.py   # Shared 5-sig-fig table/metric formatting (fmt / fmt_mass / style_numeric)
```

`studies/` at the repo root holds one-off diagnostic scripts (A1 spanwise-spacing study,
review artefacts). It is deliberately unpackaged and outside both trees.

---

## Coding Standards

- Python 3.9+
- Dataclasses (`@dataclass`) for all BDF card data objects.
- No global mutable state. Pass model and results objects explicitly.
- Raise `ValueError` with a descriptive message for invalid input. Do not silently ignore errors.
- Unrecognised BDF cards: issue a `warnings.warn` and continue; log skipped card text.
- Tests live in `tests/` and mirror the `sbeam/` directory structure.

### Type annotations

Every function signature is annotated, and the annotations are enforced by `pyright` in CI
(`pyrightconfig.json`). The conventions:

- **Parameterise every generic.** `dict[int, Grid]`, not `dict` with the value type in a
  trailing comment; `list[AeroBox]`, not `list`. A bare `dict`/`list`/`tuple`/`set` in an
  annotation is a CI failure (`reportMissingTypeArgument`).
- **Shared aliases live in `sbeam/types.py`.** Physical arrays use them rather than a bare
  `np.ndarray`; the one non-array alias is `StrPath`, for the BDF readers' file arguments:

  | Alias | Meaning |
  |-------|---------|
  | `FloatArray` | `npt.NDArray[np.float64]` — every physical vector/matrix |
  | `ComplexArray` | `npt.NDArray[np.complex128]` — non-symmetric eigen-solutions |
  | `IntArray` / `BoolArray` | DOF index maps / DOF masks |
  | `SparseMatrix` | assembled sparse `K_gg` / `M_gg` (`csr_matrix \| csr_array`) |
  | `LuFactor` | the `(lu, piv)` pair from `scipy.linalg.lu_factor` |
  | `StrPath` | `Union[str, os.PathLike[str]]` — a filesystem path accepted by the BDF readers |

  The array aliases deliberately do **not** encode shape or rank — the DOF ordering that matters
  ([Tx, Ty, Tz, Rx, Ry, Rz] per node) is documented per function instead.
- **`Optional[X]`, not `X | None`,** while the floor is Python 3.9: dataclass annotations are
  evaluated at import, and PEP 604 unions only became runtime-legal in 3.10. PEP 585 builtin
  generics (`dict[int, Grid]`) *are* legal in 3.9 and are the preferred form.
- **`Optional` fields get a guard, not a bare dereference.** `BulkData.aeros` and
  `AeroModel.g_disp`/`g_load`/`g_slope` are legitimately `None` for non-aero decks, so aero code
  goes through `require_aeros(bulk)` / `aero.require_g_load()` / `aero.require_g_disp()` /
  `aero.require_g_slope()`, which
  raise a descriptive `ValueError` instead of an opaque `AttributeError`.
- **Helpers used across module boundaries carry public names.** A leading underscore means
  "private to this module"; anything imported elsewhere (e.g. `get_transform`, `node_dofs`,
  `build_inertial_cols`, `compute_rigid_derivs`) is named without one.

Three pyright rules are switched off in `pyrightconfig.json`, each for a specific reason:

| Rule | Why it is off |
|------|---------------|
| `reportUnknownMemberType`, `reportUnknownArgumentType`, `reportUnknownVariableType`, `reportUnknownLambdaType` | `scipy`, `pandas` and `plotly` ship no `py.typed`, so these fire on every third-party call and on intermediate numpy expressions rather than on sbeam's own API surface. The rules that *do* police that surface (`reportMissingTypeArgument`, `reportMissingParameterType`, `reportUnknownParameterType`) stay on. |
| `reportConstantRedefinition` | `K`, `M`, `I`, `R`, `A`, `L`, `E` are standard FEA/structural names and are legitimately reassigned. Same rationale as the `E741` entry in the ruff config. |
| `reportMissingTypeStubs` | No stub packages are vendored; see above. |

---

## DOF Numbering Convention

Each grid point has 6 DOFs numbered locally 1–6:

| Local | Physical |
|-------|----------|
| 1 | Translation X (Tx) |
| 2 | Translation Y (Ty) |
| 3 | Translation Z (Tz) |
| 4 | Rotation X (Rx) |
| 5 | Rotation Y (Ry) |
| 6 | Rotation Z (Rz) |

Global DOF index for grid `i`, local DOF `d` (0-based): `6 * i + d`.

---

## Units

BDF format is unit-agnostic. The user is responsible for a consistent unit system throughout the model. Recommended:

| Quantity | SI | Imperial |
|----------|----|----------|
| Length | m | in |
| Force | N | lbf |
| Mass | kg | lb·s²/in (slinch) |
| Stress | Pa | psi |

Results are output in the same units as input. The `.f06` header should echo any unit note provided in the model comments.

---

## Error Handling

| Condition | Behaviour |
|-----------|-----------|
| Singular stiffness matrix | `ValueError`: "Singular stiffness matrix — check for unconstrained DOFs" |
| Unrecognised BDF card | `warnings.warn` + skip; list skipped cards in output |
| Missing referenced ID (GRID, PID, MID) | `ValueError` with card type and offending ID |
| Zero-length element | `ValueError` with element ID |
| No SPC constraints (SOL 101) | `ValueError`: "Model has no SPC constraints" |

---

## Entry Points

### Viewer (primary)

```
sbeam-view          # = streamlit run sbeam_tools/viewer/app.py; needs pip install sbeam[viewer]
```

The Streamlit viewer is the **primary entry point** for all interactive use. It handles both file types:

| File type | Content | Viewer behaviour |
|-----------|---------|-----------------|
| Bulk data file (`.dat` or `.bdf`) | GRID, CBAR, PBAR, MAT1, SPC, FORCE, etc., plus the aero/trim card families (AEROS/CAERO1/SPLINE2/AESTAT/AESURF/TRIM/MONPNT/MANVR, …) — no case control. Full list in [card reference](02_card_reference.md) | Parsed via `parse_bulk_file()`; model displayed immediately; user defines case control in the UI |
| Run file (`.bdf`) | Case control (`SOL`, `SUBCASE`, …) + bulk data (inline or via `INCLUDE`) | Parsed via `parse_bdf()`; both `CaseControl` and `BulkData` loaded |

Detection is automatic: the viewer scans uploaded file content for a `SOL` statement before `BEGIN BULK`.

### CLI (secondary — batch/automation)

```
python -m sbeam run.bdf
# or, after pip install:
sbeam run.bdf
```

Reads a run file (case control required), determines SOL, runs analysis, and writes `run.f06` **to the same directory as the input file**. Supports SOL 101, SOL 103, and SOL 144; multiple subcases are written sequentially to a single `.f06` file.

For SOL 144 each subcase is routed by its case-control requests: `TRIM` → static aeroelastic trim, `DIVERG` (without `TRIM`) → divergence sweep, `MANVR` → Phase G0 quasi-steady transient maneuver loads. A subcase may additionally carry `MASSCASE = sid` (Step 60) to run at a named payload / mass case; stiffness, splines and the VLM AIC are shared across a mass sweep, only the mass-derived operators are rebuilt. Besides the `.f06` (trim + divergence blocks), the CLI writes additional files next to the input:

| File | Content | Written when |
|------|---------|--------------|
| `<stem>.aero_loads.bdf` | Trimmed aero flight loads as `FORCE`/`MOMENT` cards (SID = subcase id) | Any trim subcase |
| `<stem>.maneuver_loads.bdf` | Net (aero + inertial + applied `LOAD`, #6) balanced-maneuver loads (Step 53) | Any trim subcase |
| `<stem>.monitor_loads.csv` | MONPNT1/MONPNT3 integrated section loads across subcases | Trim subcases with monitor points |
| `<stem>.section_loads.csv` | MONSECT section-cut running loads across subcases | Trim subcases with `MONSECT` cards |
| `<stem>.mldprnt.txt` | MANPRNT ASCII maneuver time histories | Any `MANVR` subcase |
| `<stem>.maneuver_qs_loads.bdf` | Critical-sample net-load `FORCE`/`MOMENT` export | Any `MANVR` subcase |
| `<stem>.maneuver_monitor_loads.csv` / `<stem>.maneuver_monitor_envelope.csv` | MONPNT1/MONPNT3 loads at every output sample, and their per-component envelope (#2) | `MANVR` subcases with monitor points |
| `<stem>.maneuver_section_loads.csv` / `<stem>.maneuver_section_envelope.csv` | MONSECT running loads at every output sample, and their per-station envelope (Step 68) | `MANVR` subcases with `MONSECT` cards |

Column contract for every CSV/BDF above: `10_export_schemas.md`.

Exit codes: 0 on success; 1 on parse or solver error (message printed to stderr). Omitting the argument prints usage and exits with code 2.

### Python (programmatic)

Scripts, notebooks and external tools call the same functions the CLI does: parse
(`parse_bdf`), run (`run_sol101` / `run_sol103` / the SOL 144 family), read the result
dataclasses, write (`build_f06_*_text`, the CSV/BDF writers). The public surface, the
public-versus-internal rule and the SOL 144 build-once pattern are in `11_python_api.md`
(#47), gated by `tests/docs/test_python_api_guide.py`.

---

## Dependency Requirements

```
numpy>=1.24
scipy>=1.10
pandas>=2.0
plotly>=5.18
streamlit>=1.30
```

Developer environment: `uv sync --locked --extra dev` builds `.venv` from the committed
`uv.lock`. The `dev` extra of `pyproject.toml` pins the verified toolchain (numpy, scipy,
pandas, plotly, streamlit, pytest, pytest-cov, ruff, pyright).

---

## Testing

```
pytest tests/
```

CI (`.github/workflows/ci.yml`) runs three gates in order — all three must pass:

```
ruff check sbeam/ tests/     # lint (E, F, W)
pyright                      # type check, config in pyrightconfig.json
pytest -v --tb=short         # test suite
```

A second job, `compat`, cross-parses every repo deck with pyNastran (#83,
`tests/compat/test_pynastran_crossparse.py`): each field both readers read must agree, each
field pyNastran stores and sbeam does not read must hold NASTRAN's default, and every card
pyNastran cannot parse must be a listed sbeam extension with its issue. It has its own
extra, `compat`, declared conflicting with `dev` (pyNastran 1.4.1 needs numpy < 2). In the
main job the module skips itself; locally, build a second environment for it
(`UV_PROJECT_ENVIRONMENT=.venv-compat uv sync --locked --extra compat`, then
`.venv-compat/bin/python -m pytest tests/compat --no-cov`). pyNastran is test-only and `sbeam/` never imports it.

Every sample deck's first line is `$ COMPAT: MSC-runnable` or `$ COMPAT: sbeam-extension`
(#95; meaning: `sample/README.md`). `tests/docs/test_sample_compat_tags.py` holds the tag to
the sbeam-only names the deck uses, in the main job; the `compat` job holds it to the cards
pyNastran does not know.

### Unit tests

Tests mirror the `sbeam/` module structure under `tests/`. Each assembly, solver, parser and results sub-package has a corresponding test module; the viewer (`sbeam_tools/viewer/`) is tested under `tests/viewer/`.

### External reference column (#95)

Each row of the three tables below says where its expected number comes from:

- **MSC / ZAERO / NASTRAN-95** — a number the vendor printed, with the manual and PDF page.
- **Closed-form** — a textbook formula. It is independent of sbeam's code, but it does not show
  that sbeam reads a card the way MSC does.
- **Another program** — named, with its version (Flaps, pyNastran, a regulation's constant).
- **None** — the gate compares sbeam with itself: closure, a repeat by a second route, or a
  stored regression value. Such a gate passes while sbeam differs from MSC (audit
  `2026-11-16_nastran_zaero_audit.md` cause C6).

V28 and V29 are the rows of the V-suite checked against an MSC number; no row of the gust table is checked against an MSC or ZAERO number. A new row
states its reference in this column; "None" is allowed but must be written.

### Integration tests — verification suite

`tests/integration/test_verification.py` exercises the full pipeline (`parse_bdf → run_sol101/103 → results`) against closed-form analytical values. BDF input files live in `tests/integration/bdf/`.

| ID | BDF file | SOL | Check | Tolerance | External reference |
|----|----------|-----|-------|-----------|--------------------|
| V1 | `v1_v2_cantilever.bdf` | 101 | Tip deflection = PL³/3EI | < 0.1% | Closed-form |
| V2 | `v1_v2_cantilever.bdf` | 101 | Fixed-end moment = PL | < 0.1% | Closed-form |
| V3 | `v3_simply_supported.bdf` | 101 | Mid-span deflection = PL³/48EI | < 0.1% | Closed-form |
| V4 | `v4_fixed_fixed_udl.bdf` | 101 | Reactions sum to total load | < 0.1% | Closed-form (equilibrium only) |
| V5 | `v5_cantilever_modal.bdf` | 103 | f₁ = (1.8751²/2π)√(EI/ρAL⁴) | < 1% | Closed-form |
| V6 | `v6_free_free_modal.bdf` | 103 | First 6 modes < 0.1 Hz (rigid body) | — | Closed-form |
| V7 | `v7_simply_supported_modal.bdf` | 103 | f₁ = (π²/2πL²)√(EI/ρA) | < 1% | Closed-form |
| V8 | `v8_conm2_torsional_inertia.bdf` | 103 | f = √(GJ/L·I₁₁)/(2π) | < 1% | Closed-form |
| V9 | `v9_conm2_offset_bending.bdf` | 103 | Coupled 2-DOF f₁, f₂ (CONM2 axial offset) | < 1% | Closed-form |
| V10 | `v10_conm2_zero_density.bdf` | 103 | f = √(3EI/mL³)/(2π) (tip mass, zero density) | < 1% | Closed-form |
| V11 | `v11_cantilever_torsion_sol101.bdf` | 101 | θ_x = T·L/(G·J) | < 0.1% | Closed-form |
| V12 | `v12_conm2_offset_torsion_sol103.bdf` | 103 | f = √(GJ/L·m·d²)/(2π) (transverse offset) | < 1% | Closed-form |
| V13 | `v13_rbe2_rigid_coupling.bdf` | 101 | Tip deflection = PL³/3EI via RBE2 coupling | < 0.1% | Closed-form |
| V14 | `v14_rbar_zero_offset.bdf` | 101 | Tip deflection = PL³/3EI via RBAR (zero-offset, R=identity) | < 0.1% | Closed-form |
| V15 | `v15_grav_simply_supported.bdf` | 101 | Reactions sum to ρALg (CBAR mass only under GRAV) | < 0.01% | Closed-form (equilibrium only) |
| V16 | `v16_grav_with_conm2.bdf` | 101 | Reactions sum to (ρAL + m_conm2)·g (CBAR mass + CONM2 under GRAV) | < 0.01% | Closed-form (equilibrium only) |
| — | `tests/solver/test_mass_case_solutions.py` on V16, the Goland samples and V30 | 101, 103, 145, 146 | A subcase's mass case (#157): each solution's f06 and exported files equal those of the deck with the mass written into the base bulk data, for `MASSCASE` and for MSC's `MASSSET`. Closed forms: 30 kg more adds 294.3 N to the reactions under gravity, 88.29 N of it at the far support; the first frequency with 200 kg more is below Rayleigh's bound from the base mode and within 5 % of it | 2e-6 (printed digits); 1e-9 | The same deck without a mass case; closed forms. MSC's rule: QRG MASSSET (Case), PDF p. 482 |
| V17 | `v17_grav_plus_force.bdf` | 101 | Reactions sum to net load (GRAV + upward FORCE combined via LOAD card) | < 0.01% | Closed-form (equilibrium only) |
| V18 | `v18_rbe2_offset.bdf` | 101 | u_y at GN/GM satisfy cantilever formula with eccentric load; u_GM = R·u_GN (RBE2 lever-arm) | < 0.1% | Closed-form |
| V20 | `v20_cbush_grounded_spring.bdf` | 101 | u = F/K; CBUSH force = K·u | < 0.01% | Closed-form |
| V21 | `v21_fixed_pinned_tip_load.bdf` | 101 | Pin release `PB=6`: δ = PL³/3EI, root moment = −PL, released end-B moment exactly 0 (DEF-M17 G1) | 1e-10 rel; 0 abs | Closed-form |
| V22 | `v22_clamped_pinned_modal_n20.bdf` | 103 | 20 elements, grid ends clamped, last element `PB=56`: f₁ = (3.92660²/2π)√(EI/ρAL⁴) = 11.30667 Hz, double root (DEF-M17 G2) | < 0.01% | Closed-form |
| V23 | `v23_clamped_pinned_modal_n4.bdf` | 103 | Same at N=4: 11.31450 Hz regression value pinning the congruent mass condensation (DEF-M17 G2b) | 1e-6 rel | **None** — sbeam's own value at N = 4, kept as a regression number; V22 carries the closed form |
| V24 | `v24_rod_axial_torsion.bdf` | 101 | Single CROD, clamped at GA: δ = PL/EA = 1.0e-4, θ = TL/GJ = 1.25e-2, AXIAL = +P, TORQUE = +T, σ = P/A, τ = TC/J (#38 G1) | 1e-10 rel | Closed-form |
| V25 | `v25_strut_pylon_statics.bdf` | 101 | Planar two-strut pylon (CROD + CONROD) under Px = 500, Pz = −1000: N1 = 750√2, N2 = 250√2 by joint equilibrium; reactions balance (#38 G2) | 1e-9 rel | Closed-form |
| V26 | `v26_engine_on_struts_modes.bdf` | 103 | CONM2 100 kg on two massless struts at ±30°: f_x = 35.588127 Hz, f_z = 61.640444 Hz exact 2-DOF closed form; ρ > 0 lowers the pair by < 1 % (#38 G3) | 1e-8 rel | Closed-form |
| V27 | `v27_crod_vs_cbar56.bdf` | 101 | CROD vs CBAR `PA=PB=56` with the same A, J: identical δ, θ, AXIAL, TORQUE; CBAR bending/shear columns 0 (#38 G4) | 1e-12 rel | **None** — two sbeam elements compared with each other; V24 carries the closed form |
| V28 | `v28_bah_wing_modes.bdf` | 103 | BAH wing with a tail boom, mass all in CONM2s (R1 of the wing grids massless, #94): elastic modes 2.454016, 3.753996, 8.702604, 9.002153, 14.50673, 22.15915 Hz; free plunge and pitch below 1e-4 Hz; unit generalized mass | 1e-6 rel (MSC's printed digits) | MSC.NASTRAN (2005) REAL EIGENVALUES table, printed in `models/aero/bah_plane/bah_plane.f06` of the pyNastran repository |
| V29 | `v29_bah_plane_qhh.bdf` | 103 | BAH wing with a tail 0.5 off the wing plane, full-span rebuild of pyNastran's `bah_plane` (#14): Q_hh on the five aerodynamically active elastic modes MSC prints, at Mach 0 and 0.2 and k = 0.001 to 10 (30 blocks), real and imaginary parts; the steady block against MSC's k = 0.001 block | 1e-4 of each block's largest term; 1e-5 for the steady block | The `QHH` MSC.NASTRAN wrote for that model, `tests/integration/data/bah_plane_qhh.op4` |

| V30 | `v30_goland_gust.bdf` | 146 | Goland wing, clamped, in a triangular gust by the Fourier method (#16; gates of `25_notes/dynamic_gust_sol146.md`, tests `tests/solver/test_sol146.py`, `tests/aero/test_gust_column.py`). G1: mid-span section lift of an AR 20 wing in a sinusoidal gust against Sears at k = 0.1, 0.4, 1, 2. G2: the gust force at ω = 0 is the trim solution's incidence column, and the loads with every mode kept are the direct static solution. G3: the Fourier series of a one-mode oscillator under a 1 − cos force against the equation integrated in time. G5: the period rules refuse or warn. G7: a 5435 kg rigid aircraft free in plunge in a gust 50 chords long against the quasi-steady plunge equation integrated in the test (peak acceleration 1.767 against 1.785 m/s²). From #148, against the modal equations integrated in time with steady aerodynamics (`_TimeMarch` in the test): the discrete-gust run with 16 modes at k → 0 (tip deflection 0.02 %, root shear 0.08 % of peak); an aircraft free in plunge and pitch with four elastic modes at 100 m/s (peaks 2.6 to 2.9 % below the quasi-steady ones in a gust of 50 chords, 1.1 to 1.4 % at 100); a lateral and a vertical gust on a model with a fin; a section cut over aerodynamic boxes. Guards from the review: forces and support reactions close to 1e-8 with 8 and 16 modes, restrained and free in plunge; a 0.064 Hz elastic mode beside a 15 kHz one is not taken as rigid; a lateral gust on a fin is the `SIDES` column | G1 3 %; G2 1e-12 and 1e-8; G3 0.5 %; G7 5 % | Sears: [NASA-CR-172232] Table I p. 27. Closed forms. **No MSC or ZAERO number**: HA146C (G6) does not run |
| V31 | `v31_goland_turbulence.bdf` | 146 | The same wing in von Kármán turbulence (`RLOAD1`, `RANDPS`, `TABRNDG`; L/U = 7.62 s). G4: ∫S df = WG² for both spectra; RMS and N₀ of a one-mode system. G8: correlation coefficients ±1 and 0 on constructed transfer functions. On the deck: the input RMS over 0 to 17 Hz is 0.989 of WG; root shear and bending RMS are the static load of the RMS gust within 2 %, because the gust power lies far below the first mode, while the root torque carries resonant power of the 14.1 Hz torsion pair (7 % above static); N₀ of a straight spectrum against the hand integral; the two wings are images | G4 0.5 %; deck 2 % | Closed forms; the spectrum of [MSC-QRG-2024-1] p. 2894 |

V1–V7 use: E=2.0×10¹¹ Pa, ρ=7850 kg/m³, A=0.05 m², I=8.333×10⁻⁴ m⁴, L=1.0 m, 10 CBAR elements. V8–V31 use parameters defined in their BDF files; see `tests/integration/test_verification.py` for exact values (V30 and V31: `tests/solver/test_sol146.py`).

### Integration tests — shipped sample decks (VAL2)

The V-suite above gates its own decks under `tests/integration/bdf/` (L = 1 m, A = 0.05 m²). `tests/integration/test_sample_verification.py` separately gates the **shipped** closed-form decks — the four named in `CLAUDE.md` "Verification Test Cases" (L = 10 m, A = 0.1 m², 10 CBAR elements), plus the offset-tip-mass coupled bending-torsion deck added 2026-08-01:

| Deck (under `sample/`; folders and purposes: [`sample/README.md`](../../sample/README.md)) | SOL | Checks | Tolerance | External reference |
|------------------|-----|--------|-----------|--------------------|
| `val_cantilever_static.bdf` | 101 | Tip Tz = PL³/3EI; tip Ry = PL²/2EI; root reactions Fz = P, My = −P·L | rel 1e-9 | Closed-form |
| `val_ss_static.bdf` | 101 | Mid-span Tz = PL³/48EI; P/2 at each support | rel 1e-9 | Closed-form |
| `val_cantilever_modes.bdf` | 103 | f₁ (β₁ = 1.875104) ≈ 2.578 Hz; f₂ (β₂ = 4.694091) ≈ 16.159 Hz; ascending order | rel 1e-5 / 2e-4 | Closed-form |
| `goland_wing_modes.bdf` | 103 | Flaps demo Goland wing with a massless RBE2 + PLOTEL outline (#107: frequencies and PHIX unchanged, outline follows u + θ × r, tip chord twists in mode 5); flap / torsion 7.370 / 14.119 Hz (Flaps 2.3.4). Tributary, cg = 0 variant: 49.48 / 87.10 rad/s closed form. MODEXP export read back by pyNastran | rel 5e-3; OP4 1e-12 | Flaps 2.3.4 (`flaps_env/docs/demo_results.md`) for 7.370 / 14.119 Hz; closed-form for the cg = 0 variant; pyNastran for the OP4 read-back. Gate: `tests/results/test_modal_export.py` |
| `tests/integration/bdf/gaf_table_wing.bdf`, `ha144a_fullspan_sbeam.bdf` | 103 | GAF export (#12; gates of `25_notes/matrix_gaf_export.md`): rigid heave and pitch columns of Q_hh on HA144A at M 0.9, k = 0 give MSC's rigid C_Zα 5.071 and C_Mα −2.871 ([DTIC-ADA370433] Table 3.1.1); Q_hh on its elastic modes equals the a-set product of the SOL 144 ROM path, and the ROM result itself on the restrained wing; block order; a complex `QHHL` read back by pyNastran; a regression snapshot of the deck's seven blocks (`tests/solver/test_gaf.py`, `tests/parser/test_gaf_cards.py`, `tests/results/test_modal_export.py`, `tests/compat/test_op4_roundtrip.py`) | rel 0.005 (MSC's four figures); rel 1e-12 between routes | MSC printed table; pyNastran |
| `sample/goland_wing/goland_wing_rfa.bdf` | 103 | Rational-function fit and state space (#147; gates of `25_notes/rfa_state_space.md`, tests `tests/solver/test_rfa.py`, `tests/results/test_rfa_export.py`): `A0` is the k = 0 block of `QHHL`; one zero eigenvalue on an aircraft free in plunge, and an unstable real root when `A0` is fitted; damping slope against the doublet lattice; Theodorsen's function in closed form; gust response and monitor-load transfer functions against SOL 146, on the wing and on a wing with a tail; the Goland flutter point from the state matrix against p-k on the exact Q and against Flaps; the state matrix rebuilt from the written files. |
| `sample/goland_wing/goland_wing_flutter.bdf` | 145 | Flutter by the PK method (#149; gates of `25_notes/flutter_sol145_pk.md`, tests `tests/solver/test_sol145.py`, `tests/results/test_f06_sol145.py`). G1, G3: the solver on MSC.NASTRAN's own `QHH` and eigenvalues for the BAH wing with a tail, with MSC's interpolation, against every oscillatory root and the real roots of the flutter summary MSC printed. G2: V29's deck end to end against MSC's flutter point. G4, G5: the Goland flutter point against Flaps and against the state space of #147. G6: the speed at which a real root crosses zero against the static divergence eigenproblem. G7: MSC's summary lines rebuilt character for character. |
| (no deck) | — | Doublet-lattice kernel (#14; gates of `25_notes/dlm_rfa_flutter_gust.md`): Blair's benchmark, AR 2 wing, 3 × 3 boxes a side, M 0.5, k = 1, plunge: C_L = −2.5038 + 2.8453i and the nine box ΔCp; mid-span section lift of an AR 20 wing in plunge and pitch at k = 0.1, 0.3, 1.0 against Theodorsen; the increment element by element against PanelAero on swept, raised-tail-and-fin and dihedral cases; rigid-motion downwash; a `WKK` of 2 doubles Q at every k (`tests/aero/test_dlm_kernel.py`, `tests/aero/test_unsteady.py`, `tests/compat/test_panelaero_dlm.py`) | 0.1 % (Blair); 3 % and 2° (Theodorsen); 1e-6 (PanelAero); 1e-12 | [WL-TR-92-3028] p. 140; [NACA-R-496]; [PANELAERO] |
| `sample/goland_wing/goland_wing_gaf.bdf` | 103 | **Goland wing against Flaps** (#145; gate `tests/integration/test_goland_flutter.py`, flutter solved in the test): with Flaps' two modelling choices applied in the test (box force at mid-chord, steady part from the kernel), the flutter point of Flaps' own doublet lattice on the same 4 × 12 mesh; as shipped, the speed Flaps converges to with mesh refinement | 1 % on speed and frequency; 1 % on the converged speed, 2 % on frequency | Flaps 2.3.4 `goland.fp`, as printed: flaps_env `docs/demo_results.md` |
| `val_free_free_modes.bdf` | 103 | Six rigid-body modes < 1e-3 Hz; mode 7 elastic (>1e3 separation); f₇ (β = 4.730041) ≈ 16.407 Hz | 1e-3 Hz / rel 2e-4 | Closed-form |
| `beam_vib.bdf` | 103 | Massless cantilever, tip CONM2 (#94): bending pair f = √(3EI/mL³)/2π ≈ 0.3559 Hz, axial f = √(EA/mL)/2π ≈ 22.51 Hz; three modes returned for `ND = 5`, with the warning | rel 1e-9 | Closed-form |
| `val_cantilever_offset_mass_modes.bdf` | 103 | Coupled bending-torsion pair from a transverse-offset tip CONM2: f₁ ≈ 0.1489 Hz, f₂ ≈ 0.7466 Hz vs the tip-dominant 2-DOF closed form (Rayleigh beam-mass corrections); twist participation Rx·d/Tz ≈ +0.10 / −0.99; zeroing the offset decouples the families | rel 2e-3 | Closed-form (2-DOF, with Rayleigh corrections) |
| `val_lateral_aileron_rudder.bdf` | 144 | **V-LAT2** (gate `tests/aero/test_lateral_cases.py`, #10): AR 8 wing + fin, aileron pair (one AESURF, CID1/CID2) + rudder, `SUPORT 46`, steady roll and steady sideslip. Rudder `CY_δr > 0`, `CMZ_δr > 0`, `CMZ/CY` = force-centroid arm; `CY_δr/CY_β,fin` within ±15 % of the thin-airfoil flap factor τ(E = 0.25) = 0.609; aileron `C_lδa` in the strip-theory band [0.6, 1.0]; pair hinge moment = 2 × one half; both trims equal the 2×2 solve of the solver's restrained derivatives, `AIL < 0` for `ROLL > 0`, `RUD < 0` for `SIDES > 0`; monitors carry Fy/Mx/Mz; CLI writes f06 + both CSVs. `SUBCASE 3` (#6): engine-torque `MOMENT` (+Mx, clockwise propeller) trims `AIL < 0` equal to the 2×2 restrained solve against `−[Q/(qSb), 0]` — the handedness gate | 1e-10 / band / 1e-8 rel | Closed-form bands for two numbers only: rudder effectiveness (thin-airfoil τ) and aileron rolling power (strip theory). **None** for the trims, signs, hinge moments and monitors, which are compared with the solver's own derivatives. No MSC or ZAERO number |
| `val_thrust_trim.bdf` | 144 | **V-THR** (gate `tests/aero/test_thrust_trim.py`, #6): AR 8 wing + horizontal tail with elevator, engine grid 0.5 below the nose on an `RBAR` pylon, `SUPORT 135` (surge free), one `TRIM` in three subcases (no load / `LOAD` combination / direct `FORCE`). Trim shift = the solver's own Schur reduction of the applied load alone; rigid 2×2 closed form on a stiffened copy with `ΔCm = T·(z_cg − z_T)/(qSc)` (surge free) and `T·(z_ref − z_T)/(qSc)` (`SUPORT 35` variant); direct set ≡ combination bit for bit, doubling `T` doubles every shift; closure ≈ 0 in all six components, `m·URDD1 = T + Fx_aero`; nose `MONSECT` carries `c1_applied = −T`, `c5_applied = 0.5·T`; derivatives untouched; `GRAV` / `MANVR`+`LOAD` / `DIVERG`+`LOAD` refused; CLI writes the f06 `APPLIED STRUCTURAL LOAD` block, both CSVs and `maneuver_loads.bdf` | 1e-10 / 1e-6 rel / 1e-9 | Closed-form for the rigid 2×2 trim shift on a stiffened copy. **None** for the rest (the solver's own Schur reduction, closure, bit-for-bit repeats). No MSC or ZAERO number |
| `ha144a_fullspan_dmij.bdf` | 144 | **#104** (gate `tests/aero/test_aero_matrices.py`): the full-span HA144A deck with its 0.1° wing incidence as MSC's `DMIJ W2GJ` and its identity WKK as `DMIK WKK`; both subcases (q = 40, 1200 psf) trim to `ha144a_fullspan_sbeam.bdf` (native `W2GJ`), trim variables and displacements; a non-uniform `DMIK WKK` gives the same corrected operator as the native `WKK` bit for bit; pyNastran reads all 224 terms to the same values | rel 1e-12 / exact | **None** for the trim: it is compared with sbeam's native-card deck. pyNastran for the 224 matrix terms. The native deck is gated on MSC's printed HA144A output (AAUG 2023.1 PDF p.233–237) and on the ASTROS*/ZAERO Applications Manual Table 3.1.1 — see the SOL 144 note below |
| `pylon_strut_engine.bdf` | 101 | Strut-braced engine pylon (CBAR wing + spine, CROD + CONROD struts, CONM2 engine; 1g + thrust and 1g): free body of the engine grid closes to 1e-9 (rod forces + spine end-B force + applied load = 0), root reactions = GPWG weight and thrust, CONROD stress = P/A like the CROD, both rod f06 blocks present (#38) | 1e-9 rel | Closed-form (equilibrium only) |

Two conventions differ from the V-suite and matter when reading the module:

- **Beam properties are read back out of the parsed deck** (`_beam_props`), not declared as module constants, so a deck edit cannot silently drift away from the value a test compares against.
- **The static tolerance is round-off, not engineering.** The consistent Euler-Bernoulli formulation is exact at the nodes for point loads (measured error ~1e-13 relative), so `rel = 1e-9` is three decades above round-off. The modal gates carry genuine discretisation error and sit 6–11× above it.

The sample decks load in **−Z** (the V-suite loads −Y), and the gates assert signs, not magnitudes — a convention flip fails.

**SOL 144 gates with an external number.** The table above lists the decks under VAL2 only.
These gates sit in `tests/aero/` and `tests/results/` and have no row here:

| Deck | Gate | External reference |
|------|------|--------------------|
| `ha144a_fullspan_sbeam.bdf` | `tests/results/test_f06_sol144_labels.py` — derivative frame, restrained derivatives, hinge moments, box pressures and forces | MSC HA144A output, AAUG 2023.1 Listing 7-2, PDF p.233–237 |
| `ha144a_fullspan_sbeam.bdf` | `tests/aero/test_ha144a_rigid_derivs.py` — six rigid longitudinal derivatives | ASTROS*/ZAERO Applications Manual (DTIC ADA370433) Table 3.1.1, which tabulates MSC's values |
| `val_vlm_byu_wing.bdf` | `tests/aero/test_val_byu_wing.py` — rigid CL, CM | VortexLattice.jl example, itself checked against AVL |
| — | `tests/results/test_gpwg_print.py` — GPWG print layout | MSC HA144B output, AAUG 2023.1 PDF p.269 |

The per-step gate tables in `05c_sol144_maneuver.md` (V-C3, V-SEC, V-TSEC, V-TMON) do not carry
this column yet.

### Gust load cases — S-GUST / V-GUST / P-GUST (issue #1)

FAR/CS 23.341 quasi-static gust cases split across the preprocessing tool and the
solver (`05c_sol144_maneuver.md`). The tool's gates live in `tests/tools/`, the
solver's in `tests/aero/` and `tests/parser/`.

| ID | Case | Gate | External reference |
|----|------|------|--------------------|
| S-GUST1 | Imperial identity | consistent-units `Δn` reproduces the regulation's own `498` constant within 0.2 % (`498 ≡ 2/(ρ₀·1.6878)`) — the external, non-circular anchor | FAR/CS 23.341 — the regulation's own `498` constant |
| S-GUST2 | ISA atmosphere | `ρ` at 0 / 20,000 / 50,000 ft vs published tables, 0.5 % | ISA table values; the test does not name the table it took them from (*unverified* source) |
| S-GUST3 | `U_de` schedule | 50/25/66 fps below 20,000 ft, tapering to 25/12.5/38 at 50,000 ft; both unit systems; above the schedule raises | FAR/CS 23.333(c) `U_de` schedule, as transcribed in the design note |
| S-GUST4 | Bounds & trends | `0 < K_g < 0.88`; `Δn` rises with `V`, falls with `W/S` | **None** — bounds and trends |
| S-GUST5 | Flagship end-to-end | μ, `K_g`, `n` recomputed from the **parsed deck** (VAL2 discipline), matching the design note | **None** — recomputed from the deck with the same formula; matches the design note's own worked table |
| S-GUST6a | Generated deck | parses; TRIMs carry the right `q` and leave `URDD3` for `GUSTLF` | **None** |
| V-GUST1 | Trim closes | `lift == n·W` (rel 1e-6); `URDD3` is the card's `−n·g`; trim stays determined | **None** — closure |
| V-GUST2 | The ± pair | straddles 1 g; incidence and elevator ordered **relative to each other**, never absolutely | **None** |
| V-GUST3 | Down-gust | the `n < 0` case solves, with positive `URDD3` and negative incidence | **None** |
| V-GUST4 | Loads flow through | monitor and section-cut loads produced as for any maneuver | **None** |
| V-GUST5 | f06 block | present and correct; recorded sea level prints as a value, not "NOT RECORDED"; `URDD3` reported PRESCRIBED | **None** |
| V-GUST6 | Non-regression | a deck without `GUSTLF` emits no gust block | **None** |
| V-GUST7 | **DEF-M20 guard** | negative `URDD3` against an absent/z-up RCSID warns; the z-down flagship stays silent | **None** |
| P-GUST1–6 | Parse rejections | unknown TRIMID; TRIM also prescribing `URDD3`; `G ≤ 0`; bad `ASRC`; `KG` outside `(0, 0.88)`; negative recorded provenance | **None** — `GUSTLF` is an sbeam card; no vendor defines it |

`sample/cessna210_flagship/cessna210_flagship_gust.bdf` is generated output, committed with its
generating command in the header — regenerate it rather than hand-editing.

### Coverage

Every `pytest` run automatically emits a per-file branch-coverage table (configured via `addopts` in `pyproject.toml`). No extra flags needed:

```
pytest
```

To enforce the ≥85% floor on the three gated modules (`solver/`, `assembly/`, `parser/`) explicitly — use this command for CI gates or pre-merge checks:

```
pytest --cov=sbeam/solver --cov=sbeam/assembly --cov=sbeam/parser --cov-fail-under=85
```

`sbeam_tools/viewer/` coverage is included in the default report for visibility but is **not** subject to the 85% floor — it requires Streamlit `AppTest` integration tests (TEST1) to reach a meaningful level.

---

## Known Limitations

Restrictions that apply to a model the solver will otherwise accept. This is an **index**,
not the authoritative statement — the per-card rules live in the "Constraints and
Limitations" table of
[`02_card_reference.md`](02_card_reference.md#constraints-and-limitations), and the
aeroelastic ones in
[`05_aeroelastics.md`](05_aeroelastics.md#validation-status--known-limitations). Add new
restrictions there first, then link them here. Where a restriction is a difference from MSC
NASTRAN or ZAERO, its row in [`12_deviation_register.md`](12_deviation_register.md) gives
the vendor's behaviour and the manual page.

**Theory**

| Limitation | Detail |
|------------|--------|
| Euler-Bernoulli beams only | Transverse shear deformation is neglected; no Timoshenko option. Short, deep beams (low L/h) are over-stiff |
| Uniform cross-section elements | No tapered CBAR — taper must be modelled by subdividing into stepped-constant elements |
| Consistent mass matrix only | No lumped-mass option |
| Linear static / linear modal | No geometric or material nonlinearity, no buckling (SOL 105), no enforced displacements |

**Coordinate systems**

| Limitation | Detail |
|------------|--------|
| `CORD2R` only | `CORD2C`, `CORD2S` and `CORD1R` are not supported; the parser raises `ValueError` |
| All computation in basic CID 0 | `CP` and `CD` are input/output transforms only. See [DOF Numbering Convention](#dof-numbering-convention) |
| SPC and element directions are basic-frame; a rotated `CD` is refused where it matters | sbeam does not rotate a grid's degrees of freedom into its `CD` frame. A grid with `CD ≠ 0` is accepted only when nothing names a direction at it: a partial component set on GRID `PS`, SPC, SPC1, SUPORT, RBE2, RBAR or RBE3, a CBAR orientation vector at GA, or any CBUSH **refuses the deck** (#65; MSC QRG 2024.1 PDF p.1944). Whole triads (`123`, `456`, `123456`) are frame-free and accepted. `CD` then only rotates the printed displacements, eigenvectors and SPC forces |

**Loads and constraints**

| Limitation | Detail |
|------------|--------|
| `GRAV` requires `CID = 0` | Body acceleration is defined in the basic frame only; a non-zero `CID` raises `ValueError` at parse time. Resolve the direction into basic before writing the card |
| `SPC` enforced displacement must be `0.0` | Non-zero `D` is rejected; enforced-motion support is a Phase 3 item |
| `CBAR` offsets not supported | `W1A`/`W2A` are not honoured; use a short rigid element (`RBAR`/`RBE2`) to model the offset |
| `CBAR` orientation vector form only | The `G0` grid-ID orientation form is not supported — use `X1/X2/X3` |
| `CBUSH` restrictions | MSC layout (#62). `CID` 0 or a CORD2R; a grounded or coincident-grid spring needs a `CID`; GO and `OCID` are refused; the spring sits at `S` along GA–GB on rigid links (#97); massless; `PBUSH` damping (`B1`–`B6`) is deferred to the dynamic solvers |
| `CROD`/`CONROD` rod-only grids | No AUTOSPC: a grid touched only by rods has free rotations and must have them SPC'd; rod mass carries no torsional inertia; no `PLOAD1`/thermal element loads (#38) |
| Known-unsupported cards refuse the deck | `PLOAD1`/`PLOAD4`, `CBEAM`/`PBEAM`/`PBARL`, `CORD2C`, `MPC`, dynamic loads, … are counted and the parse raises one `ValueError` instead of dropping them silently (#45). Table and alternatives: `02_card_reference.md` "Unsupported cards"; PLOAD1 support itself is parked |
| SOL 146 is a gust response only (#16) | One-dimensional gust, vertical or lateral; no applied dynamic load, no control input, no enforced motion. Frequency lists are `FREQ1` (evenly spaced). Output is monitor points and section cuts. Baseline mass only. Full list: `12_deviation_register.md` §7 |
| SOL 145 is the PK method only (#149) | No K, KE or sweep methods, no flutter eigenvectors, no control systems. Aerodynamics are computed at each iterated k, so a run costs one doublet-lattice solution per iteration of each root at each speed. Roots slower than 1e-4·2V/REFC are counted as rigid-body roots at zero. Full list: `12_deviation_register.md` §8 |
| `MAT1` thermal fields ignored | `A`, `TREF` and `GE` are parsed but unused — there is no thermal load path |

**Propulsion**

| Limitation | Detail |
|------------|--------|
| No propulsion *model* | There is no propeller, no actuator disc and no slipstream. The VLM sees one freestream over the whole model. Powered **aero** effects — slipstream dynamic pressure, swirl, propeller normal force, tail immersion — enter **only** through the `W2GJ`/`WT2`/`CPINJ` correction cards built from powered CFD or flight-test data, and are frozen at the single power setting they were built for. Thrust and engine torque themselves are ordinary `FORCE`/`MOMENT` loads selected by `LOAD` in the trim subcase (#6, `05c` "Applied structural load in a trim"; handedness rule charter §10). See [`../20_theory/02_realistic_airplane_sol144.md`](../20_theory/02_realistic_airplane_sol144.md) §7 |
| Applied loads are not carried through `MANVR` | A SOL 144 **trim** subcase takes a `LOAD` set; an `MANVR` (transient) subcase carrying `LOAD` raises rather than dropping it from the time history. Constant-load carry-through is filed as #50 |

**Output**

| Limitation | Detail |
|------------|--------|
| Results frames | The `.f06` DISPLACEMENT and SPCFORCE blocks are written in each grid's `CD` frame (NASTRAN's "global" system). CBAR element forces are in element local axes; CBUSH forces are in basic CID 0. The viewer result tables report basic CID 0 throughout |

For aeroelastic limitations (`SPLINE1` not implemented, `AEROS` `ACSID` must be parallel to basic,
`BODYATT` `CID = 0`, body-panel geometry rules) see
[`05_aeroelastics.md`](05_aeroelastics.md#validation-status--known-limitations) and the
card table. Open defects and unresolved questions are tracked in
[GitHub issues](https://github.com/Sean074/sbeam/issues) (mission + milestone map:
[`../30_future/00_backlog.md`](../30_future/00_backlog.md)).

---

## Version and Phase

| Phase | Capability | Status |
|-------|------------|--------|
| 1 | SOL 101 Static analysis | Complete |
| 1 | SOL 103 Normal modes | Complete |
| 1 | BDF cards: CORD2R, GRID, CBAR, PBAR, MAT1, SPC/SPC1, FORCE, MOMENT, LOAD, PLOTEL, CONM2, EIGRL | Complete |
| 2 | BDF cards: RBE2, RBE3, CBUSH, PBUSH, RBAR | Complete |
| 3 | BDF cards: CROD, PROD, CONROD — rod element behind the line-element registry (`assembly/elements.py`), engine-pylon struts (#38) | Complete |
| 2 | BDF card: GRAV (gravity body load; CID=0; f = M×a via consistent mass matrix) | Complete |
| A | Steady VLM aeroelastics: card parsing, panel meshing, AIC + integration matrices, AIC corrections (Wkk, WT2), section force/moment correction synthesis, body-panel total-moment corrections | Steps 39–45 + A9 (cruciform) + A10 (decoupled strip) complete; A7/A8 warnings open |
| B | Structural coupling splines: SPLINE2/BODYATT/LOADINJ → g_slope/g_disp/g_load; flexible aero stiffness Q_aa | Complete (Step 48 SPLINE1 surface spline deferred) |
| C | SOL 144 static aeroelastic trim: Schur trim solve, rigid + elastic-restrained derivatives, hinge moments, divergence sweep, balanced-maneuver loads (Step 53), monitor points, load exports | Essentially complete (AE8b unrestrained mean-axis derivatives + optional Step 54 CPINJ open) |
| G0 | DLM-free transient maneuver loads (sbeam MANVR card set): direct restrained solver + free-flight modal solver, MASSCASE sweeps, per-sample section loads + envelopes | Complete (Steps 59–63, 68; G0-d unsteady corrections conditional, G0-e closed-loop parked) |

The authoritative open-items list is GitHub issues (mission + milestone map:
`docs/30_future/00_backlog.md`; parked items in `02_parked.md`). SOL 108/109/111/112 are parked —
superseded for the loads mission by the G0 solvers and SOL 146.

**Version strategy (2026-08-04, R13):** version numbers are decoupled from phase
completion. A release is cut whenever the slim release gate passes (see
`08_release_process.md`) — roughly monthly or every handful of steps — bumping the minor
version each time. The classifier moves to `4 - Beta` when the loads-mission near-term
items (gust cases, case matrix, envelope report) have shipped.
