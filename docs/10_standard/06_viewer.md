# Viewer — Pre/Post-Processing

## Overview

The sbeam viewer is a **Streamlit** web application providing:
- Model display and interrogation (pre-processing)
- GPWG mass and CG summary
- Case control definition and BDF export
- Results display (post-processing)

The viewer lives in the toolchain package, `sbeam_tools/viewer/` (moved from `sbeam/viewer/`
by #34), and needs the `viewer` extra (`pip install -e .[viewer]`). Launch it with:

```
sbeam-view          # = streamlit run sbeam_tools/viewer/app.py
```

---

## Module Structure

```
sbeam_tools/viewer/
├── launch.py           # `sbeam-view` console entry point
├── app.py              # Main Streamlit app; routing and session state
├── geometry.py         # 3D model display functions (Plotly)
├── results_view.py     # Results post-processing display
├── case_control_ui.py  # Case control form and BDF export
├── aero_view.py        # Aero box mesh + cp colour map (S44); spline-deflected box overlay (S57); per-surface span-loading figure + rigid S&C derivative table (A-GUI2); cp corrected/uncorrected/Δ views + dihedral helper (A-GUI4); corrected/uncorrected/Δ rigid-derivative table (A-GUI5); body-panel colour/legend split (AC5)
├── aero_correction_view.py  # Aero Correction tab: CFD/test section data → W2GJ+AECORR(WT2) cards, injected into the model + full corrected-BDF export (A-GUI3/A-GUI4); Stage 6 = cruciform body-panel total-moment match (A9)
├── sol144_authoring.py     # P12 pure logic: SID allocation, the candidate model of a card edit, the loaded-card rule, check_case_control (Streamlit-free). What a maneuver case is lives in sbeam_tools/cases/maneuver.py (#114)
├── sol144_authoring_ui.py  # P12 Aeroelastic Authoring tab: per-family card editors, driver/snippet export
├── session_deck.py     # The session's deck as text; commit(): every card edit is written into the text and re-parsed (#113)
├── widget_keys.py      # wk(): widget keys that carry the deck's number in the session (#123)
├── monitor_view.py     # Monitors drawn on the model from the solver's plans: reference points, members, cut planes (#116)
├── docs_view.py        # Documentation page: draws the pages shipped with the package (#129); the logic is in sbeam_tools/common/user_docs.py
└── format_utils.py     # Shared 5-sig-fig number formatting for tables/metrics (fmt / fmt_mass / style_numeric) (A-GUI4)
```

---

## Pre-Processing Pages

### 1. Model Load

A deck is opened in one of three ways, all from the sidebar and all through one loader
(`_load_deck` in `app.py`, #111):

| Route | How | `INCLUDE` |
|---|---|---|
| **Sample deck** | "Open from disk" → pick from the list of every `*.bdf` / `*.dat` under `sample/` (`list_sample_decks`) → **Open**. The list is shown only when the `sample/` folder exists beside the packages (a source checkout; a wheel does not ship it) | Resolves |
| **Path** | "Open from disk" → type the path of a deck → **Open**. A typed path wins over a picked sample | Resolves |
| **Upload** | The file uploader | **Does not resolve** |

A deck opened from disk is parsed where it stands, so a relative `INCLUDE` is found in the
deck's own folder. An upload has no folder: its text is parsed from a temporary file, and a
deck that uses `INCLUDE` fails with "INCLUDE file not found" and a line saying to open it by
path. The six `cessna210_flagship` drivers are decks of this kind.

Three files under `sample/` are listed but are not decks to open alone (`sample/README.md`):
the two body-panel overlays and the MSC archive listing `HA144A.bdf`. Opening one shows the
parser's reason.

Opening a deck by any route first puts every model-dependent session key back to its
default (`_session_defaults`), so no result, authored card, correction or selection of the
previous deck survives. A file that cannot be read or parsed leaves no model loaded.

The viewer accepts two file types (`*.bdf` or `*.dat`). File type is detected automatically by scanning for a `SOL` statement before the first `BEGIN BULK` line (`_has_case_control(content: str) -> bool` in `app.py`).

| File type | Parser called | Session state result |
|-----------|--------------|---------------------|
| Bulk-data file (no `SOL`) | `parse_bulk_file()` | `bulk_data` set; `case_control = None` |
| Run file (has `SOL`) | `parse_bdf()` | `bulk_data` and `case_control` both set |

**Parse summary (shown after upload):**
- Bulk-data load: grid count, CBAR count, RBE3 count, RBE2 count, CONM2 count, material count, load sets, SPC sets; caption "No case control — define via Case Control tab."
- Run file load: SOL type, subcase count, grid count, CBAR count, RBE3 count, RBE2 count, CONM2 count, load sets, SPC sets.
- Parser warnings (unrecognised cards) shown in an expandable section.

### 2. Model Display

Implemented in `geometry.py` using **Plotly** 3D scatter and line traces.

**Public API:**

```python
build_model_figure(bulk: BulkData, selected_gid=None, selected_eid=None, load_sid=None) -> go.Figure
build_deformed_figure(bulk, displacements, grid_index, scale=1.0, load_sid=None) -> go.Figure
build_mode_figure(bulk, mode_shape, grid_index, scale=1.0, freq_hz=0.0, camera=None, height=600, phase=0.25) -> go.Figure
```

Builds Plotly 3D figures from BulkData. Contains no Streamlit imports — safe to call in unit tests.

- `build_model_figure`: original (undeformed) model. `selected_gid` / `selected_eid` highlight the item in orange. Optional `load_sid` renders force/moment arrows.
- `build_deformed_figure`: undeformed ghost (grey, semi-transparent) + deformed overlay for SOL 101 results. Ghost includes CBAR, PLOTEL (grey dashed), RBE3 (red dashed), RBE2 (red solid, opacity 0.5), CBUSH (zigzag grey), and RBAR (solid grey). Deformed overlay includes CBAR lines (orange), grid nodes, PLOTEL (grey dashed), RBE3 (red dashed), RBE2 (red solid), and RBAR — all displaced with the solution. Optional `load_sid` renders force/moment arrows.
- `build_mode_figure`: undeformed ghost (CBAR grey, PLOTEL grey dashed, RBE3 red dashed, RBE2 red solid, CBUSH zigzag grey, RBAR solid grey, all semi-transparent) + static mode shape for SOL 103. `phase` (0.0–1.0) controls amplitude as `scale * sin(2π × phase)` — 0.25 = +max, 0.75 = −max. Optional `camera` (Plotly camera dict) sets the initial view orientation. Optional `height` (px) sets the chart height. Scene axis ranges are locked to the ±`scale` amplitude extent with 15% padding via `autorange=False` so the view does not shift as the user scrubs the phase slider.

**Trace strategy:**
- GRIDs: split across two legend-visible `Scatter3d` traces. `"GRIDs"` (unconstrained): solid dark grey `#333333`, size 6. `"GRIDs (SPC)"` (constrained by any SPC/SPC1/Grid.ps): red fill `#cc2222` with grey outline `#888888` width 2, size 12, label includes DOF string (e.g. `G1\n123456`). Selected GRID: separate `showlegend=False` trace, orange `#ff8800`, size 10.
- CBArs: one `Scatter3d` per PID (colour-coded), using `[x_A, x_B, None]` segment encoding. A second invisible midpoint-marker trace (`opacity=0`) carries per-element hover data (EID, PID, MID, A, I1, I2, J, L, PA, PB). Selected EID gets an additional trace in orange at width 8.
- PLOTELs: one `Scatter3d` with `line.dash="dash"` to distinguish from CBArs.
- RBE3s: one `Scatter3d` with `line.color="#cc2222"` (red) and `line.dash="dash"`. One segment per (refgrid → independent grid) connection across all `wt_gc` groups. `hoverinfo="skip"`.
- RBE2s: one `Scatter3d` with `line.color="#cc2222"` (red), solid (no dash). One segment per (GN → GM) connection. `hoverinfo="skip"`. Solid style distinguishes from RBE3 dashed.
- CONM2s: one `Scatter3d` marker trace per CONM2, plotted at the centre of gravity location. Style: open white circle, `marker.symbol="circle-open"`, `marker.color="white"`, `marker.line.color="#333333"` (dark grey outline), `marker.line.width=2`, `marker.size=14` (larger than both unconstrained GRID size 6 and SPC size 12). When the CONM2 has a non-zero offset (`X2` field), the CG is at `grid_position + offset`; an additional `Scatter3d` line segment traces from the grid reference point to the offset CG location, `line.color="#333333"`, `line.width=1`, `hoverinfo="skip"`. Hover text shows: `CONM2 EID\nGID, Mass`. Legend entry: `"CONM2"`.
- Coordinate triad: three short line traces (X/Y/Z in R/G/B), length = max(10% bounding-box diagonal, 1.0).
- Load arrows (`load_sid` provided): one `go.Cone` trace for FORCE loads (green `#22aa44`) and one for MOMENT loads (blue `#3366cc`), both `showlegend=False`. Arrow vectors are the actual force/moment vectors; `sizeref = max_magnitude / (0.15 × model_span)` so the largest arrow spans ~15% of the model. LOAD combination cards are expanded recursively.

**Display items:**
- GRID points: scatter markers labelled with GID; constrained nodes shown in red with DOF string.
- CBAR elements: line traces between GA and GB nodes. Colour-coded by property (PID).
- PLOTEL elements: dashed line traces (distinct colour/style from CBAR).
- RBE3 elements: dashed red line traces from the dependent (reference) grid to each independent grid.
- CONM2 masses: open white circle at the CG location; offset line from grid reference to CG when a non-zero offset is defined.
- Coordinate triad at origin.
- Force/moment arrows (when active subcase has a load set).

**Scene layout (`_apply_layout`):**
All three figure types use `_apply_layout`, which sets `scene.aspectmode = "data"` (preserves physical proportions) and `scene.camera.projection.type = "orthographic"` (eliminates perspective foreshortening). Mode shape figures additionally receive explicit locked axis ranges via `autorange=False`.

**Interactions:**
- Hover on grid: show GID, X, Y, Z, and any permanent SPC constraints.
- Hover on CBAR: show EID, PID, MID, A, I1, I2, J, length, PA, PB.
- Hover on PBAR/MAT1: show cross-section and material properties.
- Click-to-select: highlight selected grid or element; show full card data in a side panel.
- Toggle visibility: grids, CBAR, PLOTEL, grid labels, element labels.

**Display controls:**
- Zoom, pan, rotate (Plotly default 3D controls).
- Reset view button.
- Element/grid label toggle.
- **Show applied forces** checkbox: hides/shows force and moment arrow traces. Defaults to on. When unchecked, `load_sid=None` is passed so no cone traces are added.

### 3. Model Properties Panel

Tabbed panel showing:
- **Grids tab:** table of all GIDs, X, Y, Z, PS.
- **Elements tab:** table of all CBARs (EID, GA, GB, PID, length, PA, PB); followed by an RBE3 sub-table (EID, RefGrid, RefDOFs, Num Indep. Grids) shown only when RBE3 elements are present; followed by an RBE2 sub-table (EID, GN (indep), CM (DOFs), Num Dep. Grids) shown only when RBE2 elements are present; followed by a CONM2 sub-table (EID, GID, Mass, X1, X2, X3) shown only when CONM2 entries are present.
- **Properties tab:** table of all PBARs, PID, MID, A, I1, I2, J.
- **Materials tab:** table of all MAT1s, MID, E, G, nu, rho.
- **Loads tab:** table of FORCE and MOMENT cards per load set.
- **Constraints tab:** table of SPC constraints per set.

### 4. Aero Tab (S44)

Present only when `bulk.caero1s` is non-empty. Renders aerodynamic mesh visualisation and
a rigid steady-state solve at a user-specified angle of attack.

**Controls (left column):**
- **AoA α (°)** / **Sideslip β (°)** — `st.number_input`, defaults 3° / 0°, step 0.5°.
- **Mach** — `st.number_input`, default 0, 0–0.99; the AIC is built at it (AEROS has no Mach since #87).
- **Compute Aero** — builds `AeroModel` (AIC matrix) and calls
  `solve_rigid_cl(..., wg=aero_model.wg, cp_operator=aero_model.ajj_inv_corr)` (the **corrected**
  solve, stored in `aero_result`). When the deck carries a correction card (`bulk.wkks` or
  `bulk.aecorrs`) it *also* runs the **uncorrected** baseline
  `solve_rigid_cl(..., cp_operator=None, mach=aero_model.mach)` (same `wg`, raw VLM + Prandtl–Glauert)
  and stores it in `aero_result_unc` for the span-load overlay. The corrected solve reflects both
  the W2GJ baseline incidence (camber/twist/built-in incidence) **and** any AIC correction
  (WKK / WT2) in CL/CM/cp/section loads — matching the SOL 144 path. Positive `wg` reduces
  lift (SOL 144 sign). Captions flag an active `wg` and/or correction method.
- **Show surface normals** — `st.checkbox` (`key="aero_show_normals"`, default off). When
  ticked, draws each box's outward unit normal (`AeroBox.normal`) as a green arrow rooted
  at its collocation point. Re-renders the cached `aero_model` instantly (no AIC recompute).
- **Cp view** — `st.radio` (`key="aero_cp_view"`), shown only when an uncorrected baseline
  exists (`aero_result_unc`). Selects **Corrected** / **Uncorrected** / **Δ (corr − uncorr)** and
  drives *both* the 3D box-pressure mesh and the span-load curves. Δ subtracts the two cp fields
  per box and renders the 3D mesh with a zero-centred diverging scale (`cp_cmid=0`, colour-bar
  **ΔCp**).
- After compute: **CL (wind)**, **CD (induced)**, **CZ (body)**, **CY**, **CM**, and **Boxes**
  count displayed as `st.metric` (5-sig-fig `format_utils.fmt`). CL/CD are wind-axis (⊥ / ∥ to U∞); CZ is the body-axis
  vertical-force coefficient, `CL = CZ·cosα − CX·sinα` (equal only at α ≈ 0); CD is the Trefftz
  induced drag (`CDi`). A caption restates the axis convention.

**3D figure (right column):** built by `build_aero_box_figure(..., strip=False, cp_cmid=…, cp_title=…)`
— a scene-only mesh: `_add_box_mesh` (Scatter3d wire-frame) + `_add_cp_contour` (Mesh3d quads,
`RdBu_r`) + optional `_add_normal_vectors`. The cp field shown follows the **Cp view** toggle
(corrected / uncorrected / Δcp); for Δcp the contour passes `cmid=0` for a symmetric scale and the
**ΔCp** colour-bar title. The `strip=True` default (used by the SOL 144 results view) keeps the
legacy bottom xy panel; the Aero tab passes `strip=False` because span loading has its own
full-width figure below.

**Body-panel colouring (AC5):** `build_aero_box_figure(..., body_eids=set[int] | None)` splits the
grey wire-frame into an **Aero mesh** trace and a purple (`#9467bd`) **Body panels** trace (own
legend entry; the deflected copy is light purple `#c5b0d5`). A box counts as a body box when
`AeroBox.is_strip` is set (PSTRIP decoupled strip bodies — automatic, no argument needed) **or**
its `caero_eid` is in `body_eids`. Cruciform body panels are plain CAERO1/PAERO1 boxes with no
per-box marker, so their EIDs are remembered in `st.session_state.aero_body_eids` when the Aero
Correction tab's **Build body correction** succeeds; the Aero tab and the SOL 144 deflected view
pass that set through. Before a body correction is built in the session, only strip bodies are
highlighted.

**Full-width results (below the columns), shown after a Compute:**
- **Spanwise loading** — `build_span_loading_figure(boxes, cp_corr, cp_unc=..., aeros=..., mode=…)`:
  two stacked subplots, **one line per CAERO1 surface** — section normal-force coefficient `cn(η)`
  and section pitching-moment coefficient `cm(η)` about each strip's **local ¼-chord** (nose-up +ve).
  Boxes are grouped by `(caero_eid, i_span)` so multi-surface decks no longer merge strips that
  share an `i_span`. `mode` follows the **Cp view** toggle: *corrected* draws corrected solid +
  uncorrected dashed (when present); *uncorrected* draws the baseline solid; *diff* draws the
  per-strip Δcn/Δcm. Hover/tick values use 5-sig-fig (`.5~g`) formatting. A **Show surfaces**
  `st.multiselect` (`key="aero_span_surfaces"`, default all, shown only for >1 surface) thins a busy
  multi-surface plot to a chosen subset via `build_span_loading_figure(..., surfaces=)`; each surface
  keeps a fixed colour (assigned from the full surface set) so hiding one does not recolour the rest.
  Deselecting all shows an info prompt instead of an empty chart.
- **Rigid stability & control derivatives** — `rigid_derivative_table(aero_model, bulk, naming,
  state)` rendered full-width via `st.dataframe`. Reuses the SOL 144 machinery (`build_djx` +
  `compute_rigid_derivs`, rigid `u_a = 0`) so the matrix matches the f06 rigid derivatives. Rows
  are α, β, roll p, pitch q, yaw r + every AESURF control; columns are the six force/moment
  coefficients per radian/label (conventional aero symbols CZ, CY, Cl, Cm, Cn, CX). The
  vertical-force column is body-axis `CZ` — not wind-axis `CL` (which equals `CZ` only at α≈0).
  A **Values** radio (`key="aero_deriv_state"`) selects the AIC operator the derivatives are
  integrated against: **Corrected** (the corrected ΔCp operator, default), **Uncorrected** (the
  raw VLM baseline at the same Mach, via `_uncorrected_cp_operator` — inverts the stored raw
  `aero_model.ajj` with the Göthert 1/β + Γ→ΔCp 2/chord scaling, swapped in through
  `dataclasses.replace`), or **Δ (corr − uncorr)**. The radio appears only when an uncorrected
  baseline exists (a correction card is present); otherwise the corrected table shows alone.
  (`naming="raw"` for the SOL 144 names ANGLEA/CMY… remains available programmatically for f06
  cross-checks but is no longer surfaced as a UI toggle.) Hidden when no AEROS card is present.
- **Per-surface coefficients (body axis)** — the multi-surface CZ/CY/CM breakdown table (when
  >1 surface). Per-surface contributions are body-axis (so they sum to the body-axis totals);
  the whole-aircraft wind-axis `CL` is the rotated total shown in the metrics above.

**Session state keys:**
| Key | Type | Description |
|-----|------|-------------|
| `aero_model` | `AeroModel \| None` | Built by `build_aero_model(bulk)` |
| `aero_result` | `dict \| None` | Corrected `{cp, cl_section, CL≡CZ, CX, CL_wind, CD_wind, CY, CM, per_surface, …}` from `solve_rigid_cl`. Since DEF-M2 (2026-08-01) these totals are true body-axis components, identical to the skj integration — so the tab's CZ/CM metrics and its S&C derivative table (which has always gone through `compute_rigid_derivs`/skj) now agree on canted decks; previously they differed by `1/cos Γ`. |
| `aero_result_unc` | `dict \| None` | Uncorrected baseline solve (only when a correction card is present), else `None` |

All three keys are reset to `None` on new file upload (same pattern as `sol101_result`).

### 5. Aero Correction Tab (A-GUI3 / A-GUI4)

Present only when `bulk.caero1s` is non-empty (the tab immediately right of **Aero**).
Implemented in `aero_correction_view.py` (`render_aero_correction_tab(bulk)`); a front end over
`sbeam_tools.corrections.section_data` / `sbeam.aero.section_correction` that turns a table of **experimental / CFD section
coefficients** into **W2GJ + AECORR(WT2)** correction cards for one flight **condition** (Mach +
operating α and β) and injects them into the in-session model so the **Aero** tab runs the corrected
solve, and/or exports a self-contained corrected BDF.

**Workflow (top to bottom):**
1. **Section-data table** — **Download section-data template (CSV)** (`_template_csv`, one row per
   span strip of every CAERO1, flat-plate defaults) and an expander documenting the schema, then an
   **Upload section-data CSV** `st.file_uploader`. Uploads are run through
   `section_data.validate_section_data` (errors shown inline) and stored in `aero_corr_df`. The
   loaded table is echoed via `st.dataframe`. The tidy schema is
   `caero, eta, mach, var, a_lo, a_hi, cn_a, a0, cm_a, cm0, xref` — local-chord-normalised
   coefficients, slopes **per degree**, moment **nose-up +**.
2. **Blocks in the table** — `available_conditions(df)` listed as a table (CAERO × Mach × region).
3. **Build condition** — a **Mach** selectbox plus **two** operating-angle inputs, **Operating α (°)**
   and **Operating β (°)** (they can differ). Each surface is corrected on **one** axis chosen by its
   table `var`: an ALPHA surface uses α, a BETA surface uses β (`section_data.surface_var`). A
   per-surface status table shows `var`, the axis, the operating value, the resolved `[a_lo, a_hi]`
   region (`operating_region`, or ✗ none), and the surface dihedral **Γ** (`aero_view.surface_dihedral_deg`,
   length-weighted |Γ|). A **canted-surface warning** fires for any surface with `20° ≤ Γ ≤ 70°` —
   there a single-axis section correction blends both α and β responses. **Build correction cards**
   calls `build_from_section_data_multi(boxes, build_aero_model(bulk, mach=mach).ajj, df,
   alpha_deg=…, beta_deg=…, …)` at reserved SID bases (`_W2GJ_BASE = 9001`, `_AECORR_BASE = 9101`),
   storing the result in `aero_corr_result` and the condition in `aero_corr_cond`. Surfaces with a
   `MIXED` var (both axes in one table) or no region covering their angle are skipped.
4. **Generated cards** — extrapolation / skipped-surface warnings, a per-surface input-vs-achieved
   preview (`aero_view.build_section_correction_figure`) selected by a **Preview surface** box (the
   chart carries a stable `key` and the upload is re-parsed only on change, so switching surfaces no
   longer wipes the build), and a 5-sig-fig per-strip achieved-targets `st.dataframe`
   (`moment_ref_x, f_slope, m_slope, f0, m0`).
5. **Apply / export** — **Apply to model** (`_apply_cards`) puts the generated cards into the
   session deck as the named block `aero_correction` (`session_deck.commit`, #113): the deck is
   re-parsed with them, so they are in the model the viewer runs and in the Case Control tab's
   export, and a second build replaces the block rather than stacking. `_warn_conflicts` flags a
   pre-existing **WKK** on a corrected surface or a non-generated WT2 on the same surface, both of
   which the solver refuses (#96). **Download cards (.bdf)** emits the bulk-data snippet via
   `section_correction.cards_to_bdf`. **Full corrected BDF** (`build_corrected_bdf`) splices those
   cards into the originally uploaded model text (before `ENDDATA`) with a provenance header (source
   CSV, date, Mach/α/β, corrected CAEROs) — a self-contained, re-parseable model. The filename input
   defaults to `suggest_corrected_name` (`<stem>_M0p30_A2p0_B0p0.bdf`); build one per Mach. A
   separate-correction-file + `INCLUDE` layout is not used, so each export is one
   self-contained deck.
6. **Body panels — total-aircraft moment match (Step A9)** — shown only when the model has a
   plausible body panel (`_guess_body_panels` finds the largest-chord +Z / +Y surfaces — the
   fuselage cruciform). After the flying surfaces are matched (step 5), the body panels absorb the
   residual so the **total** airplane Cm/Cn/Cl match CFD/WT. Two **multiselects** pick the horizontal
   (Cm) and vertical (Cn, Cl) body panels — a plane may be **one panel or several** (e.g. a fuselage
   side split into pieces; they are tuned jointly), pre-set to the guesses and either may be left
   empty; six **target inputs** (Cm_α/Cm0 pitch, Cn_β/Cn0 yaw, Cl_β/Cl0 roll) seed from the CSV `TOTAL` block
   (`body_correction.parse_body_targets`; the block is split off the upload before validation by
   `split_total_rows`). **Build body correction** runs `build_body_correction(bulk + flying cards,
   …, aero=…)` and shows a baseline / target / achieved / residual `st.dataframe` plus the **max body
   WT2 ratio** (a *conditioning* gauge, not a contamination metric — WT2 scales body boxes only;
   warned past `RATIO_WARN`=200, the point where targets exceed a flat-plate cruciform and a
   slender-body element is needed, or if it could not converge). **Apply body
   panels to model** (`_apply_body_cards`) commits the flying pairs and, as the block `aero_correction_body`, the body
   `(W2gj, Aecorr)` pairs at reserved SIDs (`_BODY_W2GJ_BASE = 9301`, `_BODY_AECORR_BASE = 9401`),
   then nulls the Aero-tab cache; **Download body cards (.bdf)** emits them
   (`body_correction.body_cards_to_bdf`). The body panels carry `LOADINJ` (zero structural
   coupling); they drive the total/trim Cm/Cn but inject no fictitious load into the fuselage beam.

   **Panel kind is auto-detected from the deck (Step A10).** If the selected body panels are
   **decoupled strip bodies** (CAERO1 PID → `PSTRIP`) the stage routes to
   `build_strip_body_correction` instead, emits `(W2gj, Stripk)` pairs at
   `_BODY_W2GJ_BASE = 9301` / `_BODY_STRIPK_BASE = 9501`, and replaces the WT2-ratio readout with a
   "max slope scaling" line (no contamination is possible for a strip, so any value is benign). A
   mix of strip and cruciform panels in one build is rejected. Cruciform (`PAERO1`) panels keep the
   behaviour above.

v1 limits (inherited from the engine): exact-Mach match (no Mach interpolation); one operating
region per surface (the region whose `[a_lo, a_hi]` contains the operating angle); one axis per
surface. Body correction is moment-primary (body lift/side-force is a minimum-norm by-product).

**Session state keys:**
| Key | Type | Description |
|-----|------|-------------|
| `aero_corr_model` | `AeroModel \| None` | Cached `build_aero_model(bulk)` for template strips / box list |
| `aero_corr_df` | `DataFrame \| None` | Validated section-data table from the CSV upload |
| `aero_corr_result` | `MultiSectionDataBuildResult \| None` | Last build (cards + diagnostics) |
| `aero_corr_sids` | `set[int]` | SIDs of the cards this tool last applied (`_warn_conflicts` tells them from a hand-written WT2) |
| `aero_corr_upload_id` | `tuple \| None` | `(name, size)` of the parsed CSV — re-parse only on change |
| `aero_corr_csv_name` | `str \| None` | Source CSV filename, for the export provenance header |
| `aero_corr_cond` | `tuple \| None` | `(mach, alpha, beta)` of the last build, for naming / provenance |
| `aero_corr_raw_df` | `DataFrame \| None` | Unsplit upload (incl. the `TOTAL` block) — seeds the body-stage targets |
| `aero_body_result` | `BodyCorrectionResult \| None` | Last body-panel build (Step A9 / Stage 6) |
| `aero_body_sids` | `set[int]` | Body-card SIDs last injected, so Apply replaces them |

All are reset on new file upload. The full-BDF export also reads `_uploaded_source_text` (the raw
uploaded model text, stashed in `_handle_upload`).

### 6. Sidebar — Item Inspector

Selectboxes in the sidebar allow inspecting individual cards:

- **Inspect GRID:** shows X, Y, Z, PS, and active SPC constraints.
- **Inspect CBAR:** shows EID, PID, MID, GA, GB, L, A, I1, I2, J, PA, PB.
- **Inspect RBE3** (shown only when RBE3 elements are present): shows EID, RefGrid, RefDOFs (REFC), and per-group details (weight, DOF string, independent grid IDs).
- **Inspect RBE2** (shown only when RBE2 elements are present): shows EID, GN (independent grid), CM (coupled DOFs), and list of dependent GM grids.

Selecting a GRID or CBAR also highlights it in the 3D view (orange). RBE3 and RBE2 inspection is read-only and does not affect the 3D selection highlight.

---

## GPWG — Mass and CG

Calls `gpwg.py` to compute:
- Total structural mass (from CBAR element distributed mass + CONM2 lumped masses).
- Centre of gravity (X_cg, Y_cg, Z_cg).

Displayed as a summary table in the viewer. No input required; computed directly from loaded `BulkData`.

---

## Case Control UI

Implemented in `case_control_ui.py`.

### Page layout (top to bottom)

**Planned Analysis summary (read-only, Step 57):** When a case control is present, the tab
leads with a SOL-aware, human-readable summary — SOL number + title and one line per subcase
describing what runs and what is output (e.g. "Subcase 1 — Aeroelastic trim @ q=51, M=0
(TRIM 1); DIVERG 1; outputs trim vars, stability derivatives, aero totals, q_div,
displacements"). The SOL 144 summary is bulk-aware (AC5): it appends "hinge moments" when
AESURF cards are present, "monitor loads" when MONPNT1/MONPNT3 cards are present,
"section-cut running loads" when MONSECT cards are present, and "box
ΔCp/forces" on an AEROF/APRES request; an MANVR subcase reads "Transient maneuver loads
(MANVR n); outputs time histories, MANPRNT export, critical-sample loads[, monitor loads]".
**SOL 146 (#16):** the summary names the kind of gust response and its selectors; the
editor offers SOL 146 and `METHOD`, and carries `GUST`, `DLOAD`, `FREQUENCY`, `TSTEP`,
`SDAMPING` and `RANDOM` unchanged (they are cleared when the solution is changed). Run
Analysis solves each subcase and the Results tab shows its report as text, with the f06
export; there are no plots of the response.
**SOL 145 (#149):** the summary names the `FLUTTER` card and the size of its three lists;
the editor offers SOL 145 and `METHOD`, and carries `FMETHOD` and `SDAMPING` unchanged.
Run Analysis solves each subcase and the Results tab shows, for each (density ratio,
Mach), damping and frequency against velocity, one line per root followed over speed
(`sbeam_tools/viewer/flutter_view.py`; real roots dotted, crossings of zero damping
marked), the table of crossings, and the report as text with the f06 export. The damping
axis is held to −0.5 … 0.2; zoom out for a heavily damped root.
Built by
`summarize_case_control(cc, bulk)` via the `_SOL_SUMMARY` registry (`{101, 103, 144}` with a
generic field-dump fallback for unknown SOLs — new solutions slot in by adding a registry
entry). A **▶ Launch Analysis** button (primary) runs the analysis via an `on_launch` callback
supplied by `app.py` (`lambda: _run_analysis(bulk)`); results appear on the Results tab. The
subcase **editor** is demoted behind an "Edit case control" checkbox toggle (a toggle, not an
expander, because the editor itself nests expanders and Streamlit forbids expander-in-expander),
default-on only when no case control exists. SOL 144 case control is **read-only** in the editor
(an info banner directs the user to launch from the summary); the editor's SOL selector stays
101/103.

**Loaded BDF preview (outside form):** When a run file (with case control) is uploaded, a
collapsible `st.expander` ("Loaded BDF — Executive & Case Control") shows the re-serialised
text of the parsed case control. This is the immutable snapshot stored at upload time
(`_loaded_from_file_cc` in session state) and is not affected by edits in the form below.
When a geometry-only (bulk-data) file is loaded, an info banner reads "No case control found
in the loaded file — define one below."

**Executive Control:** Two-column row — SOL dropdown (left, narrow) and Title text input
(right, wide). SOL options display descriptive labels:

| SOL value | Label |
|-----------|-------|
| 101 | `101 — Static` |
| 103 | `103 — Normal Modes` |
| 144 | `144 — Static Aeroelastic / Maneuver` |

Extending to Phase 2 SOLs (108, 109, 111, 112) requires only adding entries to `_SOL_LABELS`
and `_SOL_OUTPUT_FIELDS` in `case_control_ui.py`.

**SOL 144 is fully editor-authored since P12** (this supersedes the Step 57/AC5 "BDF-authored
only" convention): the editor authors the SOL 144 case control (TRIM/TRIMWGT/DIVERG/MANVR/
MASSCASE selection per subcase plus AEROF/APRES output requests), and the **Aeroelastic
Authoring** tab (below) authors the condition bulk cards themselves. The run path is
unchanged — `app.py::_run_sol144`; see [Run Analysis from Viewer](#run-analysis-from-viewer)
and [SOL 144 — Static Aeroelastic Results](#sol-144--static-aeroelastic-results-step-57).

**Subcases:** One `st.expander` per subcase. Expander label shows the subcase ID and title
(if set). Within each subcase:

| Field | Layout | Condition |
|-------|--------|-----------|
| Subcase title | Full-width text input | Always |
| LOAD SID | Left column selectbox | Always. In SOL 144 it is the applied structural load of a **Trim** subcase (thrust, engine torque; #6) — `_apply_sol144_kind` clears it for the Maneuver (MANVR) and Divergence-only kinds, and `validate_sol144_authoring` flags a LOAD on those, a dangling LOAD SID, or a GRAV in the trim LOAD set |
| SPC SID | Right column selectbox | Always |
| Analysis kind radio (Trim / Divergence only / Maneuver (MANVR)) | Horizontal radio | SOL 144 only |
| TRIM / TRIMWGT / DIVERG / MANVR / MASSCASE / GUSTLF SIDs | Selectboxes, three-up | SOL 144 only. GUSTLF (a static gust case, which names its own TRIM) is kept for a Trim subcase and cleared for MANVR and DIVERG kinds (#98) |
| METHOD (EIGRL) SID | Full-width selectbox | SOL 103 only |
| Output requests | One checkbox per field, equal columns | SOL defined in `_SOL_OUTPUT_FIELDS` |
| Auto-output info | Info banner | SOLs not in `_SOL_OUTPUT_FIELDS` (e.g. SOL 103) |

All five SOL 144 SID pickers stay visible regardless of the kind radio (widgets inside a
form do not rerun on interaction, so hiding them would leave stale UI); the Apply handler
keeps only the fields consistent with the selected kind (`_apply_sol144_kind`) — exactly one
driver per subcase, matching the `_run_sol144` routing (MANVR wins; DIVERG-without-TRIM =
divergence-only; TRIM otherwise, with DIVERG as an optional add-on sweep).

Output request checkboxes per SOL:
- **SOL 101:** DISPLACEMENT, SPCFORCE, OLOAD, FORCE, STRESS
- **SOL 103:** No checkboxes — info message: "All modal results … output automatically."
- **SOL 144:** SOL 101 set plus AEROF and APRES.

**Advanced expander (collapsed by default):** For a deck that has its own bulk section it
only states that the section is exported unchanged. For a bulk-data-only file it holds the
INCLUDE paths text area, one bulk-data file per line, defaulting to the loaded file's name:
the export is then a driver that INCLUDEs that file.

**Apply edits the loaded case control; it does not rebuild it (#123).** Each subcase is the
loaded `SubcaseControl` with the widget-backed fields replaced (`dataclasses.replace`), and
the same holds for the `CaseControl`. What the editor has no widget for is carried through:
subcase `SUBTITLE` and `LABEL`, `SET`, `MODEXP`, deck-level `SUBTITLE` / `LABEL` / `SET` and
`PARAM,GRDPNT`. An Apply with nothing changed leaves the case control equal to the loaded
one. The LOAD picker lists every set a LOAD selector may name: FORCE, MOMENT, LOAD and GRAV.

**Action row (bottom of form):**
```
[+ Add subcase]  [− Remove last]  [          ]  [Apply ▶]
```
All three are `form_submit_button` widgets so they submit without triggering intermediate
reruns. Add/Remove handlers run after the form closes and call `st.rerun()`.

**Export (below form, only when case control is applied):**
- Download BDF button — triggers browser download of `run.bdf`. Disabled while any
  export-blocking validation error stands (unresolved increment commands, or an authored
  SID that duplicates one defined in the loaded file — the parser raises on duplicate
  SIDs, so such a deck would not read back).
- Collapsible "Preview BDF" expander — shows the full driver text in a code block.

### BDF export

`export_bdf_text(cc: CaseControl, include_paths: list[str] | None = None,
authored_block: str = "", bulk_section: str | None = None) -> str` in `case_control_ui.py`
serialises a `CaseControl` to a parseable BDF: full SOL 144 keyword surface
(TRIM/TRIMWGT/DIVERG/MANVR/MASSCASE/GUSTLF + AEROF/APRES), `BEGIN BULK`, the bulk data, and
any viewer-authored bulk cards. The bulk data is one of two things:

- **`bulk_section` given (the viewer always passes it when the loaded deck has one, #123):**
  the loaded deck's own bulk section, the lines between `BEGIN BULK` and `ENDDATA` as
  written (`deck_bulk_section`), with its INCLUDE lines, inline cards and comments. A
  single-file deck exports as a single file; a driver keeps the cards that follow its
  INCLUDE. The export of an unedited deck parses to the same case control and bulk data as
  the deck on disk; `tests/viewer/test_journey.py` holds that for every sample deck.
- **otherwise:** one generated `INCLUDE` per entry of `include_paths` (an INCLUDE inserts
  its file where it stands, so bulk INCLUDEs sit below `BEGIN BULK`, #81). This is the
  route for a bulk-data-only file given a case control in the viewer.

Example output:

```
SOL 144
TITLE = My maneuver
SUBCASE 1
  SPC = 1
  TRIM = 1
  DISPLACEMENT = ALL
BEGIN BULK
INCLUDE 'model.dat'
$ Authored in the sbeam viewer (SOL 144 / MANVR authoring tab)
TRIM, 1, 0.9, 40.0, PITCH, 0.0
ENDDATA
```

The function has no Streamlit dependency and is usable in tests.

### Smart defaults for new case control

When a geometry-only file is loaded (no existing case control), the first subcase is
pre-populated with the first available LOAD SID and first available SPC SID from the bulk
data, so the user can click Apply immediately without any manual selection.

**Subcase selector (sidebar):** When a run file (with case control) is loaded, an **Active subcase** dropdown appears in the sidebar. The selected subcase determines which load set is visualised as force/moment arrows in the 3D model view and on the deformed shape. The active subcase ID is stored in `st.session_state.selected_subcase_id`; initialised to the first subcase on upload.

---

## Aeroelastic Authoring Tab (P12)

Shown when the model has CAERO1 panels (same gate as the Aero tabs). Authors the full
SOL 144 / MANVR condition-card surface in the browser: **AESTAT, AESURF, AELIST, SUPORT,
TRIM, TRIMVAR, TRIMWGT, TRIMINEQ, DIVERG, MANVR, MANTRIM (incl. the RHO density),
MANTIME, MANCMD, MANPRNT, TABLED1**. MASSCASE remains select-only (chosen per subcase in
the Case Control editor; mass cases themselves stay BDF-authored).

Modules: `viewer/sol144_authoring.py` (pure logic — SID allocation, clash detection,
CAERO box ranges, THRU parsing, presets, TABLED1 generators, two-pass increment
resolution, `validate_sol144_authoring`) and `viewer/sol144_authoring_ui.py` (the
Streamlit layer). Card serialisation lives in `sbeam/model/card_writers.py` — comma
free-field writers for all 15 families, every real through `parser/bdf_field.fmt_real8`
(8-char safe, DEF-M12 compliant), round-trip tested against the parser.

The AESURF form carries both hinge halves — `CID1`/`ALID1` and `CID2`/`ALID2` (an aileron
pair is one label; charter §6) — and refuses a half-specified second pair; before #9 it
dropped `CID2`/`ALID2` on re-save.

**Layout:** seven sub-tabs — *Surfaces & States* (AESTAT/AESURF/AELIST/SUPORT), *Trim
Conditions* (presets + TRIM/TRIMVAR/TRIMWGT/TRIMINEQ/DIVERG), *Mass cases (MASSCASE)* (mass
and C.G. by case + MASSCASE, #115), *Gust (GUSTLF)* (gust-case generator + GUSTLF, #117), *Monitors* (the monitors drawn on the
model + AECOMP/MONPNT1/MONSECT, #116), *Maneuver (MANVR)* (two-pass command builder +
MANTRIM/MANTIME/MANCMD/MANPRNT/MANVR), *Tables* (shape generator + TABLED1 point editor).
All 21 card families of `card_writers.FAMILIES` have an editor. Each family gets an expander with a selectbox
("— new —" or an existing ID, outside the form so switching pre-fills) and one
`st.form`; dynamic rows (TRIM vars, MANCMD pairs, TABLED1 points) use `st.data_editor`
with `num_rows="dynamic"`. All widget keys are `auth_`-prefixed.

**Widget keys carry the card and the deck (#123).** Streamlit identifies a keyed widget by
its key alone and ignores a new `value=` default once the key holds a value (checked on
1.50.0 and 1.66.1). Two rules follow, and a new widget must obey both:

- A form field's key goes through `_k`, which appends the card being edited:
  `auth_trim_q` for a new card, `auth_trim_q@7` for TRIM 7. Each card has its own widgets,
  initialised from that card. With one fixed key the form kept the previous values and
  Apply wrote them over the chosen card.
- Every widget whose value depends on the model takes its key through
  `widget_keys.wk`, which appends the number of the deck opened in the session
  (`sc_trim_sid_1`, then `sc_trim_sid_1#2` for the second deck). Only the four widgets that
  open a deck keep a plain key. Session-state reads of a widget value use the same call.

A loaded card submitted unchanged reports "No change." and stays the file's card; it is not
marked as authored, so it is not written inline a second time.

**Every card edit goes through the deck text and the parser (#113).** The session's model is
always the parser's reading of one text: the loaded deck's bulk section, then the cards
authored in the viewer (`write_authored_block`), then any block another panel contributes
(the aero-correction cards). `session_deck.commit(bulk, changes=…, deletes=…, blocks=…)` is
the only way a card changes:

1. It builds a candidate (`sol144_authoring.candidate`, a shallow copy; the session model is
   not touched) and writes the session deck with the candidate's cards
   (`session_deck.deck_text`).
2. It parses that text (`parse_bdf(path, text=…)`, so the deck's own INCLUDEs resolve).
3. If the parser refuses, the form shows `Not applied. The deck would not parse: <the
   parser's message>` and nothing changes.
4. Otherwise the parsed model replaces `bulk_data`, the authored record and the parser's
   warnings are updated, every result and aero cache is cleared, and the run restarts
   (`st.rerun()`) with a one-line confirmation.

Three consequences. A rule the parser makes for a card holds for a card typed into a form,
with no copy of the rule in the viewer. The deck the Run button solves is the deck the
export writes. And a re-parse costs about 5 ms on the flagship deck, so there is no
in-memory shortcut.

The card editors, the preset's "Create missing AESTATs", the TABLED1 generator, the two-pass
command builder and the Aero Correction tab's two Apply buttons all call `commit`.

**A card of the loaded deck is not changed in place (owner's decision, 2026-11-26).** The
edit would be a second card with the same ID beside the deck's own. `loaded_card_edits`
refuses it for every family (the parser refuses most duplicates, but not a second SUPORT on
one grid, #125) and the form says to use **Save as new SID**, which adds the edit under
`max(existing) + 1`; the user then selects the new card in the case control.
`snapshot_family_ids` at load (`file_card_sids`) is the list of loaded IDs. A card authored
in the session is edited and deleted freely. The two-pass command builder follows the
same rule: for a loaded MANCMD or MANVR it writes new cards (#114, below).

**What a maneuver case is lives in the tools, not here (#114).** The three trim recipes,
the command-history shapes and the two-pass builder are `sbeam_tools/cases/maneuver.py`; a
script calls them with no viewer (`tests/tools/test_maneuver_cases.py`). This tab holds
their widgets.

**Presets:** `maneuver.MANEUVER_PRESETS` (symmetric pull-up via `load_factor_to_urdd3`,
steady roll, steady sideslip) pre-fill the TRIM form and offer one-click creation of missing
AESTAT labels. Gravity is prefilled from a "Deck unit system" selector (`SI` / `IMPERIAL`
from `sbeam_tools.common.units`) and stays editable; the recipe itself takes g as a number
and knows no unit (#30). The steady-roll parameter is the reduced rate `pb/2V`, not rad/s,
and each lateral preset states the `SUPORT` DOF it needs (#24, #10). The load factor
defaults to 1.0, level flight: the limit load factor of a case is the user's input, and no
regulatory number is a default. **The pull-up is the steady pull-up (#127):** it prescribes
`PITCH = (n − 1)·g·c_ref/(2V²)`, the pitch rate of the curved path as `qc/2V`
(`maneuver.steady_pull_up_pitch_rate`), so the panel asks for the true airspeed V and reads
`c_ref` from AEROS. V has no default: without it the form is not pre-filled. Until #127 the
recipe wrote `PITCH = 0` at every load factor. There is no zero-rate recipe.

**Monitors (#116).** Four editors: AECOMP, MONPNT1 with an AELIST component (aerodynamic),
MONPNT1 with a SET1 component (structural), and MONSECT. The two MONPNT1 editors are one
card: MSC's MONPNT1 is aerodynamic or structural by its COMP (#86), the parser files the
structural ones in `bulk.monpnt3s`, and each form offers only the AECOMPs of its kind, so a
card lands in the store its family tracks. `write_aecomp`, `write_monpnt1` (MSC's two-line
layout, the first line in small field so a 56-character label survives) and `write_monsect`
are the writers. These families are keyed by NAME, not a number
(`sol144_authoring.NAMED_FAMILIES`): a new card's default name and "Save as new" take the
first free `COMPn` / `MONn` / `SECn`. MSC's MONPNT3 has no form, and the tab says why.

**The monitors are drawn on the model** (`monitor_view.py`, behind a checkbox): every
reference point as a marker, and for the monitor chosen, the grids or boxes it sums and,
for a MONSECT, a line in each station's cut plane, with a table of the reference points in
basic axes and the members beyond each cut. All of it is read from the solver's own plans
(`prepare_monitor_point`, `prepare_section_cut`), so the picture is the geometry the run
uses; the viewer places nothing itself. A monitor on the wrong side of a wing, or a cut that
does not follow the elastic axis, is visible here and not in the card. Gates
(`tests/viewer/test_monitor_authoring.py`): with every monitor card removed from
`ha144a_fullspan_sbeam.bdf` and typed back through the forms, the export has the deck's
cards and the run its monitor and section loads; SECRW's reference points on the flagship
equal the CORD2R 991 origin plus each station along its axis 2, computed in the test from
the card's three points.

**Mass cases (#115).** The sub-tab opens with **Mass and C.G. by case**: the baseline and
every mass case, from `compute_gpwg(bulk, sid)`, with the card that defines each. The
MASSCASE form has SID, label (blank gives `MASSCASE <sid>`), SCALE, two CONM2 pickers (ADD,
DELETE) that show each CONM2's grid and mass, and a two-column table of REPLACE pairs.
`write_masscase` writes the card (one row per up to 7 EIDs; a REPLACE row holds whole
pairs). Field layout and rules are the card reference's and the parser's: a CONM2 used as
both baseline and overlay, an EID named twice, an unknown CONM2 and a negative SCALE are
refused with the parser's message through the re-parse. A case built from an MSC `MASSSET`
entry (#102) is another card: it is listed in the summary and not opened in the form, and
the viewer does not write `MASSSET`. Gate: `tests/viewer/test_masscase_authoring.py` —
with MASSCASE 10 and 20 removed from `ha144a_massset_sweep.bdf` and authored through the
form, the export has the original's cards and overlay set, and the three trims equal the
original deck's.

**Gust cases (#117).** Two routes, kept apart because they sit on opposite sides of the
architecture boundary:

- **GUSTLF card form** — unit-neutral, like every card: SID, the TRIM it rides on, the load
  factor N and gravity G (the two fields the solver uses, `URDD3 = −N·G`), then the recorded
  derivation (U_de, V, K_g, μ, slope and its source, altitude) which the solver only echoes.
  Altitude is a text box: blank is "not recorded", `0` is sea level, and the form keeps
  them apart. The parser's rules arrive through the re-parse: one gust case per TRIM, K_g
  inside (0, 0.88).
- **Generate gust cases** — collects what `sbeam-cases` takes on the command line (unit
  system, TRIM template, g, V_C / V_D / V_B as equivalent airspeeds, altitudes, mass cases,
  first SID) and calls `sbeam_tools.cases.gust`: `airplane_from_model` on the session model
  (so cards authored in the session count), `generate_cases`, then `trim_card`,
  `gustlf_card` and `gust_subcase` per case. The TRIM and GUSTLF cards go into the deck in
  one commit and the subcases are appended to the case control; the tool's summary table is
  shown. The viewer computes nothing: the Pratt formula, the ISA atmosphere and the
  regulation's constants stay in the tool. Gate: opened on `cessna210_flagship_trim.bdf`
  with the inputs recorded in the gust deck's header, the panel produces the twelve TRIM and
  GUSTLF cards and the twelve subcases of `cessna210_flagship_gust.bdf`, value for value and
  as identical card text.

**TABLED1 generators:** `maneuver.gen_cosine_ramp` (default — clamped-linear slope jumps
ring the highest retained mode under the modal solver), `gen_ramp`, `gen_step`,
`gen_doublet`. Each generated table ends with a hold point (two end points of equal y),
because TABLED1 extrapolates linearly beyond its last point (#70).

**Two-pass command builder:** MANCMD tables are absolute and mass-case specific, so a
command is first written as an *increment from trim* (`maneuver.IncrementSpec` per
MANVR/label pair, held in `st.session_state.mldcomd_increments`). After a solve, **Resolve →
absolute TABLED1s** calls `maneuver.resolve_increment_tables`, which reads the solved trim
control value per mass case (`Sol144TrimResult.trim_vars` or
`ManeuverResult.steps[0].trim_vars`) and returns a `Resolution`: one absolute TABLED1 per
pair, the MANCMD that names it, and the MANVR that names the MANCMD. A MANCMD or MANVR of
the loaded deck is not rewritten: a new MANCMD and a new MANVR are written, and
`Resolution.selectors` names the subcases that must select the new MANVR; the viewer applies
those to the case control in the same commit. Cards authored in the session are rewritten
under their own IDs. Unresolved increments block export. An MANVR shared by subcases with
different MASSCASEs is refused (give each mass case its own MANVR — the sample-deck
convention). Gate: run from a script on `ha144a_mloads_massset.bdf`, the builder reproduces
the deck's hand-written TABLED1 310 from the solved trim elevator (0.4917114 against the
deck's 0.491711).

**Pre-launch check:** the viewer shows the solver package's own list,
`sbeam.solver.precheck.check_case_control(cc, bulk)` (#124), the one the command line
applies before a run: exactly one driver per subcase (TRIM, DIVERG, MANVR or GUSTLF; a
GUSTLF subcase is a trim subcase whose TRIM the card names, #122), LOAD only with a trim
subcase and naming a set that exists with no GRAV in it, every selector naming a card that
exists, a SUPORT in the deck for a MANVR subcase, and RHO on the MANTRIM of a modal MANVR.
The viewer's `check_case_control(bulk, cc, …)` adds one check of its own state: a command
left as an unresolved increment. Errors disable ▶ Launch Analysis and the BDF downloads;
warnings (over-/fully-determined trim, fixed-Φ MASSCASE note, sparse modal command tables)
surface with the pre-solve warnings.

The viewer states no rule of its own. Card rules are the parser's, applied by the re-parse
above (`validate_sol144_authoring`, which restated them, is deleted, #113); case-control
rules are the solver package's (#124). `tests/viewer/test_reparse_authoring.py` lists the 18
card rules the parser refuses, and `tests/solver/test_precheck.py` the case-control faults.

**Export:** two buttons at the tab foot — *Download run BDF (driver + INCLUDEs)*
(case control, the loaded deck's bulk section unchanged, then the authored cards and any
aero-correction block; filename via `suggest_run_name`) and *Download authored cards only*
(the `write_authored_block` snippet). The Case Control editor's Download BDF emits the
same driver.

---

## Documentation Page (#129)

The viewer shows the documentation that came with the installed package, so it matches the
installed version and needs no network. The pages are the ones listed in
`sbeam_tools/common/user_docs.py` (`00_program_overview.md`, "User documentation in the
wheel"): the guides, the theory pages and tutorials, the verification records and the
changelog.

**Where it is.** With no deck open, and after a parse error, the documentation is drawn below
the message in the main area. With a deck open it is the last tab, **Documentation**. Every
tab is drawn on every run, so going to the documentation and back changes nothing in the
other tabs.

**What is drawn** (`render_documentation` in `docs_view.py`):

| Element | Behaviour |
|---|---|
| **Search the documentation** (#130) | A term typed here is looked for in every shipped page, code blocks included (`user_docs.search`). Not case-sensitive. A single word matches as a whole word, so `TRIM` does not find `TRIMVAR`; anything else matches as typed. Each result is a section: "page title › heading", with the number of matching lines and the first of them in its tooltip. Sections whose heading starts with the term come first, then those whose heading holds it, then the rest; on a tie the card reference comes first, then the section with more matching lines. The first 20 are listed. Choosing one shows that page and scrolls to the heading, in the same session. No index is kept: the pages are read on each search (about 50 ms) |
| **Page** list | Every shipped page as "Section — page title", in the order of `user_docs.SECTIONS`. The choice is kept in `st.session_state.docs_page` and survives opening another deck |
| **On this page** | The page's level 2 and level 3 headings, each a link to its place on the page |
| Caption | The installed version and the page's path in the repository |
| The page | As written: tables, code blocks, math and figures |

**Links.**

| Link on a page | What happens |
|---|---|
| To a heading of the same page | Scrolls to it |
| To another shipped page | Opens a second viewer tab in the browser on that page, at the heading if one is named (`?doc=<page>#<anchor>`). The first tab keeps its deck. The second has no deck |
| To a repository file that is not shipped (a sample deck, a test, the backlog) | Opens it on GitHub at the tag of the installed version |
| To anywhere else | Opens it |

**Links from the forms (#131).** Each card form of the Aeroelastic Authoring tab opens with one
line, "Fields, defaults and rules: *CARD* in the card reference", which opens that card's
section of `02_card_reference.md` in a second viewer tab. The case-control editor links to
"Case Control Keywords", and the Aero Correction tab to W2GJ and AECORR. The forms state no
field rule of their own. The section is found by how its heading starts
(`user_docs.reference_anchor`; for a form, the family's name in `CARD_NAMES`), and exactly one
heading must match: a renamed heading fails `tests/tools/test_user_docs.py`.

Streamlit opens every Markdown link to another address in a new browser tab, and a new tab is
a new session. To change page without leaving the session, use the **Page** list.

**How a page is drawn**, and why (each point was seen in a browser on 2026-11-27, Streamlit
1.50):

- The page is cut at its level 1 to 3 headings (`user_docs.page_blocks`). Each heading is drawn
  with the anchor GitHub gives it, because Streamlit's own anchors are not predictable where a
  heading holds math or non-ASCII letters. A link may therefore name a level 1 to 3 heading
  only; `check_links` reports any other.
- A figure is inlined as a data address: Streamlit does not load an image from a relative path.
- Math is drawn by KaTeX. A display equation needs its `$$` fences on lines of their own:
  `$$x$$` on one line is drawn inline, and a multi-line equation with `$$` on the formula's
  line breaks the rest of the page. A gate holds every shipped page to this, and a second gate
  fails on a LaTeX command that was not in the pages when they were checked.

Gates: `tests/viewer/test_docs_view.py` (every page opens with no deck; a `?doc=` address opens
its page; reading the documentation leaves the deck, the case control and the authored cards
unchanged; the page shown survives a new deck; a search result opens its page; a search with
no match says so; every form draws its link) and `tests/tools/test_user_docs.py` (the cut,
the links, the two math rules, the search order and that every result names an anchored
heading). AppTest drives widgets, not a browser: figures, math and the
scroll to a heading are checked by eye at each release (#133).

---

## Post-Processing Pages

### Results Load

Results are produced in-process by clicking **Run Analysis** in the Results tab (see [Run Analysis from Viewer](#run-analysis-from-viewer)). After a successful run, the result is stored in session state and the display updates automatically.

### SOL 101 — Deformed Shape Display

`render_sol101_results(bulk, result, load_sid=None)` in `results_view.py`:

- Deformed shape overlay on undeformed ghost geometry (`build_deformed_figure`).
- **Show applied forces** checkbox: hides/shows force/moment arrows on the deformed shape plot. Defaults to on.
- Scale factor slider: auto-initialised so max displacement = 10% of model span.
- Deformed grid positions: `X_def = X_orig + scale × [Tx, Ty, Tz]`.

**Results tables (SOL 101)** — four sub-tabs:
- **Displacements:** GID, Tx, Ty, Tz, Rx, Ry, Rz.
- **Reactions:** GID, Fx, Fy, Fz, Mx, My, Mz.
- **Bar Forces:** EID, Axial, Shear1, Shear2, Torque, BM1_A, BM2_A, BM1_B, BM2_B.
- **Bar Stresses:** EID, Axial, SA_C/D/E/F, SB_C/D/E/F.

### SOL 103 — Mode Shape Display

`render_sol103_results(bulk, result)` in `results_view.py`:

Two-column layout — all controls in the left column (30%), 3D plot in the right column (70%). Everything fits on a single screen without scrolling.

**Left column controls:**
- Mode selector dropdown (shows mode number and frequency).
- **Scale** slider: auto-initialised so max component = 20% of model span.
- **Phase (°)** slider (0–360°, default 90° = +max amplitude, 270° = −max amplitude). Scrub to step through the mode shape cycle. `amplitude = scale × sin(2π × phase/360)`.
- **Camera** dropdown: Isometric (default), ±X view, ±Y view, +Z view (top), -Z view (bottom), XZ plane, YZ plane. Sets the initial camera orientation; user can still rotate interactively.
- **Height (px)** slider: 400–1400 px, default 580.
- **Natural frequencies** collapsible expander: table of mode, Hz, ω rad/s, eigenvalue λ.
- **Modal participation** collapsible expander: bar chart of effective translational mass fraction (Tx DOFs) per mode.

**Right column:**
- Static 3D mode shape figure built by `build_mode_figure`. Axis ranges locked to ±scale extent (`autorange=False`) so the view does not rescale as phase changes.

**Session state:** `sol101_result` / `sol103_result` in session state; cleared on new file upload.

### SOL 144 — Static Aeroelastic Results (Step 57)

`render_sol144_results(bulk, trim_results, diverg_results, maneuver_results)` in
`results_view.py`. A subcase selector spans all three result dicts; the selected subcase
renders whichever result types it produced:

- **Trim** (`Sol144TrimResult`, `_render_sol144_trim`): summary metrics — q, Mach, trim mode,
  and all six aerodynamic totals (AC5): CZ (body), CL (wind), total CMy on the first metric
  row; total CX, CY, CMx (roll), CMz (yaw) on a second row (`total_cx/total_cy/total_cmx/
  total_cmz` on `Sol144TrimResult`; the lateral set is the full 3-component
  `aero_moment_resultant` about the RCSID origin, ≈0 for a symmetric model at a symmetric
  trim); trim-variable table (FREE/PRESCRIBED, value); stability-derivative table with
  rigid, elastic-restrained, and elastic-unrestrained (mean-axis, AE8b) columns
  (CZ/CMY/CX/CY/CMX/CMZ; unrestrained CZ/CMY blank on URDD rows), headed by the
  **coefficient-frame statement** (#118, #82): coefficients are in basic axes, MSC prints
  them in the AEROS reference frame, and the transformation `[T]` with its offset is shown
  (`coefficient_frame`, the function the f06 block prints; open by default when RCSID ≠ 0);
  three blocks the f06 also prints, each shown only when the result carries it (#118):
  **Injected operating point** (CPINJ: ALPHREF, data Mach, per-CAERO1 `FZ/q` and `MY/q`
  injected against the VLM flat-plate value, from `chordcp_echo`), **Injected aero loads**
  (LOADINJ and un-splined boxes: source, master grid, box count, six resultants, from
  `load_injection_echo`) and **Applied structural load** (the subcase's LOAD set as one
  resultant about the reference point, `applied_load_resultant`, #6). The viewer computes
  none of these: it shows result fields and two solver-package functions shared with the
  f06 writer, and `tests/viewer/test_results_f06_blocks.py` compares each with the f06
  text; `q_div` readout with q/q_div ratio
  ("No divergence found" when `None`); per-AESURF hinge-moment table (rigid and elastic-restrained derivatives, and the trimmed moment on its own row group, #82); monitor-point integrated
  loads (Fx…Mz, from `MonitorLoad.totals`); **section-cut running loads**
  (`_render_section_cuts`, Monitor Phase 2) — one expander per `MONSECT` with the
  per-station table in the cut's own labelled components (the legend is rendered with it,
  since only `N`/`Mt` are role names) plus a spanwise chart whose components and
  contribution (total / aero / inertia / reaction — plus applied when the subcase selected
  a `LOAD` (#6), and elastic inertia and damping on a transient sample) are selectable;
  the monitor table carries an `Fz applied` column; maneuver-closure
  resultant. Layout mirrors the
  f06 blocks in `results/f06_writer.py::_build_f06_sol144_text`.
- **Deflected shape + canted aero boxes** (`_render_sol144_deflected`): a deflection-scale
  slider, the deformed structure (`build_deformed_figure`), and the aero box mesh from
  `build_aero_box_figure` with `box_disp = scale · (g_disp @ u_g)` — each box's corners are
  rigidly translated by its spline-interpolated structural displacement. Box corners are
  z-bearing, so ±Γ dihedral geometry renders **canted in 3-D, never flattened**. Per-box ΔCp
  colour is shown only when the subcase requested AEROF/APRES (`result.box_cp`); the cached
  `aero_model_144` supplies `g_disp` and the box geometry.
- **Divergence sweep** (`Sol144DivergResult`, `_render_sol144_diverg`): per-Mach roots table
  (root #, q-div). A density input above it (deck units, 0 = off) adds a V-div column,
  `√(2·q_div/ρ)` — theory §5.5.1; the solver itself reports q only (#73).
- **Transient maneuver** (`ManeuverResult`, `_render_sol144_maneuver`): time histories of
  Fz_aero, My_aero, and peak grid force (`results.peak_grid_force`, the DEF-M5 severity metric) with the critical sample marked; a 1-based sample slider scrubs
  the per-step deflected shape. An **Exports** row (AC5) offers two download buttons built
  in-memory from `results/maneuver_output.py` — **Download MANPRNT time history**
  (`build_maneuver_time_history_text`, `<stem>.mldprnt.txt`) and **Download critical-sample
  loads (BDF)** (`build_maneuver_critical_load_cards_text`, `<stem>.maneuver_qs_loads.bdf`) —
  the same builders the CLI's `write_maneuver_outputs` uses, so the content matches the CLI
  files exactly (the CLI concatenates one block per subcase; the viewer downloads the selected
  subcase's block).

  **Section cuts on the maneuver (Step 68).** When the deck carries `MONSECT` cards the
  panel adds, below the deflected shape: the **station table at the selected sample**
  (rendered by the same `_render_section_cuts` the static trim panel uses — it takes
  `(section_loads, key_prefix)` precisely so both panels share one renderer without widget
  key collisions, and its contribution selector gains *Elastic inertia* and *Damping* when
  those columns are present); a **section-cut time history** expander
  (`_render_section_time_history`) plotting one cut × station × component against time with
  **two** markers — the run's critical sample (red dashed) and *this* station/component's
  driving sample (blue dotted), which are usually different samples; and the **envelope
  table** (`_render_section_envelope`) of per-station max/min with the sample and time that
  drove each. Two further download buttons offer
  `<stem>.maneuver_section_loads.csv` and `<stem>.maneuver_section_envelope.csv`, built by
  the same `load_export` writers the CLI uses (gated byte-for-byte against the written
  files).

  **Monitor points on the maneuver (#2).** When the deck carries `MONPNT1`/`MONPNT3` cards
  the panel adds, above the section cuts: the **monitor table at the selected sample**
  (`_render_monitor_table(…, contributions=True)` — the static panel's renderer with the
  per-source Fz split appended: aero, rigid inertia, elastic, damping, reaction) and the
  **monitor envelope table** (`_render_monitor_envelope`) of per-component max/min with the
  driving sample. Two download buttons offer `<stem>.maneuver_monitor_loads.csv` and
  `<stem>.maneuver_monitor_envelope.csv`, built by the CLI's writers.

Run wiring lives in `app.py::_run_sol144` (mirrors `main.py` routing — one shared `AeroModel`
+ `AeroCache`, per-subcase dispatch to `run_sol144_trim` / `run_sol144_diverg` /
`run_maneuver_qs`). F06 export covers SOL 144 trim + divergence + transient maneuver blocks.

---

## Session State

Streamlit session state keys used:

| Key | Type | Content |
|-----|------|---------|
| `bulk_data` | `BulkData \| None` | Parsed model |
| `case_control` | `CaseControl \| None` | Active case control (may be edited) |
| `_loaded_from_file_cc` | `CaseControl \| None` | Immutable snapshot of CC parsed from file; shown in "Loaded BDF" expander; `None` for bulk-data-only uploads |
| `cc_subcases` | `list[dict] \| None` | Editable subcase list in CC form |
| `selected_subcase_id` | `int \| None` | Active subcase ID for load/force display |
| `sol101_result` | `Sol101Result \| None` | SOL 101 results |
| `sol103_result` | `Sol103Result \| None` | SOL 103 results |
| `sol144_result` | `dict[int, Sol144TrimResult] \| None` | SOL 144 trim results per subcase |
| `sol144_diverg_result` | `dict[int, Sol144DivergResult] \| None` | SOL 144 divergence-sweep results per subcase |
| `maneuver_result` | `dict[int, ManeuverResult] \| None` | Phase G0 transient maneuver results per subcase |
| `aero_model_144` | `AeroModel \| None` | Aero model built for the SOL 144 run (supplies `g_disp` + boxes to the deflected-mesh view) |
| `aero_body_eids` | `set[int]` | CAERO1 EIDs selected as body panels when the Aero Correction tab's **Build body correction** succeeds; colours the body panels in the Aero-tab / SOL 144 3D mesh (AC5) |
| `selected_gid` | `int \| None` | Currently selected grid (from sidebar inspector) |
| `selected_eid` | `int \| None` | Currently selected element (from sidebar inspector) |
| `deck_blocks` | `dict[str, str]` | Named blocks of card text other panels add to the session deck (`aero_correction`, `aero_correction_body`), #113 |
| `_deck_path` | `str \| None` | Absolute path of a deck opened from disk; `None` for an upload (#111) |
| `_parse_warnings` | `list[str]` | Warnings from last file upload |
| `_parse_error` | `str \| None` | Error message from last failed upload |
| `sol101_deform_scale` | `float` | SOL 101 deformation scale slider value (widget key) |
| `sol101_show_forces` | `bool` | SOL 101 show-forces checkbox state (widget key) |
| `mode_sel` | `int` | SOL 103 selected mode index (widget key) |
| `mode_scale` | `float` | SOL 103 mode shape scale slider value (widget key) |
| `mode_phase` | `int` | SOL 103 phase in degrees (0–360) slider value (widget key) |
| `mode_camera_preset` | `str` | SOL 103 camera preset selection (widget key) |
| `mode_chart_height` | `int` | SOL 103 chart height px slider value (widget key) |

All interactive result widgets **must** carry a `key=` parameter so Streamlit persists their value across reruns. Without a key, each rerun resets the widget to its `value=` default.

---

## Pre-Solve Validation (VAL1)

Before the **Run Analysis** button in the Results tab, `_show_pre_solve_warnings(bulk, cc)` runs
`_get_pre_solve_warnings(bulk, cc, parse_warnings)` and displays each issue as a yellow
`st.warning` banner. The user can still run the solver; warnings do not block execution.

**Checks performed:**

| Check | Trigger | Impact |
|-------|---------|--------|
| Zero-length CBAR | `L = 0` for any element | Singular stiffness matrix → solver fails |
| No SPC (SOL 101) | `bulk.spcs` and `bulk.spc1s` both empty, SOL 101 | Unconstrained model → singular K |
| No SPC (SOL 103) | Same but SOL 103 | Valid for free-free; warns first 6 modes ~0 Hz |
| SPC SID missing | `sc.spc_sid` not in bulk | Subcase references non-existent constraint set |
| Unrecognised card | Parser warning `Unknown BDF card 'PARAM,X' — skipped` or `BDF card 'X' ignored (...)` | A PARAM sbeam does not read, or a listing-only card (`ECHOON`/`ECHOOFF`), contributes nothing. Unsupported cards (`PLOAD1`, `CBEAM`, …, #45) and any other unknown keyword (#55) never reach this check: the parser refuses the deck and the viewer shows the parse error |
| Zero density (SOL 103) | `mat1.rho == 0` for any material, SOL 103 | Mass matrix zero → unreliable frequencies |
| E-value range | `max(E) / min(E) > 1000` across materials | Possible unit system mismatch |

`_get_pre_solve_warnings` takes `parse_warnings` as an explicit parameter (not session state)
so it is testable without a running Streamlit session. Unit tests live in
`tests/viewer/test_pre_solve_validation.py`.

---

## Run Analysis from Viewer

A **Run Analysis** button in the Results tab:
1. Validates that a model and case control are loaded.
2. Calls `run_sol101(bulk, cc)` or `run_sol103(bulk, cc)` directly in-process. For SOL 144,
   `app.py::_run_sol144` mirrors the `main.py` routing: it builds one shared `AeroModel` +
   `AeroCache`, then dispatches each subcase to `run_sol144_trim` (TRIM), `run_sol144_diverg`
   (DIVERG), or `run_maneuver_qs` (MANVR).
3. Stores the result in `st.session_state.sol101_result` or `sol103_result`. SOL 144 fills
   `sol144_result` / `sol144_diverg_result` / `maneuver_result` (per-subcase dicts, `None` when
   empty) plus `aero_model_144`, and clears the SOL 101/103 keys (and vice versa).
4. Displays results immediately without requiring CLI.

Solver errors (e.g. singular K, no SPC defined) are caught and shown as a red Streamlit error banner.

---

## F06 Export from Viewer

After a successful analysis run, an **Export F06** section appears below the results in the Results tab. It provides two export options:

1. **Write F06** — writes the `.f06` file directly to disk. The output path text input defaults to `<cwd>/<uploaded-stem>.f06` (i.e. the current working directory where `streamlit run` was invoked, using the uploaded filename stem). The path can be edited to any location before writing.

2. **Download F06** — triggers a browser download of the `.f06` content as a text file named `<uploaded-stem>.f06`.

Multiple subcases are written sequentially into a single `.f06` file. The f06 text is generated by `build_f06_sol101_text` / `build_f06_sol103_text` in `sbeam/results/f06_writer.py`; for SOL 144 runs, `build_f06_sol144_text` (trim blocks), `build_f06_sol144_diverg_text` (divergence-sweep blocks), and `build_f06_sol144_maneuver_text` (Phase G0 transient maneuver blocks, AC5) are used instead. The maneuver block carries the run summary, a per-output-time MANEUVER TIME HISTORY table with the critical sample marked, and the critical-sample detail (closure resultant + displacement/bar-force blocks); the full per-sample field data stays in the MANPRNT ASCII export. The same three SOL 144 builders feed the CLI f06 (`main.py`), so viewer and CLI f06 files match. The public `write_f06_sol101` / `write_f06_sol103` functions remain available as thin wrappers for programmatic use.

**In-viewer vs CLI-only exports:** the viewer f06 export covers SOL 101/103 and SOL 144 trim +
divergence + transient maneuver. The Phase G0 maneuver time-history / critical-load exports
(`<stem>.mldprnt.txt`, `<stem>.maneuver_qs_loads.bdf`) are available as download buttons on the
maneuver results view (AC5) as well as from the CLI. The remaining SOL 144 auxiliary exports
(`<stem>.aero_loads.bdf`, `<stem>.maneuver_loads.bdf`, `<stem>.monitor_loads.csv`,
`<stem>.section_loads.csv`) are
**CLI-only** (written by `main.py`).

**Session state:** `_uploaded_filename` stores the original uploaded filename so the default output path can be derived.

---

## Error Display

- Parse errors and warnings are shown as Streamlit warning/error banners.
- Solver errors (singular matrix, etc.) are shown with the error message in a red banner.

---

## Testing

**Pre-solve validation unit tests** live in `tests/viewer/test_pre_solve_validation.py`.
They call `_get_pre_solve_warnings` directly (no Streamlit session required) and cover all
five checks: zero-length CBAR, SPC coverage, unsupported load cards, zero density, E-value
range heuristic.

**The journey test** (`tests/viewer/test_journey.py`, #112) is the viewer's production
gate. For every deck under `sample/` that opens on its own (34 of 37) it: opens the deck
from the sample picker and checks every tab is drawn; submits the case-control editor
unchanged; opens one loaded card in every card-family editor and submits it unchanged;
parses the export the viewer offers and compares it with the deck on disk, case control and
bulk data, field by field; runs the analysis. "Project unchanged" is scored on the re-parsed
export, so it covers the writers as well as the editors. A card family with no editor is
listed in `NO_EDITOR` with its issue number, and the test fails when the editor appears, so
the list cannot go stale. `tests/viewer/test_noop_edits.py` names each defect the journey
found (#123). The run takes about 80 s. It drives widgets, not a browser: a page that
renders wrongly without raising is seen only in the hand walk (#121).

**Integration tests** for the viewer live in `tests/viewer/test_apptest_integration.py` and use Streamlit's `AppTest` framework.

**Covered flows:**

| Test | Flow |
|------|------|
| `test_flow_a_sol101_render_and_run` | Injected geometry → GPWG sidebar → SOL 101 run → deformed-shape UI |
| `test_flow_b_sol103_render_and_run` | Injected geometry → SOL 103 run → mode-shape UI |
| `test_flow_c_sol144_render_and_run` | Injected ±Γ dihedral SOL 144 deck → trim run → canted deflected-mesh UI |
| `test_flow_d_sol144_mloads_render_and_run` | Injected MANVR sample deck → trim + maneuver run → six trim totals visible; maneuver subcase renders time history, sample slider, exports (AC5) |
| `test_body_eids_split_mesh_traces` / `test_strip_boxes_marked_body_without_eids` / `test_no_body_trace_without_bodies` | Body-panel trace split in `build_aero_box_figure` (AC5) |
| `test_summary_sol144_advertises_hinge_and_monitor_outputs` / `test_summary_sol144_maneuver_advertises_exports` | Bulk-aware SOL 144 run summary (AC5) |
| `test_apptest_aero_tab_no_exception` | Injected aero bulk → Aero tab renders without exception |
| `test_apptest_correction_tab_renders` | Injected aero bulk → Aero Correction tab renders without exception |
| `test_apptest_build_button_appears_with_table` | Section table in session → **Build correction cards** button present |
| `test_apptest_apply_injects_without_stacking` | Click **Apply to model** → W2GJ/AECORR injected; re-apply replaces (one pair) |
| `test_built_cards_change_corrected_solve` | Build → inject → rebuild: corrected CL hits the prescribed section slope |
| `test_template_csv_roundtrips_schema` | `_template_csv` parses back to the section_data schema (one row per strip) |
| `test_surface_var_and_mixed` | `surface_var` reports per-surface axis; mixed-axis surface → `MIXED` |
| `test_separate_alpha_beta_selects_region_per_var` | α and β pick each surface's own region; single incidence skips the β surface |
| `test_mixed_var_surface_is_skipped` | A surface with both ALPHA and BETA rows is skipped (one axis per surface) |
| `test_surface_dihedral_deg` | Dihedral helper: horizontal ≈0°, 45°-canted ≈45° |
| `test_apptest_canted_surface_warns` | Canted surface (20–70°) raises the blended-axis warning |
| `test_apptest_preview_persists_on_surface_change` | Changing **Preview surface** keeps the build result (upload-id guard) |
| `test_suggest_corrected_name` / `test_full_corrected_bdf_roundtrips` | Default filename + corrected BDF carries provenance and re-parses with the cards |
| `test_rigid_derivative_table_state_no_correction` | No correction cards → uncorrected table equals corrected, Δ table is all zeros |
| `test_rigid_derivative_table_state_with_correction` | A WKK correction moves the derivatives; uncorrected reconstructs the no-WKK baseline; Δ = corrected − uncorrected |
| `test_guess_body_panels` | Largest-chord +Z / +Y surfaces are picked as the horizontal / vertical body panels (Step A9) |
| `test_apptest_body_stage_renders` | With a body panel + flying result, Stage 6 renders its header and the two body-panel selectboxes |
| `test_apptest_body_build_and_apply` | **Build body correction** converges to the targets; **Apply** injects flying + body (9301/9401) card pairs |

(The Aero Correction tests live in `tests/viewer/test_aero_correction_view.py`; the
`rigid_derivative_table` / span-loading figure tests in `tests/viewer/test_aero_view.py`.)

**State injection pattern.** Tests do not simulate the file-upload widget (fragile with the temp-file-based parser). Instead, `BulkData` and `CaseControl` are pre-parsed from integration BDF files in module-scoped fixtures (`cantilever_sol101_parsed`, `cantilever_sol103_parsed` in `tests/viewer/conftest.py`), then written directly into `at.session_state` after the first `at.run()`. This replicates exactly what `_handle_upload` sets.

**Three-step run protocol:**
1. `at.run()` — cold start (shows upload prompt, initialises all session state keys via `_init_session_state`).
2. Write `at.session_state[...]` — inject parsed `bulk_data`, `case_control`, and associated flags.
3. `at.run()` — render with injected state (GPWG, tabs, Model tab content).
4. Click "Run Analysis" via `next(b for b in at.button if b.label == "Run Analysis").click()`.
5. `at.run(timeout=...)` — verify solver completes and results UI renders.

**Entry point.** `AppTest.from_function(_sbeam_app)` is used (not `from_file`) where `_sbeam_app` is a local wrapper that imports and calls `main`. This avoids the `NameError` that occurs when `from_function` serializes a function whose imports come from the module scope.

**Run the tests:**

```
pytest tests/viewer/test_apptest_integration.py -v
```
- Skipped BDF cards are listed in an expandable "Warnings" section.
