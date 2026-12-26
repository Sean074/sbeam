# sbeam Documentation — Index

The top level of `docs/` is the tree of process standard P1 §10.1. Current truth is
`10_standard`, `20_theory` and `25_notes`; `90_record` answers *when* or *why did this
change*, never *how does this work*.

| Entry | For | Contents |
|-------|-----|----------|
| `10_standard/` | Developer | Program, subsystem and process guides: how sbeam works *today*. Update these whenever code changes. |
| `20_theory/` | Developer and user | Derivations, the validation and diagnostic studies behind them, the sources cited. |
| `25_notes/` | Developer | Design notes, whatever their status. |
| `30_future/` | Developer | The milestone map, parked items, plans of record. |
| `50_reviews/` | Developer | Dated process reviews; their findings live in issues. |
| `60_guide/` | User | Quickstart and tutorials. |
| `90_record/` | — | Changelog, archived history, the verification record of each tag. |

A figure sits in a `figures/` folder inside the entry that uses it
(`10_standard/figures/`, `20_theory/figures/`).

---------|------|----------|
| `10_standard/` | **Code standard** | Program, subsystem, and process guides — the authoritative description of how sbeam works *today*. Update these whenever code changes. |
| `20_theory/` | **Theory, test cases & worked examples** | Analytical derivations and the validation/diagnostic studies behind them. |
| `30_future/` | **Future development** | The mission-tagged backlog, parked items, plans, and design proposals for not-yet-implemented cards. |
| `90_record/` | **Historic data & fixes** | The completed-step record, resolved defects, and archived one-off plans. |
| `50_reviews/` | **Process reviews** | Periodic development-process assessments and the recommendations driving process changes. |

---

## 10_standard — Code standard

| File | Scope |
|------|-------|
| [`00_process_standard_P1.md`](10_standard/00_process_standard_P1.md) | sstandards process standard P1, vendored unedited (imported by `CLAUDE.md`): rules, closure tiers, git profiles, the close script, the docs tree |
| [`00_program_overview.md`](10_standard/00_program_overview.md) | Program code standard, developer and user guide |
| [`01_beam_model.md`](10_standard/01_beam_model.md) | Data model and parser (BulkData container, dataclass mapping, parser API, model limits; card summary — field tables in `02_card_reference.md`) |
| [`02_card_reference.md`](10_standard/02_card_reference.md) | BDF card field reference (all supported cards) |
| [`03_static_analysis.md`](10_standard/03_static_analysis.md) | SOL 101 static analysis solver |
| [`04_modal_analysis.md`](10_standard/04_modal_analysis.md) | SOL 103 normal modes solver |
| [`05_aeroelastics.md`](10_standard/05_aeroelastics.md) | **Aeroelastics index** (split by area 2026-07-05): architecture overview, validation status, supported-card table, file map |
| [`05a_aero_vlm.md`](10_standard/05a_aero_vlm.md) | Phase A — VLM aerodynamics: CAERO1 meshing, AIC, corrections (WKK/WT2/CPINJ), section synthesiser, body panels, viewer aero tab |
| [`05b_splining.md`](10_standard/05b_splining.md) | Phase B — structure ↔ aero splining (SPLINE2/BODYATT/LOADINJ, `build_g_spline`, load transfer) |
| [`05c_sol144_maneuver.md`](10_standard/05c_sol144_maneuver.md) | Phases C + G0 — SOL 144 trim/derivatives/divergence, running & output, transient maneuver loads (MANVR), monitor points |
| [`05d_sol146_gust.md`](10_standard/05d_sol146_gust.md) | SOL 146 — dynamic response to a gust: discrete gust by the Fourier method, harmonic gust, continuous turbulence; the deck, the period rules, loads and the report |
| [`05e_sol145_flutter.md`](10_standard/05e_sol145_flutter.md) | SOL 145 — flutter by the PK method: the deck, the iteration, the order of the summary, roots at zero, crossings, the report and the CSV |
| [`06_viewer.md`](10_standard/06_viewer.md) | Streamlit/Plotly pre/post-processing viewer |
| [`07_code_review_process.md`](10_standard/07_code_review_process.md) | Critical code-review process (tiered S/M/L, 2026-08-04) |
| [`08_release_process.md`](10_standard/08_release_process.md) | Versioning and release process (slim gate + cadence rule, 2026-08-04) |
| [`09_conventions.md`](10_standard/09_conventions.md) | **Conventions charter** — signs, axes, frames, reference points, units; cite before writing physics code |
| [`10_export_schemas.md`](10_standard/10_export_schemas.md) | **Export contract** — exact headers, types, sentinels and ordering of every exported CSV and load BDF (#31); gated by `tests/results/test_export_schema.py` |
| [`11_python_api.md`](10_standard/11_python_api.md) | **Python API** — the public entry points for calling sbeam from code (parse → run → results → write), what is internal, the SOL 144 orchestration pattern (#47); gated by `tests/docs/test_python_api_guide.py` |
| [`12_deviation_register.md`](10_standard/12_deviation_register.md) | **Deviation register** — every known difference between sbeam and MSC NASTRAN / ZAERO: sbeam's behaviour, the vendor's, the manual page, and the disposition (refused / warned / ignored / by design / defect). A known difference missing from it is a defect (#95) |

## 20_theory — Theory, test cases & worked examples

| File | Scope |
|------|-------|
| [`00_sources.md`](20_theory/00_sources.md) | The sources sbeam cites: register keys, the local names kept (QRG, AAUG, ZUM), where approved corrections are |
| [`01_citation_register.md`](20_theory/01_citation_register.md) | The sstandards citation register, vendored unedited: bibliographic data and page offsets |
| [`03_unsteady_aerodynamics.md`](20_theory/03_unsteady_aerodynamics.md) | The doublet-lattice method derived: integral equation, kernel, Laschka's fit, the parabolic line integral in and out of plane, the steady part from the vortex lattice, corrections, downwash of a moving surface, Q(M, k) and its use in the flutter equation, mesh limits, where the box force acts |
| [`04_modal_model.md`](20_theory/04_modal_model.md) | The `CONM2` mass block, the `CBUSH` spring with rigid links, the eigenproblem with massless degrees of freedom, the reduced modal model and its rigid-body modes |
| [`05_dynamic_gust.md`](20_theory/05_dynamic_gust.md) | The gust response derived: equation of motion in the frequency domain, the gust column, loads by summation of forces, the Fourier method and its period, turbulence statistics and the correlation of two loads |
| [`06_rational_function_fit.md`](20_theory/06_rational_function_fit.md) | Roger's rational-function fit of Q(k), its two constraints at k → 0, the aeroelastic state space, the gust column about a panel's own reference point, monitor-load rows; checks (#147) |
| [`07_flutter_pk.md`](20_theory/07_flutter_pk.md) | The PK flutter equation and its real state matrix, the iteration on reduced frequency, damping of oscillatory and real roots, MSC's interpolation of Q and why sbeam does without it |
| [`00_beam_methods.md`](20_theory/00_beam_methods.md) | Euler-Bernoulli theory; the CBAR stiffness and mass matrices derived with the code's signs; mesh convergence; the code against the closed forms (#132); gated by `tests/docs/test_beam_methods.py` |
| [`01_aeroelastics_theory.md`](20_theory/01_aeroelastics_theory.md) | VLM, AIC corrections, splining, SOL 144 theory |
| [`02_realistic_airplane_sol144.md`](20_theory/02_realistic_airplane_sol144.md) | Tutorial: the Cessna 210 flagship SOL 144 sample family — the deck layer by layer (structure, mass, mesh, splines, corrections, trim, monitors, mass cases, transient, body panels), then the f06 read block by block against hand-check anchors |
| [`aeroelastic_derivatives.md`](20_theory/aeroelastic_derivatives.md) | Tutorial: rigid vs elastic-restrained vs elastic-unrestrained (mean-axis) stability derivatives + the ZAERO modal form — new-engineer level |
| [`studies/a1_spanwise_spacing.md`](20_theory/studies/a1_spanwise_spacing.md) | VLM lift-slope spanwise-spacing convergence diagnostic |
| [`studies/a2_wing_root_interference.md`](20_theory/studies/a2_wing_root_interference.md) | HA144A wing-root interference residual (AE15/AC8) — attribution study, accepted residual |

## 25_notes — Design notes

| File | Scope |
|------|-------|
| [`gust_pratt_23341.md`](25_notes/gust_pratt_23341.md) | Quasi-static gust load cases (Pratt, FAR/CS 23.341) — **AGREED** design note for issue #1: preprocessing script + GUSTLF provenance card |
| [`vn_matrix_23337.md`](25_notes/vn_matrix_23337.md) | V-n design-case matrix, maneuver corner points (23.337 / 25.337) — design note for issue #4 (v0.7.0): certification-basis selection across Parts 23 and 25, corner-point generation, the case index |
| [`cbar_pin_release_condensation.md`](25_notes/cbar_pin_release_condensation.md) | CBAR pin releases by static condensation — **agreed** design note for issue #20 (v0.3.0): K and congruent M condensation, single-source recovery, same-DOF-both-ends validation error, gates G1–G6 |
| [`cbar_stress_recovery_sign.md`](25_notes/cbar_stress_recovery_sign.md) | CBAR stress recovery from face-consistent internal moments — **agreed** design note for issue #37 (v0.3.0): end-B stress sign fix, positive-face internal-resultant helper shared with #21, PBAR I1/I2 doc fix, gates G1–G6 |
| [`cbar_force_stress_output_layout.md`](25_notes/cbar_force_stress_output_layout.md) | CBAR force and stress output in the NASTRAN layout — **agreed** design note for issue #21 (v0.3.0): plane-1/2 moments on the internal face, field renames, bending-only SA1–4 + SA-MAX/MIN, pre-1.0 breaking-change policy, gates G1–G7 |
| [`rod_element_crod.md`](25_notes/rod_element_crod.md) | CROD / PROD / CONROD rod element behind a line-element registry — **implemented** design note for issue #38 (v0.3.0): registry D1, rod frame D2, consistent translational mass without torsional inertia D3, native CONROD D4, NASTRAN rod f06 blocks, gates G1–G8 |
| [`lateral_cases_aileron_rudder.md`](25_notes/lateral_cases_aileron_rudder.md) | Lateral cases — kinematic rate columns and physical-rate scales (DEF-M15), the AESURF CID1/CID2 pair (DEF-M16), aileron/rudder sign conventions and the lateral validation deck — **agreed** design note for issues #8, #9, #10 (+#24) (v0.3.0): decisions D1–D6, gates G1–G12 |
| [`v040_gui_scope.md`](25_notes/v040_gui_scope.md) | Viewer scope for v0.4.1 — **agreed 2026-11-26** (#11): decisions D1–D4 (cases only; thin UI over the tools), survey of what the viewer can author / run / review against the solver's capabilities, boundary debt C1–C3, the eleven child issues #111–#121 in order, definition of done. From a code survey, not a hand walk |
| [`spline2_panel_plane.md`](25_notes/spline2_panel_plane.md) | SPLINE2 axis projected into the panel plane (MSC QRG p.2849 remark 2); deflection direction = panel normal — **implemented** design note for issue #74 (v0.4.0): assumption that stopped holding, predictions vs observed, flagship numbers that moved, sweep |
| [`thrust_in_trim_applied_load.md`](25_notes/thrust_in_trim_applied_load.md) | Applied structural load in the SOL 144 trim RHS — thrust and engine torque as ordinary `LOAD` sets in a free-flight trim, closure as the full net load, GRAV refusal, propeller handedness rule — **implemented** design note for issue #6 (v0.3.0): decisions D1–D8, gates G1–G10 |
| [`htail_gust_23425.md`](25_notes/htail_gust_23425.md) | Horizontal-tail gust loads — controls-fixed gust posing (`GUSTHT`), 1g balancing load + increment, load factor at the CG — **draft** design note for issue #29 (v0.3.0): decisions D1–D8 pending, gates V-HTG1–8 |
| [`transient_net_loads_elastic_inertia.md`](25_notes/transient_net_loads_elastic_inertia.md) | Transient `net_loads` carries the elastic inertia + damping — **implemented** design note for issue #3 (v0.3.0): decision B, quantification on both sample decks, the static re-apply gate G1 |
| [`amode_card.md`](25_notes/amode_card.md) | AMODE assumed-mode card — design proposal |
| [`rbmref_card.md`](25_notes/rbmref_card.md) | RBMREF rigid-body-mode reference card — design proposal |
| [`spline9_hermite_beam_spline.md`](25_notes/spline9_hermite_beam_spline.md) | SPLINE9 FE-consistent Hermite beam spline (sbeam extension) — design proposal |
| [`dlm_rfa_flutter_gust.md`](25_notes/dlm_rfa_flutter_gust.md) | Doublet-lattice kernel: `Q_hh(M, k)` for k > 0 (#14) — agreed 2026-12-24 |
| [`dynamic_gust_sol146.md`](25_notes/dynamic_gust_sol146.md) | Dynamic gust loads: SOL 146 in the frequency domain, gust column, discrete gust and turbulence; the rational-function fit at k → 0, its checks and remedies (#16, #147) — agreed 2026-12-25 |
| [`flutter_sol145_pk.md`](25_notes/flutter_sol145_pk.md) | SOL 145 by the PK method: exact Q at each iterated k, MSC's ordering, crossings table, viewer plots; gates against an MSC.NASTRAN flutter summary (#149) — agreed |
| [`rfa_state_space.md`](25_notes/rfa_state_space.md) | Roger fit of Q(k) constrained at k = 0, the gust column and monitor-load rows, the state space, its file contract; the k → 0 study (#147) — shipped 2026-12-25 |
| [`matrix_gaf_export.md`](25_notes/matrix_gaf_export.md) | GAF export: MKAERO1, AERO, the Mach × k driver and `QHHL` in OP4 (#12) — agreed 2026-12-24 |
| [`matrix_reuse_store.md`](25_notes/matrix_reuse_store.md) | Matrix **reuse store** (precompute/save/reload K, M, aero; dual-mode SOL 144) — design proposal |

## 30_future — Future development

| File | Scope |
|------|-------|
| [`00_backlog.md`](30_future/00_backlog.md) | **Mission & milestone map** — mission statement (FAR/CS-23 and -25 loads process; solver first, process second) + the release-milestone ladder to 1.0.0; the working backlog itself is [GitHub issues](https://github.com/Sean074/sbeam/issues) (migrated 2026-09-05) |
| [`loads_process.md`](30_future/loads_process.md) | **The loads process, end to end** (v0.7.0) — the five stages an external loads engineer runs, from design-case matrix to the LRA delivery package for stress; the tool boundaries, the case-index contract and the artefacts that are public interfaces |
| [`01_static_aero_plan.md`](30_future/01_static_aero_plan.md) | Static-aero architecture reference (Phases A–C complete): layer diagram, matrix nomenclature, delivered-step map, references, validation-case index |
| [`02_parked.md`](30_future/02_parked.md) | **Parked items** — real but off the mission path (Phase 2/3 enhancements, fidelity follow-ons, tooling ideas, declared out-of-scope); deliberately not issues — activation opens one |

## 60_guide — User guide

| File | Scope |
|------|-------|
| [`index.md`](60_guide/index.md) | What the user guide holds |
| [`01_first_analysis_tutorial.md`](60_guide/01_first_analysis_tutorial.md) | **Start here** — ten-minute first analysis: a six-grid cantilever deck typed by hand, one SOL 101 run, the f06 read block by block against PL³/3EI and Mc/I, the deflected shape plotted in the viewer and from Python (#46); gated by `tests/docs/test_first_analysis_tutorial.py` |

## 90_record — Record

| File | Scope |
|------|-------|
| [`00_completed_development.md`](90_record/00_completed_development.md) | **Index** of the completed-development record (split by area 2026-07-05): file map, defect-ID legend, principles |
| [`01_program_foundation.md`](90_record/01_program_foundation.md) | Foundation: setup, BDF parser, model enhancements, integration/verification, infrastructure, reviews |
| [`02_sol101_static.md`](90_record/02_sol101_static.md) | SOL 101 static solver development + defects |
| [`03_sol103_modal.md`](90_record/03_sol103_modal.md) | SOL 103 modal solver development + defects |
| [`04_viewer_gui.md`](90_record/04_viewer_gui.md) | Viewer / GUI development (Phase 1 viewer, aero tabs, SOL 144 display) + defects |
| [`05_aero_vlm_spline.md`](90_record/05_aero_vlm_spline.md) | Aerodynamics: VLM, corrections, body panels, splining (Phases A + B) + defects |
| [`06_sol144_static_aeroelastic.md`](90_record/06_sol144_static_aeroelastic.md) | SOL 144 static aeroelastics (Phase C): trim, derivatives, maneuver loads, monitor points, AC close-out |
| [`07_maneuver_transient.md`](90_record/07_maneuver_transient.md) | Transient maneuver loads (Phase G0) |
| [`archive/`](90_record/archive/) | Superseded one-off plans and fully-actioned reviews (e.g. the CONM2/SOL103 fix plan; the ZAERO capability review, all goals folded into closed Steps 39–58) |

## 50_reviews — Process reviews

| File | Scope |
|------|-------|
| [`2026-08-04_development_process_review.md`](50_reviews/2026-08-04_development_process_review.md) | Full-depth development-process audit (May–Aug 2026): findings F1–F8, recommendations R1–R17 behind the 2026-08-04 process changes |
| [`2026-10-25_wt2_reference_defect_review.md`](50_reviews/2026-10-25_wt2_reference_defect_review.md) | #52 defect review: how the WT2 reference sideslipped the fin for 4.4 months undetected, what it affected, and the process changes P1–P6 it adopted (agreed 2026-10-25) |
| [`2026-11-16_nastran_zaero_audit.md`](50_reviews/2026-11-16_nastran_zaero_audit.md) | Compatibility audit against MSC NASTRAN, ZAERO, NASTRAN-95 and pyNastran: silent misreads, formulation differences, name clashes and roadmap reuse; filed as #63–#94 plus comments on roadmap issues |

---

> Root-level documents outside `docs/`: [`../README.md`](../README.md) (user front page) and
> [`../CLAUDE.md`](../CLAUDE.md) (guidance for Claude Code). The changelog is
> [`90_record/CHANGELOG.md`](90_record/CHANGELOG.md); the verification records are in
> [`90_record/verification/`](90_record/verification/).
