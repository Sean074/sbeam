# Conventions Charter — Signs, Axes, Frames, Reference Points, Units

**Authoritative single source** for every sign/axis/frame/reference-point/unit convention
in sbeam (2026-08-04 process review, R5). Sign/axis/reference-point errors were the #1
rework driver of 2026 — seven separate defect cycles (A3, A9, AE1-A, AE1-E, A-GUI2a/2b,
DEF-M2). The rules:

1. **Every physics step's design note must cite the sections of this charter it relies
   on, before code is written** (process standard rule 1).
2. **New sign logic must go through the named single-source helpers (§8)** — never
   re-derive an arm, a rate scale, or a box-ID map inline.
3. **A change to any convention here is a breaking change** — it requires an L-tier step,
   an update to this file, and a sweep of every consumer.

Facts below are verified against code/theory with citations (extraction 2026-08-04).
Deeper derivations: `docs/20_theory/01_aeroelastics_theory.md` §2.9.

---

## 1. Frames

- **Basic frame (CID 0):** all internal computation. Freestream along **+x** (x points
  aft/downstream), **z up**, y completes the right-handed triad — so **+y = starboard**
  (`aero/panel.py:134`, theory §1).
- **Textbook comparison (figure `figures/sign_conventions_state.svg`):** relative to
  standard flight-mechanics body axes (x forward, y right, z down), the basic frame is a
  **180° rotation about y**: y is shared, x and z are both negated. Consequences:
  pitch-plane quantities (α, θ, q, CMY) carry textbook signs; **moments about basic
  +x/+z are the negatives of textbook L (roll) and N (yaw)**. sbeam's `C_lp` and `C_nr`
  therefore come out **positive** for a damped airplane; tests gate magnitude and
  antisymmetry only, never an absolute lateral sign
  (`tests/aero/test_lateral_derivs.py:9-14`, `tests/aero/test_yaw_rate_drag.py:193-196`).
- **Body axis = basic frame** for aero totals (CZ along +z up, CX along +x). **Wind axis
  is reporting-only:** `CL_wind = CZ·cosα − CX·sinα` rotated through trimmed α
  (`solver/sol144.py:869-883`). Reported CD is the far-field Trefftz C_Di, positive
  downstream.
- **URDD card values are given in the RCSID frame** and rotated to basic before use;
  URDD1–6 are rigid accelerations of the whole airframe about the SUPORT point
  (`solver/sol144_util.py:54-121, 161-171`). **Derivative rows for a URDD label are per
  unit of that RCSID component** (`urdd_derivs_to_label_frame`, #82): the coefficient is
  in basic axes like every other row, the variable is the label. Until #82 the rows were
  per unit basic acceleration, so on a z-down RCSID the restrained URDD3 row had the
  opposite sign to MSC's (AAUG 2023.1 PDF p.234).
- **The f06 states this frame** (#82). The STABILITY DERIVATIVES block prints MSC's
  "TRANSFORMATION FROM BASIC TO REFERENCE COORDINATES"; a coefficient triple in MSC's
  reference frame is `[T]` times sbeam's. On HA144A `[T] = diag(−1, 1, −1)`: sbeam
  CZα = +5.070976, MSC −5.070975 (AAUG p.233).

## 2. Aerodynamic forces and moments

- **Box force acts along the geometric panel normal** (not body-z, not wind axis):
  `F_j = q·A_j·ΔCp_j·n̂_j`; no leading-edge suction, no in-plane force (DEF-M2;
  `aero/integration.py:27-42`). Panel normals are oriented so the dominant component is
  positive: horizontal panels → +z, vertical panels → +y (`aero/panel.py:220-225`). This
  is the **solve** normal. **MSC's element normal** is z_elem = x_aero × (P4 − P1), from
  the point order (QRG 2024.1 PDF p.1344, CAERO1 remark 4, Figure 9-5): a fin drawn
  root to tip has −y, a port panel drawn root to tip has −z. `AeroBox.msc_sign` is +1
  where the two agree and −1 where they are opposite (#84); see §3 for what it signs.
- **The SOL 144 `gamma` variable is ΔCp, not circulation.** True circulation
  Γ = cp·area/(2·width) (`aero/vlm.py:219-231`).
- **¼-chord = force point** (bound vortex / Kutta–Joukowski); **¾-chord mid-span =
  collocation point** (flow tangency) (`aero/panel.py:199-207`).
- **Moment reference = the AEROS RCSID origin** for aircraft totals — one point, never
  per-strip ¼-chords. Exceptions: hinge moments (about the cid1 hinge axis) and
  MONPNT/MONSECT reference points. Lateral totals CMx/CMz reference `suport_pos`
  (`solver/sol144.py:889-891`).
- **Signs:** CZ up-positive; **CMY nose-up-positive** via the single-source arm
  `My = −Σ Fz·(x_fp − x_ref)` (`pitch_moment`, §8). Nondimensionalization: CZ/CX/CY by
  S_ref; CMY by S_ref·c_ref; CMX/CMZ by S_ref·b_ref.
- **The trim chain carries force/q units; ×q happens only at export.** Exported
  FORCE/MOMENT cards are physical CID-0 loads.

## 3. Normalwash and correction cards

- **Internal normalwash `w` is a dimensionless downwash slope Δz/Δx with POSITIVE =
  WASHOUT = less lift** (nose-up incidence = negative w). The −1 lives in `build_djk`
  (= −I) and the ANGLEA column (−n_z) (`aero/integration.py:4-12, 45-58`).
- **The W2GJ card uses the NASTRAN sign: positive = leading-edge-up = MORE lift** (like
  ANGLEA). `build_wg` negates on assembly; the card writers negate on emission so decks
  round-trip (AE8a, fixed 2026-07-05; `aero/integration.py:61-68,104`,
  `model/aero.py:88-93`). **Never hand-add a sign between card and assembly.**
- CPINJ: `data` = signed per-box dΔCp/dα_local; `alpha_ref` is **degrees on the card,
  radians in storage** (`model/aero.py:119`).
- **Signed per-box card data is along MSC's element normal, not the solve normal**
  (#84): W2GJ, AECORR WT2 targets and CPINJ Cp are read as `msc_sign · value`, and
  the f06 `DELTA-CP` column prints `msc_sign · ΔCp`. The downwash is the box's "normal
  velocity" (AAUG 2023.1 PDF p.30, eq 2-1/2-2) and W2GJ its static part (p.144), so the
  card's sign follows the element normal of Figure 9-5. `result.box_cp` stays along the
  solve normal. Ratios of two values in the same frame (WKK, STRIPK slopes) carry no
  sign. **Before #84** the cards were read along the solve normal, so a port wing's W2GJ
  meant the same thing whichever way the wing was drawn, and the "NASTRAN sign" above
  held only for surfaces whose element normal is +z or +y.

## 4. Splining

- **SPLINE2 axis = the CID y-axis** (MSC convention) (`aero/spline.py:13`).
- `g_slope` delivers **streamwise incidence, nose-up positive**; internally
  incidence = −dz/dx (`aero/spline.py:312, 382`).
- Displacement transfer: structure → aero at collocation (slope) and force point
  (displacement); **loads return by the virtual-work transpose** — any force map must be
  the transpose of a physically meaningful displacement interpolation.
- Rigid-attach rotation rows are generalized to the box normal: Ry: +n_z, Rz: −n_y,
  Rx: 0 (DEF-H1; `aero/spline.py:389-392`).

## 5. Trim and maneuver states

- **ANGLEA/SIDES in radians.** PITCH/ROLL/YAW are reduced rates qc/2V, pb/2V, rb/2V —
  the scales are owned by `rigid_rate_scales` (§8).
- **ANGLEA = α, nose-up positive** (freestream taken as `U∞·[1, β, α]`, theory Eq. 10a) —
  matches the textbook. **SIDES is the freestream's +y (starboard-pointing) velocity
  fraction: positive SIDES = wind from the PORT side = `−β` in the textbook convention**
  (`aero/integration.py:365-367`, theory §2 Eq. 10a). Nothing else in the code or decks
  flips this back — read `C_yβ`/`C_nβ`/`C_lβ` from `sol144_derivs.py` with both this and
  the §1 axis reversal in mind.
- **Rate-label senses** (figure `../20_theory/figures/maneuver_rates.svg`): positive PITCH =
  nose-up q (textbook); positive ROLL = starboard-wing-down (right roll); positive YAW =
  nose-starboard (right yaw). ROLL and YAW are thus right-handed about the **nose (−x)**
  and **down (−z)** directions — the opposite handedness of CMX/CMZ (§1). In code the
  three senses are the axes `ê_PITCH = +ŷ`, `ê_ROLL = −x̂`, `ê_YAW = −ẑ` of
  `_RATE_LABEL_AXIS` (`aero/integration.py`).
- **Every rate column is one kinematic rule** (#8, DEF-M15 closed 2026-10-24; design note
  `25_notes/lateral_cases_aileron_rudder.md` §2.1): the normalwash of a rigid
  rate about the **RCSID origin** `r_ref`, projected on the box normal,
  `D_jx = (2/L_ref)·n̂·(ê × (r_colloc − r_ref))` (`_rate_column`, §8). On a planar wing it
  reduces to the familiar `−(2/c)(x − x_ref)` and `−(2/b)(y − y_ref)`; on a vertical fin
  PITCH is zero and ROLL is `(2/b)·n_y·(z − z_ref)`. **ROLL, PITCH and the yaw-drag force
  term all reference the same point**, the RCSID origin (= `suport_pos`), which every
  shipped deck puts on the centreline. Before #8 the PITCH and ROLL columns were the planar
  formulas unprojected, so a vertical fin was loaded under pitch rate (flagship: CY = 1.88
  per unit PITCH, pitch damping 3.3 % low) and ROLL was hard-wired to y = 0.
- **Physical rates → labels** (`rigid_rate_scales`, §8): the label value whose normalwash
  equals a unit body rate about basic +x/+y/+z. Relative wind = −body velocity, so plunge
  ḣ → `ANGLEA = −ḣ/V` (α = θ − ḣ/V) and sway v → `SIDES = −v/V`; rotations follow the
  axes above: `PITCH = +q·c/2V`, `ROLL = −p·b/2V`, `YAW = −r·b/2V` with p, q, r about
  basic +x, +y, +z. Gate: `tests/aero/test_rate_column_kinematics.py` derives all five from
  `assembly/rigid_body.py` with no reference to the label table. (Until #8 DOFs 2/4/6 had
  the opposite sign, which would have anti-damped a free-flight lateral rate.)
- **Load factor: `URDD3 = −n_z·g` authored in the RCSID frame** (1g level flight = −g;
  2.5g pull-up = −2.5g); gravity is folded into the load factor
  (`model/maneuver_presets.py:24-38`). **This presumes a z-DOWN (stability-axes) RCSID**,
  which every shipped aircraft deck uses (`sample/ha144a/HA144A.bdf:187-188`,
  `sample/cessna210_flagship/cessna210_flagship_bulk.bdf:80-82`) — the URDD rotation to basic z-up turns −g
  into an upward +g reaction and positive trimmed lift. With RCSID absent or z-up, the
  same value is a genuinely downward acceleration and trims **inverted lift**
  (`sample/validation/val_dihedral_trim.bdf` does exactly this, deliberately — see its
  header). *A 2026-08-04 charter note claiming the `maneuver_presets.py:25` "(RCSID
  z-down)" docstring was misleading was itself wrong and is retracted (2026-08-09); the
  docstring is correct.* **DEF-M20 closed 2026-09-05 (issue #23, with #1):**
  `_stage_resolve_ref_geometry` (`solver/sol144.py`) now warns when a prescribed
  negative `URDD3` meets an absent or z-up RCSID, so the case is loud rather than
  silent; `val_dihedral_trim.bdf` is expected to warn. Gate: `V-GUST7`
  (`tests/aero/test_gust_cases.py`).
- **Gust load factors (FAR/CS 23.341) enter through the same helper.** A `GUSTLF`
  card carries a dimensionless load factor `N` and prescribes `URDD3 = −N·G` via
  `load_factor_to_urdd3`; a down-gust with `N < 0` therefore prescribes a **positive**
  `URDD3`, which is correct and is not what DEF-M20 guards. **Decision (2026-09-05,
  issue #1):** the lift-curve slope in the Pratt formula is the **rigid** `CZ_α` —
  the body-axis normal-force slope, which is the regulation's `C_NA` (§2), not
  wind-axis `CL_α`. Pratt is a rigid-airplane derivation in plunge, so an elastic
  slope would mix a flexible quantity into a rigid-body formula whose empirical
  constants were calibrated on the rigid basis; `K_g` alleviates rigid-body plunge
  during gust penetration plus unsteady lift growth, and is **not** a
  structural-flexibility correction. The whole dimensional calculation lives outside
  the solver in `sbeam_tools/cases/gust.py` (§7).
- **URDD labels are the only trim labels rotated RCSID→basic** (`sol144_util.py:54-121`);
  the aero labels (ANGLEA/SIDES/rates) never rotate. Under the standard z-down RCSID,
  authored URDD4/5/6 are therefore textbook stability-axis angular accelerations
  (roll-right, nose-up, nose-right positive) while the rate *labels* follow the bullet
  above — an easy place to mix frames; do not equate URDD4 with ROLL's axis.
- Inertial columns: `M_ax[:,k] = −M_gg·φ_r[:,dof(k)]` about the SUPORT point — **one
  mass model** (Q4/DEF-M3; `solver/sol144_util.py:166-177`).
- `NZ_REL = URDD3_basic(t)/URDD3_basic(t0)` (equals n_z in g for a 1g initial
  condition).

## 6. Control surfaces

- **Hinge axis = the cid1 CORD2R y-axis** (`aero/integration.py:402`) — not x. (The
  x-axis mis-documentation once produced an identically-zero elevator column.)
- Positive deflection is **lift-increasing** — a right-handed rotation about the cid1 +y
  axis, i.e. trailing-edge-down for a spanwise (+y) hinge. Deflections in radians
  (flat-plate column, same units as ANGLEA) (`aero/integration.py:334-336, 393-409`).
- Hinge moment: `HM = Σ_{j∈AELIST} [(r_j−o)×F_j]·ĥ`, in force/q units, about the same
  cid1 +y axis as positive deflection (`solver/sol144_derivs.py`). The f06 prints the
  derivatives in RIGID and RESTRAINED columns and the trimmed moment in its own block
  (#82); HA144A matches MSC's listing (AAUG 2023.1 PDF p.234–235) with the factor of two
  between the full-span deck and MSC's half model.
- **Elevator (the only surface any deck defines, always labelled `ELEV`):** positive =
  TE-down. On the Cessna aft tail that is **nose-down** (the 2.5g gate trims more
  TE-up, `tests/aero/test_cessna210_flagship.py:259-266`); on the HA144A canard
  (surface forward of the CG) positive is nose-up. "Positive elevator" has no
  airframe-independent pitch sense — only the lift-increasing rule is universal.
- **Two hinge halves, one label** (#9, DEF-M16 closed 2026-10-24): an AESURF may carry a
  second pair `CID2`/`ALID2`; each half rotates about **its own** CID +y through its own
  origin, and the hinge moment is the sum over halves. The geometry has one owner,
  `aesurf_hinges` (§8), consumed by `build_djx` and `compute_hinge_moments`. Two single-half
  labels give the identical loading (gate `tests/aero/test_aesurf_pair.py` G6).
- **Aileron (D1, design note `25_notes/lateral_cases_aileron_rudder.md`):** the
  lift-increasing rule applied **per half**. Authoring: `CID1` = starboard half, `CID2` =
  port half, **both hinge +y pointing outboard** (NASTRAN CID1/CID2 practice; ZAERO
  `AESURFZ … ANTISYM`). Positive `AIL` = starboard TE-down, port TE-up = roll **toward
  port** = `+CMX` in basic (moment about +x, x aft) = a **negative `ROLL` label** in a steady
  roll. This is the textbook δa: `C_lδa`, `C_mδe` and `C_nδr` share one sign family. Gate:
  `test_aesurf_pair.py` G7 — the first absolute lateral sign pinned in the repo (`CMX_δa > 0`,
  all other rigid coefficients zero on a planar wing).
- **Rudder (D2, #10):** the same rule. The fin normal is +y (starboard), so lift-increasing
  is `+Fy` = TE-to-**port**, and a right-hand rotation that moves the trailing edge to port
  is about a **downward** axis: author the rudder hinge CID with **+y = −z basic (down)**.
  (With +y up, positive deflection is TE-starboard — the mirror of the intended sign; the
  #10 issue candidate "+y up ⇒ TE-port" was wrong about the geometry.) Positive `RUD` =
  TE-port = `+Fy` at the tail = nose-to-port = `+CMZ` in basic = a negative `YAW` label.
  Textbook δr. Gate: `tests/aero/test_lateral_cases.py` G10 (`CY_δr > 0`, `CMZ_δr > 0`,
  hinge axis asserted `(0, 0, −1)` on `sample/validation/val_lateral_aileron_rudder.bdf`).
- **Lateral trim recipes** (V-LAT2, `sample/validation/val_lateral_aileron_rudder.bdf`; one free label
  per SUPORT DOF): steady roll — `SUPORT 4`, prescribe `ROLL = pb/2V`, `URDD4 = 0`, free
  `AIL`; steady sideslip — `SUPORT 6`, prescribe `SIDES`, `YAW = 0`, free `RUD`; both at
  once — `SUPORT 46`, prescribe one of `ROLL`/`SIDES` and zero the other lateral labels
  (`SIDES`/`ROLL`, `YAW`, `URDD4`, `URDD6`), free `AIL` and `RUD`. Under D1/D2 a positive
  `ROLL` trims a **negative** `AIL` (starboard TE-up) and a positive `SIDES` a **negative**
  `RUD`; both are the textbook outcomes and are gated (G12). Engine torque — `SUPORT 46`,
  all lateral labels zero, `LOAD` selecting a `MOMENT` about `x` at the mount, free `AIL`
  and `RUD` (§10 for the sign; gated G8, #6).

## 7. Units

- **The section-data CSV was an undeclared exception, and was removed rather than
  declared (2026-09-05, issue #32).** `section_data.py` converted degrees↔radians in six
  places and carried a degrees-based public API, inside `sbeam/aero/`. It moved to
  `sbeam_tools/corrections/`, taking the `TOTAL`-block ingestion from
  `body_correction.py` with it. The solver kept only the min-norm solve that consumes the
  resulting targets — and with the DataFrames went `pandas`, so `sbeam/` (outside the
  viewer) no longer reads tabular data at all. **The general rule: when a §7 exception is
  proposed, first check whether the converting code belongs on the other side of the
  architecture boundary.**
- **Preprocessing tools may know units; the solver may not (2026-09-05, issue #1).**
  This rule binds `sbeam/` — card fields and solver arithmetic. Tools under
  `sbeam_tools/` that *generate* decks are outside it, and are where dimensional
  regulatory content belongs: `sbeam_tools/cases/gust.py` owns the ISA atmosphere,
  the FAR/CS 23.333(c) `U_de` schedule in feet, and `ρ₀`, then hands the solver a
  dimensionless load factor on a `GUSTLF` card. Nothing dimensional crosses the
  boundary. Prefer this split to adding a unit-aware field.
- **User-defined consistent units throughout** — sbeam never converts. The two deliberate
  exceptions (card-field degrees → stored radians): the CPINJ `ALPHREF` conversion
  `math.radians(...)` in `parser/bulk_aero.py::_handle_chordcp` (stored as
  `Chordcp.alpha_ref`, `model/aero.py`) and its tolerance constant
  `_CHORDCP_ALPHA_TOL = 0.035 rad` (`solver/sol144.py`, cited by name — line numbers
  drift). Do not add new unit-converting fields without recording them here.
- **No unit-system constant may appear in `sbeam/`** (#30, 2026-10-24) — no `9.81`,
  `32.174`, `0.002377`, `1.225`, no `slug`/`lbf`/`kg/m³`/`Pa`/`ft/s` in messages,
  defaults or docstrings. The viewer declares a unit system from
  `sbeam_tools.common.units.UNIT_SYSTEMS` when it needs `g`; error text says "in the
  deck's own units". Gate: `tests/tools/test_unit_neutrality.py`, with an explicit
  allow-list for prose that *explains* the boundary (`model/gust.py`).

## 8. Single-source helpers (use these; never re-derive)

| Helper | Owns | Where |
|---|---|---|
| `pitch_moment` | The nose-up-positive pitch arm (AE1 Step E) | `solver/sol144_util.py:255` |
| `aero_moment_resultant` | Full 3-component moment about a reference (Step 58) | `solver/sol144_util.py:280` |
| `_rate_column` / `_RATE_LABEL_AXIS` | The rate-column kinematics: `(2/L)·n̂·(ê × (r − r_ref))` about the RCSID origin, and the label axes `+ŷ / −x̂ / −ẑ` (#8) | `aero/integration.py` |
| `aesurf_hinges` | Control-surface hinge geometry: per half `(origin, ĥ = CID +y, boxes)` for CID1/ALID1 and CID2/ALID2 (#9) | `aero/integration.py` |
| `rigid_rate_scales` | Physical rate (basic +x/+y/+z) → label value: `−1/V, −1/V, −b/2V, +c/2V, −b/2V` for DOFs 2–6 (#8) | `aero/integration.py` |
| `load_factor_to_urdd3` | The load-factor → `URDD3` sign (`−n_z·g`), for maneuvers and gusts alike | `model/maneuver_presets.py:24` |
| `load_resultant` / `grid_resultant` | The 6-component resultant of a g-set load about a reference (undeformed grid positions, basic): the maneuver closure, the f06 `APPLIED STRUCTURAL LOAD` line (#6), the MONPNT3 sums | `solver/sol144_util.py`, `results/monitor_points.py` |
| `mass_ratio` / `alleviation_factor` / `gust_increment` | The Pratt gust formula (μ, `K_g`, Δn). Deliberately **outside** the solver — dimensional, see §7 | `sbeam_tools/cases/gust.py` |
| `build_box_id_map` | The NASTRAN box-ID derivation (F1) | `aero/panel.py:43` |
| `build_wg` / card writers | W2GJ sign flip (assembly negates; writers negate back), and the MSC element-frame sign `AeroBox.msc_sign` on every signed per-box card (#84) | `aero/integration.py:61`, `aero/panel.py` (`msc_sign`), `model/aero.py:88` |
| `bar_internal_resultants` | The nodal `K·u` → +x-face internal-resultant sign (CBAR `P, V, T, M`; rod `P, T` via `rod_force_from_local`) (#37, #38) | `solver/sol101.py`, `solver/element_recovery.py` |

When a new sign-sensitive quantity appears, create its single-source helper first and add
it to this table.

## 9. Internal loads, section cuts and output signs (extraction 2026-08-09)

Figure: `figures/sign_conventions_internal_loads.svg`; cut geometry:
`../20_theory/figures/section_cut.svg`.

- **CBAR force output is the NASTRAN/MSC `FORCES IN BAR ELEMENTS` layout on +x-face
  internal resultants** (`BarForce`, `recover_bar_forces` in `solver/sol101.py`; same
  routine feeds SOL 144 and the transient; DEF-M18 #21). Plane 1 = element x–y (about
  local z, PBAR `I1`), plane 2 = x–z (about local y, `I2`). `M1 = +Mz⁺`, `M2 = −My⁺`,
  `V1 = Vy⁺`, `V2 = Vz⁺`, `AXIAL = P` (tension +), `TORQUE = T` (right-handed about +x).
  Both plane moments are **positive when they compress the +y / +z fibres**; a cantilever
  with tip +Py, +Pz has `M1 = Py(L−x)`, `M2 = Pz(L−x)` > 0, decaying to the tip. The f06
  block is column-for-column MSC's, so an MSC-trained f06 reader can be used as is.
  Element local frame: `e_x = GB−GA`, `e_y` from the orientation vector, `e_z = e_x × e_y`
  (`assembly/stiffness.py:99-122`).
- **CBAR internal resultants and fibre stress are on the +x face at both ends**
  (`bar_internal_resultants`, `solver/sol101.py`; DEF-M21 #37): end-B values are the
  nodal `K·u` values as they stand, end-A values are the negated nodal values, so
  `P = −f[0] = +f[6]`, `Mz_A = −f[5]`, `Mz_B = +f[11]`, etc. This is the section-cut
  sign below extended to end A. Stress at a recovery point (y, z) is
  `σ = P/A − Mz·y/I1 + My·z/I2` at both ends (tension-positive, I1 ↔ x–y plane about z,
  I2 ↔ x–z plane about y); +Py compresses +y fibres. The same fibre at a shared node
  reads the same from both elements (`tests/solver/test_cbar_stress_sign.py`). NASTRAN-95
  `sbar2.f` agrees term by term; its plane-2 moment is `−My`.
- **CBAR stress output is the NASTRAN/MSC `STRESSES IN BAR ELEMENTS` layout** (`BarStress`;
  DEF-M18 #21): `SA1–4`/`SB1–4` are **bending-only** at C, D, E, F,
  `σ_b = −M1·y/I1 − M2·z/I2` on the force-table plane moments; `AXIAL = P/A`;
  `SA-MAX/MIN = AXIAL + max/min(SA1–4)` are the extreme **totals**. A point left at (0, 0)
  contributes 0.0 and bounds MAX/MIN, as in NASTRAN. Stress and force tables are on the
  same face and plane convention by construction
  (`tests/solver/test_cbar_force_layout.py` G5).
- **CROD/CONROD force output is the NASTRAN `FORCES IN ROD ELEMENTS` layout on the same
  +x-face resultants** (`RodForce`, `solver/element_recovery.py`; #38): `AXIAL = P = +f[6]`
  (tension +), `TORQUE = T = +f[9]` (right-handed about `e_x = GB−GA`), through the same
  `bar_internal_resultants` helper as CBAR, so a rod and a `PA=PB=56` CBAR print identical
  columns (V27). `STRESSES IN ROD ELEMENTS`: `AXIAL STRESS = P/A`, `TORSIONAL STRESS =
  T·C/J`. A rod has no orientation vector; its local y/z are irrelevant to every output.
- **MONSECT/section-cut sign = the CBAR end-B sign, with no flip:** the cut reports the
  resultant of all applied loads (aero + inertia + reaction, each column signed alike)
  on the **outboard** side, about the cut plane's axis intercept, rotated into the cut
  CID frame; on-plane grids count inboard so a cut at a node equals the CBAR internal
  force there (`results/section_cuts.py:184-263`, gate
  `tests/aero/test_section_cuts_sol144.py:68-93`). Closed-form anchor: tip load +P in
  +z gives `Vz = +P`, `Mx = +P(L−s)` (`tests/results/test_section_cuts.py:51-72`) — so
  on an up-loaded right wing, **Vz and Mx are positive at the root and decay to the
  tip**. **Never** apply symmetry parity to a cut; a half-model cut is already the
  per-side load. MONPNT1/MONPNT3 *do* carry parity (Fx/Fz/My doubled, Fy/Mx/Mz zeroed
  when SYMXZ; `results/monitor_points.py:29-65`).
- **Shear/moment/torsion diagrams plot the raw signed values** — station on the x-axis,
  no engineering-diagram inversion, no sagging/hogging re-orientation
  (`viewer/results_view.py:515-538`). The sign you read off the plot is the section-cut
  sign above.
- **SPCFORCE = the force the constraint applies to the structure**
  (`R = K·u − f_applied` at the SPC DOFs, `solver/sol101.py:221-264`). Stored in basic;
  **printed in the grid CD frame** (Q1) — so the f06 SPCFORCE block and the monitor
  reaction column (which consumes the stored basic vectors) can differ in frame on a
  CD≠0 model. A constraint, rigid element, CBAR orientation or CBUSH that names a
  direction at a CD≠0 grid is refused (#65), so the frames differ in print only. **⚠ OLOAD prints only a GRAV echo today** — no applied-load block exists
  (DEF-M19).
- **Applied loads are used exactly as authored** (FORCE/MOMENT/GRAV: no hidden sign,
  right-hand rule about the given axis, GRAV direction vector must itself point down;
  `assembly/load_vector.py:20-81`) — in SOL 101, in the restrained aeroelastic path and,
  since #6, in a SOL 144 **trim**, where the subcase `LOAD` set is a body-fixed basic-frame
  load added to the trim RHS un-scaled by `q` (ANGLEA is a flow angle; the body never
  rotates, so a body-axis thrust line stays a body-axis thrust line — no follower term).
  `GRAV` is refused in a trim `LOAD` set: gravity enters a trim through `URDD3` only (§5).
  Exported FORCE/MOMENT trim loads are physical CID-0 loads, verbatim
  (`results/load_export.py:45-63`); `maneuver_loads.bdf` carries aero + inertial + applied.
- **Monitor / section-cut `applied` column** (#6): the subcase `LOAD` set summed like the
  inertia column, same sign, same frame; present only when the subcase selected a `LOAD`
  (f06 source line `+ APPLIED`; CSV `Fz_applied`, `c*_applied` are `0.0` otherwise).
- **CONM2 products of inertia are NASTRAN's (#66):** the fields are the products
  `I21 = ∫ρ x₁x₂ dV` etc. and the matrix carries them negated,
  `I_cid = [[i11,−i21,−i31],[−i21,i22,−i32],[−i31,−i32,i33]]` (MSC Nastran 2024.1 QRG
  PDF p.1449–1450, remark 5; `assembly/mass_matrix.py`, gated by
  `tests/assembly/test_conm2_products_of_inertia.py`). Until #66 sbeam used the fields
  unnegated; a deck written for that rule must negate I21/I31/I32. Single source for the
  field meanings: `02_card_reference.md` (CONM2).

## 10. Engines and powered effects

- **There is no propulsion *model*** — no actuator disc, slipstream or gyroscopic term
  exists in code (Known Limitations, `00_program_overview.md`). Powered **aero** enters
  **only** through the ordinary correction cards (W2GJ/WT2/CPINJ + body TOTAL rows)
  built from powered data — the "corrections position", theory
  `02_realistic_airplane_sol144.md` §7.
- **Thrust and engine torque enter a SOL 144 trim as applied structural loads** (#6,
  2026-10-24; design note `25_notes/thrust_in_trim_applied_load.md`): `FORCE` /
  `MOMENT` cards at the engine-mount grid, selected by `LOAD` in the trim subcase, added to
  the trim RHS beside the aerodynamic and inertial loads (§9 bullet). Which free label
  balances them is decided by the trim card: with `SUPORT 35` the thrust x-component is
  reacted at the SPC and the pitch trim sees `T·(z_ref − z_T)`; with `SUPORT 135` and a
  free `URDD1` the surge is trimmed (`m·URDD1 = T + Fx_aero`) and the pitch trim sees the
  thrust moment **about the CG**, `T·(z_cg − z_T)`. Gates: `tests/aero/test_thrust_trim.py`
  (V-THR, `sample/validation/val_thrust_trim.bdf`). A thrust moment is never folded into a `cm0`.
- **Propeller handedness** (decided 2026-10-24 with #6, consumed by the torque trim on
  `sample/validation/val_lateral_aileron_rudder.bdf` `SUBCASE 3`): a propeller is **clockwise** when it
  turns clockwise as seen **from behind** (the pilot's view; Lycoming, Continental, PT6) —
  its rotation vector is along basic **−x** (forward). Consequences, all for clockwise
  (counter-clockwise flips every sign):
  - **Torque reaction on the airframe = `+Mx` basic** of magnitude `Q = P/Ω` at the mount
    (`MOMENT sid gid 0 Q 1. 0. 0.`): starboard wing up, the textbook roll toward **port**.
    Wings level therefore trims a **negative** `AIL` (starboard TE-up, §6 D1). Gate:
    `tests/aero/test_lateral_cases.py` G8 (`AIL = −0.0351` for `Q = 35`, `AIL < 0`).
  - **Swirl in a powered correction:** the slipstream rotates with the propeller — downwash
    (`Δα < 0`) on the **starboard** side of the nacelle, upwash on the port side, written
    into the per-strip `a0`/`W2GJ` increments with the §3 sign rule; a fin above the
    slipstream sees a `+y` crossflow, i.e. `+Fy` at the tail, i.e. nose-to-port = `+CMZ`
    basic (§6 D2) — the familiar left-turning tendency. Documented rule, **ungated** until a
    powered correction deck exists.
  Engine torque / gyroscopic *case sets* (23.361/.363) remain out of scope
  (`30_future/02_parked.md`); the single torque trim above is the convention's consumer.

## 11. Convention figures

| Figure | Depicts |
|---|---|
| `figures/sign_conventions_state.svg` | Basic frame vs textbook axes; α, SIDES(−β), rate-label senses, control deflection |
| `figures/sign_conventions_internal_loads.svg` | CBAR end-B recovery signs; section-cut face and SMT-diagram signs |
| `../20_theory/figures/maneuver_rates.svg` | Rate downwash mechanisms (q, p, r) |
| `../20_theory/figures/section_cut.svg` | MONSECT cut plane, reference point, component labelling |

These four figures are the required sign-convention appendix of the future TeX/PDF
critical-case loads report (backlog item "Loads envelope & critical-case report").

## 12. Dynamic gust response (SOL 146)

Owner: `sbeam/solver/sol146.py`, with the gust column in `aero/unsteady.py`
(`gust_incidence`). Equations: `20_theory/05_dynamic_gust.md`.

- **Gust angle.** Gust velocity over flight speed, in radians. Every transfer function
  (`Sol146Result.h_load`, `h_modal`) is per unit gust angle at the gust reference point;
  time histories and random results carry the deck's scale (`GUST WG` times the load's
  function).
- **Direction and sign.** The gust velocity is along +z of the aerodynamic coordinate
  system (`AERO ACSID`; basic +z, up, when it is 0). A box takes the incidence
  `n·ĝ`, with `n` its normal: a positive vertical gust is an up-gust and loads a wing as
  a positive `ANGLEA` does. For a lateral gust (z of `ACSID` along basic +y) the air
  moves to starboard, and a fin is loaded as by a positive `SIDES`: at zero frequency
  the gust force is that column of the trim solution, sign included.
- **Reference point.** `GUST X0` is a streamwise station in `ACSID`; in basic it is the
  origin's x plus `X0`. The gust at a box is the gust at the reference point delayed by
  `(x_j − x_0)/V`, with `x_j` the ¾-chord control point.
- **Time convention.** `e^{+iωt}`, as for the doublet lattice. A discrete gust starts at
  t = 0 at the reference point, and every response is zero at t = 0.
- **Frequencies and spectra.** Frequencies are in cycles per unit time (Hz with seconds);
  a power spectral density is one-sided, per unit of that frequency, so its integral
  over f ≥ 0 is the mean square. N₀ is in the same frequency unit.
- **Damping.** `TABDMP1` values are converted to the structural damping coefficient g
  (g = 2·C/C₀ = 1/Q) and applied as viscous modal damping `b = g·ω_n·m`.
- **Loads.** Monitor points and section cuts keep the frames, reference points and signs
  of §9; a load is the sum of the forces outboard of it, and is the increment due to
  the gust: the steady 1 g load is not in it.
