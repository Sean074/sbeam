# Aeroelastics Phases C + G0 — SOL 144 Static Aeroelastics & Maneuver Loads

Phase C + G0 code standard: the SOL 144 trim solve, stability derivatives, divergence,
output/exports, transient maneuver loads (MANVR), and monitor points. Part of the
aeroelastics guide — see [`05_aeroelastics.md`](05_aeroelastics.md) for the architecture
overview, validation status, and supported-card table; [`05a_aero_vlm.md`](05a_aero_vlm.md)
for the Phase A aerodynamics; [`05b_splining.md`](05b_splining.md) for the Phase B splines.

---

## Phase C — SOL 144 Static Aeroelastics

### Governing Equation

The flexible static aeroelastic equilibrium on the SPC-free a-set:

```
(K_aa − q · Q_aa) · u_a  =  q · f_g  +  f_struct
```

where:
- `K_aa` — structural stiffness reduced to the a-set (SPC + RBE3 applied)
- `Q_aa` — flexible aerodynamic stiffness `G_dispᵀ S_kj (A_jj*)⁻¹ D_jk G_slope`
- `f_g` — baseline aero load from camber/twist/incidence normalwash (from `build_fg`)
- `f_struct` — structural load from the BDF `LOAD` set

Step 50 solves this equation without trim variables (Steps 51–52 add trim card
parsing and the full SOL 144 solve with `Q_ax·δ_x`).

> **`LOAD` applies to both paths.** `run_aeroelastic_static` combines a `LOAD` set with
> the aero load as above, and since #6 (2026-10-24; design note
> `25_notes/thrust_in_trim_applied_load.md`) so does the **trim**: the subcase's
> `LOAD` set enters the trim RHS beside the aerodynamic and inertial loads, un-scaled by
> `q`, and flows into `net_loads`, the closure, the monitor/section `applied` column and
> the `maneuver_loads.bdf` export. `GRAV` is refused in a trim `LOAD` set (gravity enters
> through `URDD3`). The DEF-M4 refusal of `TRIM` + `LOAD` is retired; an `MANVR` or
> `DIVERG`-only subcase carrying `LOAD` raises instead of dropping it. See "Applied
> structural load in a trim" under Step 52.

---

### `coupling.py` — Phase C Coupling Functions

Three pure linear-algebra functions in `sbeam/aero/coupling.py` implement the
Phase C matrix chains. They operate on already-built AeroModel quantities.

#### `build_qaa(aero, g_load, g_slope) → np.ndarray`

```
Q_aa = G_load^T  S_kj  (A_jj*)^-1  D_jk  G_slope    shape (n_g, n_g)
```

| Arg | Shape | Description |
|-----|-------|-------------|
| `aero` | — | AeroModel (provides `skj`, `ajj_inv_corr`, `djk`) |
| `g_load` | (3n_box, n_g) | Force-transfer spline from `build_spline_operators` (`g_disp` + Step 64 load injection) |
| `g_slope` | (n_box, n_g) | Slope spline from `build_spline_operators` |

Every `gᵀ·f` transfer in the SOL 144 / maneuver chain — `Q_aa`, `f_g`, `Q_ax`,
`grid_loads`, the modal GAFs — uses `g_load`, so `LOADINJ` body-panel and
un-splined-box forces reach the force balance and the exports (Step 64 / DEF-M1).
`g_disp` remains the kinematic operator used for displacement recovery only.

Returns the **g-set** Q_aa (dense, unsymmetric in general). Reduction to the
a-set is done downstream via the shared `assembly.reduction.reduce_to_aset`
path (wrapped by `sol144.build_qaa_aset`).

#### `build_fg(aero, g_load) → np.ndarray`

```
f_g = G_load^T  S_kj  (A_jj*)^-1  w_g               shape (n_g,)
```

Baseline aero load from the `W2GJ` normalwash at zero elastic deflection.
The trim/static RHS contribution is `q · f_g`.

#### `build_gaf(qaa, phi) → np.ndarray`

```
Q_hh = Phi^T  Q_aa  Phi                              shape (n_modes, n_modes)
```

Modal generalized aerodynamic force (GAF) matrix. `phi` and `qaa` must be on
the same DOF set. Used by the modal-truncation ROM in `sol144.solve_rom`.

---

### `sol144_static.py` — Step 50 Aeroelastic Static Solver

**Module:** `sbeam/solver/sol144_static.py` (P13/DEF-R3: the Step-50 cluster —
`run_aeroelastic_static`, `build_qaa_aset`, `solve_direct`, `solve_rom`,
`mode_acceleration_recovery` — lives here as the reference/test-scaffolding
path; it has no production callers.  All five names remain importable from
`sbeam.solver.sol144` via the facade, so the imports below are unchanged.)

#### Public entry point

```python
from sbeam.solver.sol144 import run_aeroelastic_static

result = run_aeroelastic_static(
    bulk,           # BulkData
    subcase,        # SubcaseControl (uses spc_sid, load_sid, method_sid)
    aero,           # AeroModel — must have g_slope, g_disp and g_load populated
    q,              # float — dynamic pressure in consistent units
    use_rom=False,  # bool — enable modal-truncation ROM with mode-acceleration
    sol103_result=None,  # Optional[Sol103Result] — pre-computed modes for ROM
)
# result: Sol144Result
```

`aero` must be built with `build_aero_model(bulk, grid_index=grid_index)`
to populate the spline operators; raises `ValueError` otherwise.

When `use_rom=True` and `sol103_result is None`, SOL 103 is run internally using
`subcase.method_sid` (raises if `method_sid` is None).

#### Private helpers

| Function | Purpose |
|----------|---------|
| `build_qaa_aset(bulk, aero, grid_index, spc_sid, f_g_full)` | Reduce g-set Q_aa and K_aa to the a-set via RBE3 + SPC partition |
| `solve_direct(K_aa, Q_aa, f_aa, q, free_dofs, n_dofs)` | Dense direct solve of `(K_aa − q·Q_aa)·u_a = f_aa`. `K_eff` is factored **once** (DEF-R6): the singularity check is an LU + LAPACK `gecon` 1-norm condition estimate (`sbeam/linalg_utils.py`, threshold 1e15 unchanged) and the same LU serves the solve via `lu_solve` |
| `solve_rom(K_aa, Q_aa, f_aa, q, phi_free)` | Modal-truncation ROM solve |
| `mode_acceleration_recovery(K_aa, Q_aa, f_aa, q, phi_free, xi, k_aa_lu)` | Mode-acceleration correction |

#### `build_qaa_aset` algorithm

Since Step 59 the RBE3 + SPC reduction itself lives in
`sbeam/assembly/reduction.py` (`reduce_to_aset(bulk, grid_index, spc_sid) →
AsetReduction`), shared by SOL 103, SOL 144, and `maneuver_qs`.
`build_qaa_aset` composes it for the (K, Q, f) triple:

```
1. Q_gg = build_qaa(aero, aero.g_load, aero.g_slope)    # (n_g, n_g) dense
2. K_gg = assemble_global_stiffness(bulk)                  # (n_g, n_g) sparse CSR
3. red  = reduce_to_aset(bulk, grid_index, spc_sid)        # T + a-set partition
4. K_aa = red.reduce_matrix(K_gg, dense=True)              # (n_a, n_a) dense
5. Q_aa = red.reduce_matrix(Q_gg)                          # (n_a, n_a)
6. f_aa = red.reduce_vector(f_g_full)                      # if supplied
7. free_dofs = red.free_dofs   # g-set DOF indices for the a-set rows/cols
```

`AsetReduction` also provides `reduce_rect` (rectangular column blocks: Q_ax,
M_ax), and `expand_to_g` (a-set → g-set scatter through the RBE3/RBAR `T`
matrix so slave DOFs follow their masters). `reduce_matrix` preserves input
sparsity when no dependent DOFs exist (SOL 103's sparse path); `dense=True`
forces the dense result the SOL 144 solves need.

Rationale for always-dense K_aa in SOL 144: adding dense Q_aa to sparse K would
require a mixed-format code path; converting K to dense at this point is
consistent with the RBE3 dense-fallback precedent in `sol101.py` (Risk KC1 from
the backlog).

`sol144._compute_aset_data` (a tuple-returning wrapper around `reduce_to_aset`) was
removed once its last caller went through `reduce_to_aset` directly; call
`reduction.reduce_to_aset` / `reduction.expand_to_g` from new code.

**SPC on a rigid-dependent DOF is fatal (DEF-M9).** A DOF eliminated by an
RBE2/RBAR/RBE3 has no equation left to constrain, so `reduce_to_aset` raises naming the
grid, the DOF and the owning element. It used to filter such DOFs out silently: the
constraint never applied, the DOF stayed free to follow its master, and no reaction was
reported. NASTRAN fatals on the same m-set/s-set overlap. Since DEF-R5, **SOL 101 also
goes through `reduce_to_aset`** (it previously hand-rolled the reduction, bug included),
so all four solvers inherit the one check.

#### Mode-acceleration recovery

For a truncated modal basis `Φ` (first `n_m` columns), the mode-displacement
estimate `u_md = Φξ` leaves a static residual. The mode-acceleration correction
applies the pure structural flexibility to that residual:

```
residual = f_aa - (K_aa - q·Q_aa) · Φξ
u_a      = Φξ  +  K_aa⁻¹ · residual
```

`K_aa⁻¹ · residual` is computed cheaply via `lu_solve(k_aa_lu, residual)` where
`k_aa_lu` is the LU factorization stored in `Sol144Result.k_aa_lu`. When all modes
are retained the residual is zero and the correction vanishes identically.

---

### `Sol144Result` — Step 50 Result Dataclass

```python
@dataclass
class Sol144Result:
    displacements: np.ndarray          # (n_dofs,) full g-set; SPC DOFs zeroed
    bar_forces: dict                   # {eid: BarForce}
    bar_stresses: dict                 # {eid: BarStress}
    q_aa: np.ndarray                   # (n_a, n_a) flexible aero stiffness on a-set
    q: float                           # dynamic pressure used in this solve
    free_dofs: list                    # a-set DOF indices into the g-set (len = n_a)
    k_aa_lu: tuple                     # (lu, piv) from lu_factor(K_aa); reused by Step 52
    modal_coords: Optional[np.ndarray] # (n_modes,) ξ; None when use_rom=False
    phi_free: Optional[np.ndarray]     # (n_a, n_modes); None when use_rom=False
    k_hh: Optional[np.ndarray]         # (n_modes, n_modes) Φᵀ K_aa Φ
    q_hh: Optional[np.ndarray]         # (n_modes, n_modes) Φᵀ Q_aa Φ (modal GAF)
```

`k_aa_lu` is stored for Step 52 reuse: the pure structural stiffness factorization
is needed for the mode-acceleration correction in each trim subcase without
re-factorizing K_aa.

---

### V-C3 Acceptance Criteria (Step 50)

All tests in `tests/aero/test_step50_qaa.py`:

| ID | Test | Tolerance |
|----|------|-----------|
| V-C3-1 | `Q_aa.shape == (n_a, n_a)` and `K_aa.shape == (n_a, n_a)` | exact |
| V-C3-2 | `run_aeroelastic_static(q=0)` displacements ≡ `run_sol101` | 1e-10 |
| V-C3-3 | ROM (all modes) + mode-acceleration ≡ direct solve | 1e-6 |
| V-C3-4 | At n_modes/4: MA CBAR root-moment error < MD error | MA < MD always |
| V-C3-5 | `lu_solve(k_aa_lu, K_aa @ e1) ≈ e1` | 1e-10 |

---

## Step 51 — Trim Card Set Parsing

Step 51 added BDF-parsing support for the static aeroelastic trim card set: the cards are
parsed, stored in `BulkData`, and cross-referenced. The trim solver that consumes them
arrived in Step 52 (below).

### Data model

All trim objects live in `sbeam/model/aero.py` and are stored in `BulkData` as:

| `BulkData` field | Type | Key |
|-----------------|------|-----|
| `aestats` | `dict` | `{id: Aestat}` |
| `aesurfs` | `dict` | `{id: Aesurf}` |
| `aelists` | `dict` | `{sid: Aelist}` |
| `trims` | `dict` | `{sid: Trim}` |
| `divergs` | `dict` | `{sid: Diverg}` |
| `trimvars` | `dict` | `{id: Trimvar}` |
| `trimobjs` | `dict` | `{sid: Trimobj}` |
| `trimcons` | `dict` | `{sid: list[Trimcon]}` |

### Cross-reference validation (in `parse_bulk_data()`)

1. **AESURF → AELIST / CORD2R**: `alid1` must exist in `bulk.aelists` and `cid1` in
   `bulk.cord2rs` (or be 0); `cid2`/`alid2` are given together or not at all and must exist
   likewise; no box may be in both halves' lists (#9 — both halves are consumed).
2. **AELIST → CAERO1 box range**: every element ID must fall within
   `[caero.eid, caero.eid + nspan×nchord − 1]` for at least one CAERO1.
3. **TRIM label**: every key in `trim.vars` must be defined by an AESTAT or AESURF card.

### DOF-count diagnostic

After cross-reference validation, `parse_bulk_data()` emits `UserWarning` for degenerate
trim conditions:

- **Fully prescribed** (`len(free) == 0`): all trim variables have prescribed values — no
  DOFs remain for the solver.
- **Over-determined without objective** (`len(free) > len(prescribed)` and no TRIMWGT
  present): the system cannot be solved as a square system; a TRIMWGT card is required to
  specify the weighted least-squares objective.

### Case control

SOL 144 subcases may declare:

```
SOL 144
SUBCASE 1
  TRIM    = 10
  DIVERG  = 20
  MASSCASE = 30
```

`SubcaseControl` gains `trim_sid` and `diverg_sid` fields (both `Optional[int]`, default `None`),
plus `massset_sid` for the Step 60 payload / mass case (see
[Mass cases](#mass-cases--masscase-payload-conditions-step-60)). `MASSSET = n` selects an MSC
mass combination into the same field (#102; `mass_card` records which command was used;
card reference "MASSSET — MSC mass combination").

**The case control is checked against the model before any subcase is solved (#124).**
`sbeam.solver.precheck.check_case_control(cc, bulk)` returns every fault, and the command
line (`require_runnable`) stops with the whole list:

| Fault | Message |
|---|---|
| A subcase selects no TRIM, DIVERG, MANVR or GUSTLF | "needs a driver" |
| `TRIM`, `TRIMWGT`, `DIVERG`, `MANVR`, `GUSTLF`, `MASSCASE` = n with no such card | "… n not found in the bulk data" |
| `MANVR` with `TRIM`, `GUSTLF` or `DIVERG` in one subcase | "MANVR cannot combine with …" |
| `LOAD` on a MANVR or divergence-only subcase | "LOAD combines only with a TRIM subcase" |
| `LOAD` = n with no such set, or a set that holds a GRAV | "LOAD n not found" / "references GRAV" |
| `TRIM` = n beside a `GUSTLF` whose card names another TRIM | "names TRIM m" |
| A MANVR subcase and no SUPORT in the deck | "needs a SUPORT card" |
| A modal MANVR whose MANTRIM has no RHO | "needs RHO on MANTRIM" |

The parser does not make these checks: it checks cards against cards, and such a deck
parses. Before #124 most of them stopped the run from inside the solver when the subcase
was reached, with the earlier subcases' work lost. Two did not stop it at all: `MANVR` with
`TRIM` in one subcase ran the maneuver and ignored the TRIM, and `TRIMWGT = n` naming no
card ran the trim with no objective. Both are now refused (input that is not acted on is
refused, `CLAUDE.md` rule SB-1). The check is not part of `parse_bdf`, so a deck that cannot yet
run can still be read, which is how the viewer opens one to complete it. These are sbeam's
own consistency rules; no MSC rule is claimed for them. Only SOL 144 is checked: SOL 101
and 103 report a missing LOAD, SPC or METHOD from the solver.

### Over-determined trim (sbeam-defined cards)

When the number of free trim variables exceeds the number of equilibrium equations,
the problem is over-determined. sbeam uses three sbeam-defined cards to handle this:

| Card | Role |
|------|------|
| `TRIMVAR` | Per-variable initial guess and bounds (`lb < ub`) |
| `TRIMWGT` | Weighted-L2 objective `J = Σ wᵢ·δᵢ²` over the listed trim-variable labels |
| `TRIMINEQ` | Inequality on one trim variable (`LE` or `GE`); one set (one SID) per deck |

The optimiser uses these cards when `n_free > n_suport` — see **Over-determined trim
solve** below. The case-control `TRIMWGT = sid` selects the objective for a subcase
(`SubcaseControl.trimobj_sid`); a single defined `TRIMWGT` is used by default.

Since #77 none of the three is skipped without a message:

- Every label must be an AESTAT or AESURF label (checked after the read). Coefficient
  names such as `CL` are not labels.
- **Every trim is checked against the TRIMVAR bounds and the TRIMINEQ set**
  (`check_trim_limits`), including a determined trim, an over-determined trim with no
  redundancy left, and a value the TRIM card prescribes. A violation refuses the run.
- A TRIMWGT whose weighted labels do not fix the redundancy is refused. It used to fall
  back to unit weights on every free variable.

---

## Step 52 — SOL 144 Trim Solver (CLOSED 2026-06-14)

`solver/sol144.py:run_sol144_trim(bulk, subcase, aero)` implements the **determined** trim
case (`n_free_labels == n_SUPORT_DOFs`) and the **over-determined** (redundant-control) case
(null-space reduction + weighted-L2 `TRIMWGT`/`TRIMINEQ`/`TRIMVAR`, gate V-C4).
Since P13 (DEF-R1) the function is a short orchestrator over private `_stage_*`
helpers threaded through a `_TrimState` dataflow context (validate → mass case/Mach →
labels → reference geometry → CPINJ echo → downwash + a-set reduction → Schur solve →
displacement recovery → derivatives → totals → flight/net loads → monitor outputs →
result packing); the Schur machinery itself lives in `sol144_trim_solve.py` and the
derivative blocks in `sol144_derivs.py` (see the module map in `05_aeroelastics.md`):

1. Build `D_jx` (per-box normalwash per unit trim label: ANGLEA `−n_z`, SIDES `−n_y`; the
   rate labels PITCH/ROLL/YAW as the one kinematic rule `(2/L_ref)·n̂·(ê × (r − r_ref))` about
   the RCSID origin with `ê = +ŷ / −x̂ / −ẑ` — `−(2/cref)(x−x_ref)` and `−(2/bref)(y−y_ref)` on
   a planar wing, `−(2/bref)(x−x_ref)·n_y` sidewash on a fin, zero pitch-rate normalwash on a
   fin (#8, charter §5); URDD1–6 `0`, AESURF `−(ĥ × n)·x̂·eff` about the `cid1` hinge axis ĥ —
   reducing to `−n_z·eff` for a spanwise hinge) and `Q_ax = G_dispᵀ S_kj A_jj*⁻¹ D_jx` on the
   g-set.
2. Reduce `Q_ax`, `K`, and the RHS (baseline `q·f_g` + prescribed-variable aero + URDD
   inertial load + the subcase's applied `LOAD` set `f_struct`, #6) to the a-set via the
   same RBE3 + SPC partition as SOL 101.
3. Partition the a-set into l-set / r-set (SUPORT DOFs), set `u_r = 0`, and solve the
   Schur-complement system for the free trim variables and `u_l`.
3a. **Yaw-rate wing term** (Step 67a, `_stage_refine_yaw_rate`). The wing half of the
   yaw-rate effect is a spanwise dynamic-pressure asymmetry, not a normalwash, so it is a
   *force-side* column `ΔQ_ax[:, YAW] = G_dispᵀ(s ⊙ f_box,steady)` with
   `s_j = −(4/b_ref)(y_j − y_ref)` (`aero.integration.build_fjx_yaw`; theory §7.2 Eq. 28a),
   scaled by the trimmed loading and hence trim-state-dependent. Steps 3–4 therefore
   iterate: solve → rebuild the column at the new loading → re-solve, until the trim
   variables stop moving (≤ 8 iterations, 1e-10 relative; a warning if not). The stage is
   **gated** on `YAW` being a trim label AND either free or prescribed nonzero, so a deck
   without a yaw-rate case runs the single linear solve exactly as before and its results
   are bit-identical. Reference loading: the converged elastic, corrected, *steady* box
   forces (the increment is first order in ΔU/U and must not scale itself). The increment
   is part of the trimmed load — it flows into the totals, the per-box forces, the
   flight-load export and the balanced-maneuver net load — and the f06 TRIM VARIABLES block
   echoes `YAW-RATE WING TERM ACTIVE` with the iteration count when it is live. The
   reference loading is the steady normal force **plus** the streamwise induced drag
   (Step 67b, `build_fx_induced_drag`), so the scaling yields both the wing `C_lr` (from the
   lift) and the wing `C_nr` (from the drag). The symmetric drag itself never enters the
   baseline load, `CX` or the export; only its yaw-rate asymmetry does, which is a real
   antisymmetric fore-aft wing load whose resultant is the reported `C_nr`.
4. Recover CBAR forces/stresses, rigid and (analytic) restrained derivatives, total CL/CM,
   per-AESURF hinge-moment derivatives (`_compute_hinge_moments`, moment of the box forces about
   each control's `cid1` hinge axis), and return a `Sol144TrimResult`.

The Schur partition structure is equivalent to the MSC r-set/l-set method. The review-era
defects (AE1–AE7, AE9, AE10) are all resolved; the HA144A benchmark passes on both subcases
within the ≤1%-full-scale gate (measured ≤0.4% FS — see "Validation status & known
limitations" at the top of this document). Step 52 closed 2026-06-14 with the
over-determined trim and the lateral rate derivatives (`C_lp`/`C_nr`/`C_lβ`). The
unrestrained (mean-axis) column, **AE8b**, closed on 2026-07-05 (`05_aeroelastics.md`).

### Trim acceptance gates — V-AE1f and V-AE1d (`tests/aero/test_ae1_fullspan.py`)

The HA144A trim is gated on the full-span deck (`sample/ha144a/ha144a_fullspan_sbeam.bdf`,
SYMXZ=0, whole-airplane = 16000 lb) — the parity ground truth since half-span support
was removed (AE1 Step D).

- **V-AE1f** — SC1 ANGLEA/ELEV within a shared ~2% relative tolerance, lift = 16000 lb,
  mirrored-spline rigid-pitch reproduction, and emergent symmetry (antisymmetric DOF ≈ 0,
  L/R wing tips match). SC2 is sign/increment-gated only.
- **V-AE1d** (AE1 Step F, closed 2026-06-13) — the same SC1/SC2 trim, but each TRIM variable
  is gated against its **full-scale physical range**, not relative to its NASTRAN target:
  - SC1 **live, relative**: ANGLEA within 1.5% (actual +1.1%; not chased — no bulk re-tuning),
    ELEV within 1%, lift within 1% of 16000 lb. (SC1 is rigid-dominated with a trim point well
    away from zero, so a relative tolerance is meaningful there.)
  - SC2 **live, %-full-scale**: ANGLEA within 0.3° (1% of the 30° AoA stall band), ELEV within
    0.4° (1% of the 40° elevator throw). A relative tolerance is meaningless for SC2 — its trim
    AoA passes through ~0 as q rises, so a fixed absolute error reads as an exploding percentage
    (the old gate saw "+136%" for a 0.107° miss). SC2 actual: ANGLEA 0.36% FS, ELEV 0.23% FS,
    both inside the gate. The residual ~0.1° is a **q-invariant common-mode offset** — the same
    absolute error already accepted at SC1, not a high-q flexible defect; its optional root-cause
    is tracked as MINOR AE8a. (AE1 Step G — the analytic restrained derivatives — is closed and
    did **not** move SC2: the derivatives are an output, not the trim driver.)

### Coupling-path cross-check — V-AE3 (`tests/aero/test_vae3_cross_check.py`)

An INDEPENDENT confirmation that the force/moment coupling path is correct, closing the AE13
blind spot where every aero gate was only self-consistent (a common scale error or factor-of-2
parity bug would pass). The box force/moment is built two ways on the same model:

- **Path A (coupling)** — the SOL 144 chain: `f_box = skj @ (ajj_inv_corr @ w)` with `w` the
  `D_jx` ANGLEA column (`= −n_z`); totals via `pitch_moment`.
- **Path B (independent)** — `solve_rigid_cl` (`sbeam/aero/vlm.py`), which rebuilds its own AIC
  and Kutta–Joukowski resultants in a separate module; at unit q `Fz = CL·S_ref`,
  `My = CM·S_ref·c_ref`.

Both paths are driven with the SAME alpha-only normalwash (W2GJ baseline `wg` excluded so the
excitations match) and the SAME effective Mach (`aero.mach`, the deck's TRIM Mach). On HA144A (full-span, M=0.9)
and `val_vlm_rect_ar8` (planar, M=0) the Path-A totals match the `solve_rigid_cl` resultants to
machine precision; a parity proxy (halving `f_box`) fails the 1% gate by ~2×, confirming the gate
discriminates — unlike `test_phase_b.py::test_tz_sum_vs_cl_magnitude`'s
`min(err_full, err_half) < 0.02`, which accepts both the correct lift and exactly half of it.

### Restrained derivatives — analytic Schur form (`tests/aero/test_ae1_restrained_derivs.py`)

`_compute_restrained_derivs` returns the **exact analytic** restrained stability derivatives
from the Schur factorisation (AE1 Step G): per label δ, `∂u_l/∂δ = K_ll⁻¹·C_ax_l` (K_ll
already carries the `q·Q_aa` aero feedback), then the linear `∂w → ∂γ → ∂f_box` chain gives
`CZ = Σ∂Fz/∂δ / S_ref` and `CMY = pitch_moment(∂f_box)/(S_ref·c_ref)`. This replaced the
prior finite-difference hybrid (AE8); because the trim is linear in δ the two agree to
round-off. Gate V-AE1e (partial): rigid columns unchanged (CZα 5.071, CMα −2.871), restrained
CZα 5.112 vs NASTRAN Table 7-1 5.103 (q=40) within 1%. The unrestrained (mean-axis) derivative
set and the remaining Table 7-1 restrained columns are still open on **AE8b** (backlog Step AC2).

### Lateral / directional rate derivatives — `C_lp`, `C_nr`, `C_lβ` (Step 52)

`compute_rigid_derivs` and `_compute_restrained_derivs` emit the roll/yaw **moment**
coefficients alongside the longitudinal `CZ`/`CMY`:

```
CMX = Mx / (S_ref · b_ref)    rolling moment   → C_lp = ∂CMX/∂ROLL,  C_lβ = ∂CMX/∂SIDES
                                               → C_lr = ∂CMX/∂YAW  (Step 67a wing lift asymmetry)
CMZ = Mz / (S_ref · b_ref)    yawing moment    → C_nr = ∂CMZ/∂YAW  (fin sidewash + Step 67b wing drag asymmetry)
```

`Mx`, `Mz` are the full 3-component cross-product resultant `Σ(r_box − ref) × F_box`
(`aero_moment_resultant`), about the AERO reference (`AEROS.RCSID` origin), so they carry the
side force `Fy` of any canted (±Γ dihedral) panel — the dihedral effect `C_lβ` falls out of the
Step 58 box normals automatically. The quasi-steady rate normalwash columns (ROLL, YAW) are
built in `build_djx` (no DLM) from the rigid-body velocity field about the RCSID origin
projected on each box normal (`_rate_column`, #8): on a planar wing roll rate is
`Δα(y) = p·(y − y_ref)/V∞`; a fin above the roll axis sees `p·(z − z_ref)` sidewash, and the
yaw-rate sidewash acts through the fin's `n_y`. **Sign convention:** moments are in sbeam's z-up / y-starboard aero
frame (the V-C-DIH frame), so the damping derivatives carry that frame's handedness rather than
a textbook z-down body-axis sign; the magnitudes and the ±Γ `C_lβ` symmetry are the
convention-independent content. Gate: `tests/aero/test_lateral_derivs.py` (V-LAT) — roll-rate
damping magnitude in the lifting-line band, clean ROLL↔Fz/My/Mz decoupling on a planar wing,
and the `C_lβ` sign-flip between `val_vlm_dihedral`/`val_vlm_anhedral` (zero on the planar deck).

### Lateral trim cases — steady roll and steady sideslip (V-LAT2, #10)

A lateral case is an ordinary determined trim: one free label per `SUPORT` DOF, the other
lateral labels prescribed. The shipped validation deck `sample/validation/val_lateral_aileron_rudder.bdf`
(AR 8 wing + vertical fin on a stiff spine; aileron pair as **one** `AESURF` with
`CID1`/`ALID1` starboard and `CID2`/`ALID2` port, both hinge +y outboard; rudder with hinge
+y **down**; `SUPORT 90, 46`; RCSID z-down at the root) runs both:

| Case | Prescribed | Free | Check (`tests/aero/test_lateral_cases.py`) |
|---|---|---|---|
| Steady roll | `ROLL = 0.05`, `SIDES = YAW = 0`, `URDD4 = URDD6 = 0` | `AIL`, `RUD` | `[CMX_δa CMX_δr; CMZ_δa CMZ_δr]·[δa; δr] = −[CMX_p; CMZ_p]·ROLL` from the solver's own restrained derivatives (rel 1e-8); `AIL < 0` (starboard TE-up for a right roll, charter §6 D1) |
| Steady sideslip | `SIDES = 0.05`, `ROLL = YAW = 0`, `URDD4 = URDD6 = 0` | `AIL`, `RUD` | same matrix, RHS from `[C_lβ, C_nβ]`; `RUD < 0` (TE-starboard holds the nose against the weathercock) |

With a single lateral `SUPORT` DOF the recipes reduce to `SUPORT 4` + `ROLL`, `URDD4 = 0`,
aileron free, and `SUPORT 6` + `SIDES`, `YAW = 0`, rudder free (the viewer presets; the
steady-roll parameter is the reduced rate `pb/2V`). Both trims are exact linear algebra on
the restrained table because the equilibrium is linear in the labels and the prescribed
accelerations are zero; the flexible spine changes the coefficients, not the identity.
The rigid control derivatives on this deck: rudder `CY_δr = +0.447`, `CMZ_δr = +0.241`
(`CMZ/CY` = the force-centroid arm exactly; `CY_δr / CY_β,fin = 1.05·τ(0.25)`, τ = 0.609 the
thin-airfoil flap factor), aileron `C_lδa = +0.302` against the strip estimate
`2·CLα·τ·∫c·y dy/(S·b) = 0.454` (ratio 0.66, the lifting-line band), `C_lp = 0.549`.
Monitor points and section cuts carry `Fy`, `Mx`, `Mz` through the same path as the
symmetric cases; the CLI writes `monitor_loads.csv` and `section_loads.csv` for both.
The sway force `Fy` is reacted by the SPC (no `SUPORT 2`), so `maneuver_closure` vanishes in
`Mx` and `Mz` only. Conventions: charter §5 (recipes), §6 (aileron, rudder).

### Applied structural load in a trim — thrust and engine torque (V-THR, #6)

A `TRIM` subcase may select a `LOAD` set (`FORCE`/`MOMENT` cards or a `LOAD` combination).
`_stage_validate_inputs` resolves it (refusing any `GRAV`, directly or through the
combination — gravity enters through `URDD3`, theory §7.3), `_stage_build_downwash_and_reduce`
adds `assemble_load_vector(bulk, load_sid)` to the g-set RHS **un-scaled by `q`**, and the
Schur reduction does the rest: `schur_b = f_rhs_r − K_rl·K_ll⁻¹·f_rhs_l` carries both the
load's rigid moment about the reference and its elastic aero coupling (the structure deflects
under the load, the deflection changes the normalwash) because `K_ll = K − q·Q_ll`. Nothing
decides separately whether the load "participates in inertia relief": the trim card does.

| Label state in the load's direction | What balances the applied load |
|---|---|
| a free aero label (`ANGLEA`, `ELEV`, `AIL`, …) | that label's aerodynamic increment |
| a free `URDD` label | the rigid-body acceleration — a free surge gives `m·URDD1 = T + Fx_aero` exactly |
| a prescribed `URDD`, or no label | nothing in the trim: the component is reacted at the SPC that restrains that rigid DOF, and shows in the closure and the MONPNT3 reaction column |

The loads are body-fixed basic-frame loads used exactly as authored (charter §9): `ANGLEA`
is a flow angle, the body never rotates in the solve, so a thrust line along body −x stays
along body −x at every trimmed α. Derivatives and the unrestrained intercepts are
sensitivities and do not change; the applied load is reported as its own six-component
resultant about the reference in the f06 (`APPLIED STRUCTURAL LOAD (LOAD=<sid>)`), as the
`applied` column of every `MONPNT3`/`MONSECT`, and inside `net_loads`.

**Two recipes, two moments.** With the ordinary `SUPORT 35` / `SPC 1246` the thrust
x-component is reacted at the SPC grid and only its moment **about that point** enters the
pitch trim: `ΔCm = T·(z_ref − z_T)/(q·S·c)`. With `SUPORT 135` and `URDD1` free the aircraft
also accelerates at `(T + Fx_aero)/m`; the inertia relief of that acceleration acts at the
CG, so the pitch trim sees the thrust moment **about the CG**, `ΔCm = T·(z_cg − z_T)/(q·S·c)`
— the textbook statement — and the closure vanishes in all six components. Both are correct
statements of different problems; the deck below gates both. Engine torque is a `MOMENT`
about `x` at the mount, with the sign fixed by the propeller handedness rule (charter §10):
a clockwise-seen-from-behind propeller puts `+Mx` basic on the airframe.

The shipped deck `sample/validation/val_thrust_trim.bdf` (AR 8 wing + horizontal tail with elevator on
a stiff spine; engine grid 0.5 below the nose on an `RBAR` pylon; `SUPORT 90, 135`,
`SPC1 1 246 90`, RCSID z-down at the reference; total mass 10, CG 0.05 below the reference;
one `TRIM` shared by three subcases — no load, `LOAD 710 = 1.0 × FORCE 701`, `LOAD 701`
directly; `T = 40` forward) measures, at `q = 51`:

| Quantity | No load | Thrust | Shift |
|---|---|---|---|
| `ANGLEA` (rad) | 5.01709e-2 | 4.79010e-2 | −2.2699e-3 |
| `ELEV` (rad) | −4.93314e-2 | −3.35498e-2 | **+1.5782e-2** (TE-down: a low thrust line pitches up) |
| `URDD1` (RCSID, forward +) | 0 | **4.0** = T/m | |
| `CMY` (aero, about the reference) | −0.012022 | −0.056140 | −0.044118 = −T·0.45/(qSc), the moment about the CG |

Gates (`tests/aero/test_thrust_trim.py`): the shift equals the solver's own Schur reduction
of the applied load alone (rel 1e-10) and, on a stiffened copy, the rigid 2×2 solve with
`ΔCm` about the CG (surge free) or about the reference (`SUPORT 35` variant, in-test), rel
1e-6; the direct `FORCE` set equals the `LOAD` combination bit for bit and doubling `T`
doubles every shift; closure ≈ 0 in all six components and `m·URDD1 = T + Fx_aero`; the nose
`MONSECT` carries `c1_applied = −T`, `c5_applied = +0.5·T` and the every-grid `MONPNT3`
closes with the applied column in the sum; derivatives identical across the subcases; `GRAV`,
`MANVR` + `LOAD` and `DIVERG`-only + `LOAD` raise; the CLI writes the f06 block, both CSVs
(with the `applied` columns) and `maneuver_loads.bdf`. The torque case lives on the lateral
deck: `sample/validation/val_lateral_aileron_rudder.bdf` `SUBCASE 3` applies `MOMENT 701` (`+Mx = 35`,
a clockwise propeller) with all lateral labels zero and trims `AIL = −0.0351` (−2.01°),
`RUD = +0.0022` — the 2×2 solve of the restrained table against `−[Q/(qSb), 0]` (rel 1e-8),
with `AIL < 0` the charter gate.

Not carried through the transient: an `MANVR` subcase with `LOAD` raises (the
initial-condition trim would take it and the time history would drop it); constant-load
carry-through is filed as #50.

### Over-determined trim solve — redundant controls (Step 52)

When `n_free > n_suport` (more free trim variables than equilibrium equations, e.g. redundant
control effectors), `run_sol144_trim` dispatches to `_solve_trim_overdetermined`. The trim
equilibrium `schur_A·δ = schur_b` (n_suport equations) is satisfied **by construction** through a
null-space reduction `δ = δ_p + N·z` (δ_p = least-norm equilibrium solution, `N = null(schur_A)`);
the redundancy coordinate `z` is then chosen by minimising the convex weighted-L2 TRIMWGT
objective `Σ wᵢ·δᵢ²` subject to the TRIMINEQ inequalities and TRIMVAR bounds (SLSQP on the small,
well-scaled reduced problem). The null-space form avoids handing the optimiser the stiff
equilibrium equality (whose rows carry structural-force magnitudes O(10³) that swamp the O(0.1)
trim variables). Because the objective is convex the optimum is initial-guess insensitive (KC6);
TRIMVAR `init` only seeds the warm start. `Sol144TrimResult.trim_mode` reports `"determined"` or
`"over-determined"` and is echoed in the f06 TRIM VARIABLES block. Gate: V-C4
(`tests/aero/test_trim_overdetermined.py`) — `min(PITCH²)` reproduces the determined ANGLEA/ELEV,
a TRIMINEQ forces its bound active, and the result is start-point independent.


---

## Running SOL 144 & Output (AE10 + Step 56)

A SOL 144 deck runs end-to-end from the CLI. The `.f06` opens with the bulk data the run
read and did not use, when there is any: an unselected `TRIM`, `DIVERG`, `MANVR` or mass
case, or a load set no subcase selects (#153; `02_card_reference.md`, "Cards a run does
not use").

```
sbeam ha144a.bdf
# → Written: ha144a.f06
# → Written: ha144a.aero_loads.bdf
```

**Dispatch (`main.py`, AE10).** Unlike the two-arg SOL 101/103 path, the SOL 144 branch
builds `grid_index` and an `AeroModel` (`build_aero_model`, which rejects `SYMXZ≠0`
half-span decks), seeds an `AeroCache` shared across subcases, and calls
`run_sol144_trim(bulk, subcase, aero, aero_cache=cache)` per TRIM subcase.

**f06 output (`build_f06_sol144_text` / `write_f06_sol144`).** Per subcase:

| Block | Source |
|-------|--------|
| Subcase header (TITLE, SUBTITLE, LABEL per QRG p.679/658/471; SUBCASE, TRIM, MACH, Q; MASSCASE label, mass and CG when a mass case is selected) | the case control and `result.massset_*` |
| GUST LOAD CONDITION — only for a `GUSTLF` subcase | `result.gust_echo` |
| TRIM VARIABLES — MSC's columns (AAUG 2023.1 PDF p.235; #90): ID, LABEL, TYPE (RIGID BODY / CONTROL SURFACE), TRIM STATUS (FIXED / FREE), VALUE OF UX and units, with MSC's INTERCEPT row. URDD units are the deck's (sbeam has no AUNITS) | `result.trim_vars` + the TRIM card |
| INJECTED OPERATING POINT (CPINJ) / INJECTED AERO LOADS (LOADINJ) — only when present | the CPINJ and LOADINJ cards |
| STABILITY DERIVATIVES — MSC's layout (AAUG 2023.1 PDF p.233; #90): per trim variable, six rows CX CY CZ CMX CMY CMZ, columns RIGID (MSC's RIGID UNSPLINED; there is no SPLINED column), ELASTIC RESTRAINED, ELASTIC UNRESTRAINED. The unrestrained values are the SUPORT reactions (AAUG eq. 2-122), so a component with no SUPORT DOF is 0; URDD variables print N/A there. Until #90 the elastic columns carried CZ/CMY only and the roll/yaw moments sat in a separate LATERAL/DIRECTIONAL block | `result.rigid_derivs`, `result.restrained_derivs`, `result.unrestrained_derivs`. The block opens by stating the frame: coefficients are in **basic axes**, and MSC's "TRANSFORMATION FROM BASIC TO REFERENCE COORDINATES" (`[T]` and offset) is printed so a comparison can convert, `{C}REF = [T]{C}BAS` (#82; MSC prints the RCSID frame, AAUG 2023.1 PDF p.233). URDD rows are per unit of the URDD trim variable, an RCSID component |
| HINGE MOMENT DERIVATIVES (RIGID and RESTRAINED columns per AESURF) | `result.hinge_moments[surf][label]` (rigid) and `result.hinge_moments_restrained[surf][label]` (elastic restrained), both × q. Dimensional: q × MSC's coefficient for CREFC = CREFS = 1 (AAUG p.234) |
| CONTROL SURFACE POSITION AND HINGE MOMENT (trimmed) | `result.trim_vars[surf]` and `q × result.hinge_moments[surf]['total']`, the hinge moment of the elastic trim loads. Until #82 this was a "TOTAL (TRIM)" row under the rigid derivatives (AAUG p.235) |
| AERODYNAMIC TOTALS (CZ body / CL wind / CMY) | `result.total_cl` (body CZ), `result.total_cl_wind` (wind CL = CZ·cosα − CX·sinα at trim α), `result.total_cm` |
| APPLIED STRUCTURAL LOAD — only when the TRIM subcase carries a `LOAD` | the subcase LOAD set |
| AERODYNAMIC DIVERGENCE (`q_div`, `q/q_div`) | `result.q_div` (restrained l-set; see below) |
| MONITOR POINT INTEGRATED LOADS / SECTION CUT RUNNING LOADS — when MONPNT1 / MONSECT are defined. A structural monitor prints its TOTAL with the AERO, INERTIA (RIGID), APPLIED and REACTION rows under it, as the transient blocks do (#90); MSC's RIGID AIR / ELASTIC columns are #103 | `result.monitor_loads`, `result.section_loads` |
| DISPLACEMENT / BAR FORCES / BAR STRESSES / ROD FORCES / ROD STRESSES | shared helpers, reused from the SOL 101 writer |
| AERODYNAMIC BOX PRESSURES AND FORCES | `result.box_cp`, `result.box_forces`, keyed by `result.box_ids` — **only when the subcase requests `AEROF` or `APRES`**. `BOX ID` is the NASTRAN box ID (1000, 1001 …), as in MSC's force listing (AAUG p.237); until #82 it was a running index. `DELTA-CP` is along MSC's element normal, `result.box_msc_sign · result.box_cp` (#84; CAERO1 Figure 9-5): a port wing or fin drawn root to tip prints the opposite sign to `result.box_cp`, which stays along sbeam's +z/+y normal. FX/FY/FZ are basic and unaffected |

**Divergence diagnostic.** `sol144_diverg.divergence_dynamic_pressure(K_ll, Q_ll)` returns the
single critical divergence dynamic pressure — the reciprocal of the largest positive-real
eigenvalue of `K_ll⁻¹ Q_ll` on the **restrained l-set** (the free-flight SUPORT `K_aa` is
singular, so the full a-set is not used). `None` when the model does not diverge. It is
emitted in every trim subcase's `AERODYNAMIC DIVERGENCE` block.

**Divergence sweep (`DIVERG` card, Step 55).** A SOL 144 subcase with `DIVERG = sid`
runs `sol144.run_sol144_diverg`, which solves the same restrained-l-set eigenproblem
`K_ll φ = q·Q_ll φ` but returns the lowest `NROOT` positive divergence pressures and
their **mode shapes** at each Mach on the card:

- `_divergence_roots(K_ll, Q_ll, nroots)` solves `(K_ll⁻¹ Q_ll) x = (1/q) x` (dense
  generalised solve, mirroring `sol103._solve_modes_dense`), keeps only **real, strictly
  positive** `1/q` (selection rule for the unsymmetric `Q_ll`; spurious negative/complex
  roots are discarded), and sorts ascending in `q`. Its lowest root reproduces
  `divergence_dynamic_pressure` exactly.
- Each l-set eigenvector is scattered to the a-set (SUPORT DOFs zero) and expanded to the
  g-set via the RBE3/RBAR `T` matrix (`_expand_to_g`), then max-abs normalised for output.
- Dynamic pressures only, as MSC prints (QRG 2024.1 p.1603 remark 2). The card has no
  density (#73: field 4 is the first Mach); the speed `V = √(2·q_div/ρ)` and the
  Mach-matched divergence point are worked out from the q's — theory §5.5.1. The viewer's
  roots table does the first at a density the user enters.
- The sweep depends only on `K_aa`/`Q_aa`, so a DIVERG subcase needs no TRIM card; a
  subcase carrying both runs the trim and the sweep. Output: `Sol144DivergResult`
  (`mach_results → DivergMachResult → DivergRoot`), rendered by
  `f06_writer.build_f06_sol144_diverg_text` as a per-Mach `AERODYNAMIC DIVERGENCE` table
  (root no., `Q-DIV`) plus a divergence mode-shape block per root.

**Flight-load export (`results/load_export.py`).** `write_aero_load_cards` writes
`<stem>.aero_loads.bdf` — comma free-field `FORCE`/`MOMENT` cards (unit scale factor;
direction components carry the physical load) from `result.grid_loads` (`g_load^T·q·f_box`),
one card block per subcase with `SID = subcase_id`. By spline force/moment conservation the
set sums to the trimmed lift/moment.

**Field format (DEF-M6).** Every real in an exported card is written by
`parser/bdf_field.fmt_real8`, which fits it into the NASTRAN **8-character** data field.
Free field does not exempt a card from that width — a strict reader truncates each
comma-delimited field to its first 8 characters, which would turn `4.715932E+03` into
`4.715932`. `fmt_real8` builds both a fixed-point spelling (`4715.932`) and a NASTRAN
implicit-exponent spelling (`4.716+3`) and keeps whichever reproduces the value more
closely; `bdf_field.parse_real` is the matching read side, which `bulk_fields.to_float`
delegates to so the two cannot drift. Non-finite values raise rather than being written.
Precision is therefore bounded by the field width: 6-7 significant figures across the
physical load range, fewer for very large or very small magnitudes, and one fewer for a
negative value (the sign costs a character). This applies to every load-card export below,
since they share `emit_force_moment_cards`.

**Balanced maneuver loads & inertia relief (Step 53).** Each balanced maneuver is a `TRIM`
subcase with prescribed `AESTAT` accelerations/rates — a load factor maps to `URDD3 = −n_z·g`
(`sbeam/model/maneuver_presets.load_factor_to_urdd3`; gravity folded into the load factor,
NASTRAN convention). After the trim solve the inertial g-set load `M_ax·a` (final trim URDD,
prescribed + solved-free) is recovered as `result.inertial_loads` and added to the aero load
and to the subcase's applied `LOAD` set (`result.applied_loads`, #6; None without a `LOAD`) to
give `result.net_loads` — the net deliverable for stress and the non-zero inertia / applied
columns for MONPNT3. `write_maneuver_load_cards` writes these as `<stem>.maneuver_loads.bdf`
(the header names the `LOAD` set when one was applied). Every load-BDF
block carries a fixed four-line comment header ending `$ MASSCASE=<sid> (<label>)` —
`$ MASSCASE=0 (BASELINE)` when the subcase selects no mass case (#31; `10_export_schemas.md` §4).
`result.maneuver_closure` is the body-frame 6-resultant of the net load (aero + inertial +
applied); for a free aircraft (SUPORT, no SPC) it must balance to ≈ 0 (a non-zero residual
warns — gravity/mass-model guard, KC9), and in an SPC'd direction it equals minus the
reaction. Recipes: symmetric pull-up/push-over (prescribe `URDD3`, `PITCH`, `URDD5 = 0`; ANGLEA and the
elevator free; a steady pull-up carries `PITCH = (n − 1)·g·c_ref/(2V²)`, not 0 — see the
flagship `TRIM 2`; ZAERO gives the same value for its `QRATE`, ZAERO 9.2 User's Manual,
TRIMVAR, PDF p.512; `sbeam_tools.cases.maneuver.steady_pull_up_pitch_rate` computes it and
the viewer's pull-up preset writes it, #127), gated by **V-C5** (`tests/aero/test_maneuver_loads.py`); steady roll and
steady sideslip as in "Lateral trim cases" below, gated by **V-LAT2**
(`tests/aero/test_lateral_cases.py`); thrust and engine torque as applied `LOAD` sets as in
"Applied structural load in a trim" below, gated by **V-THR** (`tests/aero/test_thrust_trim.py`).

**Transient maneuver loads — Phase G0 increment 1 (DLM-free quasi-steady).** A SOL 144 subcase that
carries an `MANVR = sid` request runs a transient maneuver solve instead of the static trim:
`solver/maneuver_modal.py` when the MANVR card's NMODES/METHOD/ZETA select the modal solver —
since Step 63 the **free-flight** solver (see the Steps 62–63 section below) — otherwise the
direct l-set solver `solver/maneuver_qs.py`
described here (kept permanently as the prescribed-rigid reference). The direct solver
time-integrates the elastic response to a prescribed (open-loop) pilot-command history, starting
from a Step 53 balanced trim as the initial condition, and recovers the net (aero + inertial)
maneuver load at each output time. When called without an `AeroCache`, `run_maneuver_qs` seeds
one **before** the IC trim and passes it in (DEF-R6, 2026-08-02): the trim populates the cache
at the flight Mach, so the solver's own `aero_cache.get(ic.mach)` is a cache hit — previously
the Mach-correct AIC was built twice.

- **Cards (sbeam's `MANVR` family, `sbeam/model/maneuver.py`; formerly ZAERO's names, #87):** `MANVR` is the driver and
  references `MANTRIM` (the initial-condition `TRIM` sid), `MANTIME` (`t0/tend/dt/tout`), `MANCMD`
  (one or more `(label, TABLED1)` command pairs — any AESTAT/AESURF label; uncommanded labels hold
  their trim value), and `MANPRNT` (ASCII output request). `TABLED1` is the general tabular
  time→value function (linear interpolation; **linear extrapolation beyond the table from its
  end points**, MSC QRG 2024.1 PDF p.2897 remark 6, #70 — end a table with two points of equal y
  to hold a command; the solvers warn when a table is extrapolated at a non-zero slope inside the
  run window).
- **Method:** like the trim, the SUPORT r-set is held at the mean axis (`u_r = 0`) and the elastic
  l-set is integrated with Newmark-β (β=¼, γ=½):
  `M_ll ü + C_ll u̇ + (K_ll − q·Q_ll) u = f_aero_l + q·Q_ax_l·δ(t) + M_ax_l·a(t)`. The steady VLM is
  re-evaluated at the instantaneous deformation and trim-variable state each step (Level-1
  quasi-steady, `Ω×r` rate columns); no DLM, no apparent mass, no lag. Holding the command at the
  trim value reproduces the Step 53 balanced load to machine precision (the l-set is integrated
  directly, so this identity is exact). The initial acceleration is taken as zero (the run starts at
  static equilibrium), so a singular lumped `M_ll` is tolerated.
- **Convention (increment 1):** open-loop *prescribed-kinematics* — every trim variable is prescribed
  (commanded or held). The net load closes to ≈ 0 when the commanded histories form a consistent
  (trimmed) set; the per-step closure residual otherwise equals the instantaneous rigid-body net
  force. The free-flight self-balancing counterpart is the Step 63 modal solver (below);
  unsteady corrections and a closed-loop control layer remain Phase G0 follow-ons (G0-d/G0-e).
  The NMODES/METHOD/ZETA trio routes the subcase to the modal solver instead (the increment-1
  "parsed-and-ignored" warning is retired — this solver only ever sees all-zeros cards).
  Prescribed-rigid studies (e.g. commanding ANGLEA directly) must use this solver; the modal
  solver rejects rigid-state commands.
- **Net load (#3):** `ManeuverStep.net_loads` is the **full applied load** at the sample —
  `F_aero − M·ü_rigid − M·ü_elastic − C·u̇` — so a stress model applying the exported cards
  statically to the same structure recovers the sample's internal loads (gate **G1** below).
  `inertial_loads` is the rigid term alone; the elastic and damping terms are also carried
  separately (`elastic_inertial_loads`, `damping_loads`) because the section cuts report them
  as their own columns. `closure` is the resultant of the full load: under free flight the
  transient terms have zero resultant (mean-axis orthogonality) so it is unchanged; under
  the direct solver it is what the SUPORT reacts.
- **Critical sample (DEF-M5):** one severity metric, `results.peak_grid_force` — the maximum over
  grids of the net applied **translational force magnitude** at that grid. It selects the
  critical sample, fills the f06 `PEAK GRID F` and MANPRNT `PEAK_GRID_F` columns, and labels the f06
  header (`PEAK |NET GRID FORCE|`); sample numbering is **1-based** everywhere, including MANPRNT.
  It is deliberately neither the load-closure resultant (`closure`, the aero/inertia balance
  residual — ~0 on a balanced maneuver, so ranking by it ranks numerical noise) nor
  `max|net_loads|` over all six DOFs (which mixes force and moment units). `CLOSURE_F`/`CLOSURE_M`
  remain in the MANPRNT table as the balance diagnostic they are.
- **Output (`results/maneuver_output.py`):** an MANPRNT ASCII time-history table
  (`<stem>.mldprnt.txt`: time, commands, aero `Fz`/`My`, closure norms, peak grid force) and the
  critical-sample net-load `FORCE`/`MOMENT` export (`<stem>.maneuver_qs_loads.bdf`).
  The f06 gains a transient-maneuver block per MANVR subcase
  (`f06_writer.py::build_f06_sol144_maneuver_text`, AC5: run summary, time-history table with
  critical-sample marker, critical-sample closure/displacement/CBAR detail). Header and data cells
  of the time-history table share one column width (`f06_writer._FIELD_W`, DEF-M7). The viewer offers
  the two ASCII/BDF exports as download buttons on the maneuver results view. Sample decks:
  `sample/ha144a/ha144a_fullspan_mloads.bdf` (ELEV ramp pitch-up on the HA144A full-span model) and
  `sample/cessna210_flagship/cessna210_flagship_mloads.bdf` (Step 65 — the same maneuver on the corrected,
  splined, monitored realistic-airplane flagship).
- **Gates (`tests/aero/test_maneuver_cards.py`, `tests/aero/test_maneuver_qs.py`):** card round-trip +
  validation; G0→Step 53 machine-precision identity; quasi-static settling to the new balanced trim
  (closure → 0, lift = `n_z·W`); per-step closure bounded; MANPRNT + critical-load export round-trips.
- **Validity:** low reduced frequency `k = ω·c_ref/2V ≲ 0.05–0.1` (slow maneuvers); higher-rate inputs
  need the Phase G0 unsteady corrections or the Phase D DLM.

### Free-free maneuver modal basis (Step 61)

The basis layer of the Steps 61–63 modal architecture (`sbeam/solver/modal_basis.py`). It builds,
once per job, the free-free basis `Φ = [Φ_r | Φ_e]` and every h-set operator that depends only on
geometry, Mach and the baseline mass case. The free-flight modal transient solver (next section)
consumes the basis and, since Step 63, the h-set GAF operators (`Q_hh`/`Q_hc`/`B_hh`).

- **Deck input:** `MANVR ... NMODES METHOD ZETA` (fields 7–9) selects the retained *elastic* mode
  count (rigid modes are always all retained), the EIGRL for the basis eigensolve (`0` = internal
  all-modes default), and a uniform elastic modal damping ratio. The `MANTRIM` that seeds the run
  must carry the freestream density `RHO` (field 4) — it is the only source of the true airspeed
  `V = √(2q/ρ)` the rate terms need (a `RHOREF` pseudo-label on TRIM until #87). Example:
  `MANTRIM, 1, 1, 2.3769-3` and `MANVR, 1, 1, 1, 1, 1, 12, 900, 0.02`.
- **What is built:** `build_rigid_modes` (the single owner of the geometric rigid-body basis —
  `25_notes/rbmref_card.md` reuses it), `build_maneuver_basis → ManeuverBasis` (`Φ`, `M_hh`, `K_hh`,
  `M_rr`, elastic frequencies, the rigid→trim-label map, diagnostics), and
  `build_hset_gafs → HsetGafs` (`Q_hh` via `coupling.build_gaf`, `Q_hx`/`Q_hc`, the rigid-rate
  `B_hh`, `f_h0`, `C_hh`). All aerodynamic operators are dynamic-pressure free.
- **Shared assembly:** `assemble_aset_operators` is now the single a-set assembly for both maneuver
  paths (it is what `maneuver_qs.assemble_operators` calls), on top of the Step 59
  `assembly/reduction.reduce_to_aset`.
- **Massless DOFs and directions:** the rotations of a CONM2-only model (about the mass point where
  the CONM2 is offset) are statically condensed out before the eigensolve — exact, since those
  equations carry no mass. Do **not** substitute a
  regularise-and-filter approach: the regularised eigenvectors carry huge amplitudes on the massless
  DOFs and leave the basis non-orthogonal against the true `M_aa` while still reporting unit
  generalized mass. See theory §7.8.
- **Gates (`tests/solver/test_modal_basis.py`):** `ΦᵀM_aaΦ` block diagonal with an identity elastic
  block; `M_rr` = GPWG rigid mass about the SUPORT point; the `M_ax = −M_aa Φ_r` identity;
  `Q_hh`/`K_hh` equal to the shipped static-ROM projections for the same basis; `K_hh` rigid
  rows/columns ≈ 0; the rigid-vector round trip through the RBE3/RBAR transformation; NMODES/METHOD
  truncation; and the `B_hh` rigid-rate columns against their exact rescaling of `Q_hx`
  (plunge `−1/V·ANGLEA`, pitch `c_ref/2V·PITCH`). `build_dj_rigidrate` has its own column-rescale
  gate in `tests/aero/test_integration.py`.
- **One mass model (Q4 / DEF-M3, 2026-07-31):** `M_ax` is *defined* as `−M_gg Φ_r` — the same
  consistent `assemble_global_mass` the elastic equations use, times the geometric rigid vectors
  from `assembly/rigid_body.py`. The `M_ax = −M_aa Φ_r` identity is therefore definitional rather
  than incidental (`red.reduce_rect` is `Tᵀ·` and `T Φ_r_a = Φ_r_g`), and everything
  `assemble_global_mass` knows — CONM2 offset transport, products of inertia, CONM2 `CID`
  rotation, PBAR `nsm`, consistent CBAR mass — reaches the inertia-relief columns. The previous
  hand-rolled lumped model silently dropped all five.

### Free-flight modal transient solver (Steps 62–63)

`solver/maneuver_modal.py::run_maneuver_modal` is, since Step 63, the **self-balancing
free-flight** solver: the rigid modal coordinates `ξ_r` are states of the coupled h-set Newmark
system, so the net (aero + inertial) load closes to ≈ 0 for an arbitrary commanded *control*
history — no per-step trim solve. Step 62 delivered the same module as a prescribed-rigid
solver to de-risk the basis/recovery machinery; that mode no longer exists (the direct solver
covers prescribed-rigid studies). Theory: §7.8 Eq. 40 (the free-flight system) and §7.9 (the
restrained decomposition, reused per-step in recovery) of
`docs/20_theory/01_aeroelastics_theory.md`.

- **Selection (decision D1):** any of the MANVR NMODES/METHOD/ZETA fields nonzero routes the
  subcase here; `METHOD=-1` is the "modal solver, all modes, defaults" sentinel; an all-zeros card
  keeps the direct solver. `Mloads.selects_modal` is the single predicate `main.py` **and the
  viewer** dispatch on (the viewer gained the same dispatch + shared `ManeuverBasisCache` at
  Step 63 — it previously ran every MANVR deck through the direct solver silently).
- **Coupled EOM (perturbation about the IC trim):**
  `M_hh Δξ̈ + (C_s − q·B_hh) Δξ̇ + (K_hh − q·Q_hh) Δξ = q·Q_hc·Δδ_c(t)` — dense n_h, Newmark-β
  (¼, ½), one unsymmetric `K̂` LU (`K̂_rr = a0·M_rr − q(Q_rr + a1·B_rr)`; `M_rr ≻ 0` keeps it
  nonsingular — free flight is simply the unconstrained rigid partition, no Schur, no re-trim).
  The Δ-form keeps gravity and the trim forcing implicit: a zero-command free response stays at
  the trim equilibrium to round-off. `C_s` is built from the case `M_hh` columns
  (`M_hh[:,e]·2ζω`), not `HsetGafs.C_hh`, so the damping force is exact under a MASSCASE.
- **δ bookkeeping:** commanded **AESURF controls are the only inputs** (`MANCMD`); the rigid
  trim labels (ANGLEA/PITCH/URDD…) are **outputs** computed from the rigid states. Commanding a
  rigid-state label under this solver is a hard `ValueError` naming the label — at parse time
  and at solve time. `RHO` on the `MANTRIM` is **mandatory** (the rigid-rate aero `B_hh`
  needs `V = √(2q/ρ)`); missing ⇒ `ValueError` naming the MANTRIM sid.
- **Recovery — the label-fill consistency identity:** per output step the TOTAL δ(t) is
  reconstructed and fed to the unchanged shared `maneuver_qs.recover_step`: attitude labels
  carry the SUPORT-frame attitude `η_r = Δξ_r + (Φ_rr⁻¹Φ_e,r)Δξ_e` (the §7.9 re-split applied
  per step; the displacement output is the complementary deformation `Ψ_e Δξ_e`, elastic-only
  `u_r = 0` — decision D2), rate labels carry the mean-axis `Δξ̇_r` through
  `rigid_state_label_increments` (the same `rigid_rate_scales` factors that built `B_hh` — the
  `D_jx` path then reproduces `q·B_hh Δξ̇` exactly), and URDD labels carry the mean-axis `Δξ̈_r`
  added in the basic frame and rotated back (`urdd_basic_to_rcsid`) — `M_ax = −M_gg Φ_r` being
  definitional, `M_ax·δ_basic` reproduces the rigid inertia exactly, and the elastic inertia
  needs no load-side term (zero rigid-row resultant by mean-axis orthogonality). Closure is
  therefore the discrete Newmark residual (~round-off) at every dt. Mode-acceleration
  `u_l = K_eff_ll⁻¹(F_l − (M Φ_e Δξ̈_e)_l − f_damp,l)`; the t0 sample equals the static trim
  start independently of truncation. `recovery="displacement"` remains a test/reference mode.
- **Fixed-Φ mass cases (D3):** basis built once per job from the **baseline** mass
  (`ManeuverBasisCache`, keyed `spc_sid` + EIGRL sid; `main.py` and the viewer share one across
  subcases — a MASSCASE sweep builds Φ exactly once). A MASSCASE subcase swaps only the mass side
  (`M_hh = ΦᵀM_aa,caseΦ`, `M_ax,case`) and the IC trim. **Case-mean-axis correction (Step 63):**
  before building the h-set operators the elastic columns are re-orthogonalized against `Φ_r`
  under the CASE mass (`Φ_e ← Φ_e − Φ_r·M_rr,case⁻¹(Φ_rᵀM_caseΦ_e)` — a cheap projection, same
  eigensolve, still fixed-Φ) so the closure identity holds exactly off-baseline. **D4:** warn
  when an overlay moves the CG by more than 5 % of `c_ref`.
- **Deck-authoring practice:** MANCMD tables are ABSOLUTE and mass-case-specific — author them
  two-pass (trim first, table = trim value + increment; a table that starts off the trim value
  is a step input at t0). Clamped-linear ramps ring the highest retained modes (risk item 3);
  use densely-sampled smooth (cosine) tables for truncated bases — NMODES and dt convergence are
  only visible on smooth commands. The viewer's Aeroelastic Authoring tab (Step 69 / P12,
  `docs/10_standard/06_viewer.md`) automates both: its two-pass command builder authors
  increments and resolves them to absolute per-mass-case TABLED1s from the solved trim value,
  and its shape generator defaults to densely-sampled cosine ramps.
- **Output:** same f06/MANPRNT/export surface as the direct solver, plus: live ANGLEA/PITCH/URDD
  history columns (they ride the δ fill), the MANPRNT `NZ_REL` column
  (`URDD3_basic(t)/URDD3_basic(t0)` — unit-free load-factor ratio, = n_z in g for a 1g IC,
  decision D3), the f06 `MODAL SOLVER` basis block extended with a
  `FREE FLIGHT: V = …  RIGID STATES = … (OUTPUTS)` line, and per-step
  `ManeuverStep.xi_r/xi_r_dot/xi_r_ddot` (mean-axis rigid states) / `nz_rel`;
  `modal_coords` holds the full Δξ (n_h). Sample deck:
  `sample/ha144a/ha144a_mloads_massset.bdf` — the free-flight elevator maneuver × 3-MASSCASE payload
  sweep (heavier ⇒ lower settled NZ_REL; CG-balanced fuel tanks so the sweep is a pure mass
  effect).
- **Scope limits (documented):** linear inertial-frame rigid coordinates at fixed V — the steady
  pull-up is reachable (`α = θ − ḣ/V` settles); no phugoid/speed DOF, no large attitude;
  determined command sets only (over-determined allocation is G0-e); the lateral
  attitude-to-sideslip map is deliberately unencoded (`_RIGID_LABELS`); elastic-rate aero
  (`ẇ/V` downwash) is zero at Level 1 — the G0-d hook.
- **Gates:** `tests/solver/test_maneuver_freeflight.py` (G0-b physics): zero-command equilibrium
  to round-off; ELEV-ramp closure ≤ 1e−8·scale at every dt + O(dt²) trajectory convergence;
  settled steady state = Step 53 trim with {ELEV, PITCH=settled, URDD5=0} prescribed and
  ANGLEA/URDD3 free ≤ 1e−6, plus the pull-up identity ΔURDD3 = V·Δθ̇; short-period eigenpair vs
  a rigid 2-DOF hand calc from the AE8b unrestrained derivatives (measured ~2e−5, 5 % gate);
  uniform-SCALE mass sweep ⇒ strictly decreasing settled |Δn_z|, one basis build; rigid-label
  and missing-RHO errors; sample-deck end-to-end sweep. `tests/solver/test_maneuver_modal.py`
  (mechanics): free-flight closure on both mass variants; NMODES convergence and
  mode-acceleration ≥ 10× vs mode-displacement against the full-basis free-flight reference;
  hold-at-trim = Step 53; ζ decays the elastic tail (second-difference metric); fixed-Φ MASSCASE
  hold-at-trim/closure exactness and the +10 % fuel truncated approximation gate; cache
  builds-once; equilibrium-start truncation independence; D4 threshold; selection truth table;
  f06 blocks.

---

## Mass cases — MASSCASE payload conditions (Step 60)

ZAERO-style payload sweeps for the static capability: **one deck, N subcases**, each
pairing a `MASSCASE` with its `TRIM` (or Step 53 balanced-maneuver) case. This is the
early-design payload deliverable — different payload conditions analysed without
duplicating the model.

### Card and selection

The `MASSCASE` bulk card (fields and ops in
[`02_card_reference.md`](02_card_reference.md#masscase--payload--mass-case-sbeam-extension-step-60)) names
a mass configuration built from the baseline model mass: `SCALE` multiplies the baseline,
then `ADD` / `REPLACE` / `DELETE` overlay, swap, or drop CONM2 cards. A subcase selects it
with a case-control `MASSCASE = sid` request (like `SPC`/`METHOD`) — deliberately
*not* a TRIM or MANTRIM field, so the static and transient solvers share one mechanism.

### Resolution — `model/mass_overlay.py`

`resolve_mass_case(bulk, massset_sid)` returns a `MassCase`
(`sid`, `label`, `scale`, `conm2s`); `effective_conm2s(...)` is the CONM2-only shorthand.
Baseline members come back already scaled, overlay members at their card values. The
effective set is built by iterating `bulk.conm2s`, so it keeps **deck (card) order** and a
mass case sums its contributions in the same order a hand-edited deck would.

`massset_sid=None` is the baseline configuration: every CONM2 that is not overlay-only,
unscaled. With no MASSCASE cards in the deck that is exactly `bulk.conm2s`, and every
operator below is unchanged from pre-Step-60 behaviour.

### What is rebuilt, and what is not

| Rebuilt per mass case | Shared across the sweep |
|---|---|
| `M_gg` (`assemble_global_mass(bulk, massset_sid)`) | `K_gg` / `K_aa` (stiffness) |
| `M_ax` (`build_inertial_cols(..., M_gg=M_gg)` — `−M_gg Φ_r`, the row above reused) | VLM AIC — `ajj`, `ajj_inv_corr` |
| GPWG mass / CG (`compute_gpwg(bulk, massset_sid)`) | `skj` / `djk` / `wg`, splines `g_disp`/`g_load`/`g_slope` |
| The trim solve and its recovered loads | the whole `AeroCache` |

> **Invariant — no AeroCache invalidation.** The AIC is a function of geometry and Mach
> only. A MASSCASE sweep must never rebuild or invalidate it; `test_sweep_shares_one_aero_model`
> asserts object identity across the three subcases of the sample deck.

`SCALE` applies to the whole baseline mass — CBAR distributed mass (`rho·A + nsm`) and
baseline CONM2 mass *and* inertia tensor — because the 6×6 CONM2 block is linear in
`(m, I)`, so scaling both scales the whole block including offset coupling and
parallel-axis terms. MAT1 `rho` overlays are out of scope for v1.

### Output

`Sol144TrimResult` gains `massset_sid`, `massset_label`, `massset_mass` and `massset_cg`.
When a MASSCASE is selected the f06 subcase header gains a `MASSCASE = / LABEL = / MASS =`
line plus a `CG =` line (omitted entirely for baseline runs, so pre-Step-60 decks produce
byte-identical f06 output). The `*.monitor_loads.csv` gains `massset` and `mass_case`
columns, and both load-card exports stamp the mass case in their comment block. The viewer's
GPWG panel offers a mass-case selector when the deck defines MASSCASE cards, and the
analysis-plan summary names the case per subcase.

### Transient maneuvers

Both maneuver solvers thread `subcase.massset_sid` into their `M_gg`/`M_ax` build **and**
into the initial-condition trim, so an `MANVR` subcase carrying a `MASSCASE` runs the whole
maneuver at that payload condition. The fixed-Φ modal interaction (swap the mass side only,
reuse the basis — with exactness/approximation gates and the D4 CG-shift warning) landed with
Step 62; see the Step 62 section above.

> **The command table is mass-case-specific.** `MANCMD` tables are **absolute**, not
> incremental, so a `TABLED1` authored to start at one case's trimmed control angle is not
> that angle in another case: the trim shifts with the payload, and the run then begins with
> a step input instead of at equilibrium. This is a deck-authoring property, not a solver
> defect — pairing `MASSCASE` with `MANVR` means re-running the trim for that mass case and
> re-baking the table's first point. First covered at Step 65 by
> `tests/aero/test_cessna210_flagship.py::test_t6_mloads_with_massset_is_exact_when_the_table_matches_the_case`,
> which pins down both halves: stale table ⇒ the initial condition is not the trim;
> re-authored table ⇒ the initial condition is reproduced to machine precision.

### Sample deck and gates

`sample/ha144a/ha144a_massset_sweep.bdf` — the full-span HA144A with one TRIM card and three
payload conditions (EMPTY 16000 lb / HALFFUEL 18500 lb / FULLFUEL 21000 lb), exercising all
three ops. Gated by `tests/parser/test_massset.py` (card round-trip, overlay marking, SCALE,
negative cases) and `tests/aero/test_massset_sweep.py`:

- **equivalence** — each MASSCASE case matches a hand-edited deck carrying the same final
  CONM2 set: identical `M_gg`, identical GPWG, identical trim (machine precision);
- **baseline unchanged** — no MASSCASE selected reproduces the pre-Step-60 operators, and the
  EMPTY case reproduces the untouched `ha144a_fullspan_sbeam.bdf` trim exactly;
- **closure** — per-case Step 53 balanced-maneuver closure ≈ 0, and trimmed lift equals the
  case weight;
- **physics** — heavier case ⇒ larger trimmed ANGLEA and a further-aft CG;
- **shared aero** — three subcases, one `AeroModel` (object-identity assert).

---

## Monitor Points — Integrated Section Loads (MON1–MON4)

Static `MONPNT1` / `MONPNT3` integrated section loads are emitted per SOL 144 trim subcase for the
structures/loads handoff. They sum the trimmed aerodynamic and inertial loads over a named
collection of aero boxes (`MONPNT1`) or structural grids (`MONPNT3`) and report the six-component
resultant `[Fx, Fy, Fz, Mx, My, Mz]` about a reference point, in a chosen coordinate frame.

### Cards

```
$ Named collection: AELIST (box IDs) or SET1 (grid IDs)
AECOMP,  NAME, LISTTYPE, LISTID1, LISTID2, ...        $ LISTTYPE = AELIST | SET1
$ Monitor point, MSC's two-line MONPNT1 (QRG 2024.1 PDF p.2303; #86); line 1 in small field
MONPNT1 NAME    LABEL (fields 3-9)
+, AXES, COMP, CP, X, Y, Z                             $ CD blank (= CP)
```

- `COMP` is an `AECOMP` name. An `AELIST`-type AECOMP makes an **aerodynamic** monitor
  (aero-only); a `SET1`-type makes a **structural** one (aero + inertia + applied + reaction)
  — MSC's rule (QRG p.2303 remark 2). In this guide and in the output, `MONPNT1` names the
  aerodynamic integrator and `MONPNT3` the structural one, as they were named before #86,
  when the structural kind was an sbeam card of its own; MSC's `MONPNT3` (a grid point
  force cut) is refused (#103).
- `CP` is the CORD2R (or 0/basic) frame the loads are reported in; `X,Y,Z` is the reference point in
  that frame. The reference is resolved to basic CID 0 for the moment summation, then the resultant
  is rotated into `CP`.
- `AXES` is carried through to the output for annotation (no component masking is applied in Phase 1).

### Integration semantics (`sbeam/results/monitor_points.py`)

- **`MONPNT1` (aero-only):** `F = Σ_k box_forces[k]`, `M = Σ_k (force_point[k] − ref) × box_forces[k]`
  over the AELIST boxes (NASTRAN box ID → global box index via the shared,
  collision-checked `panel.build_box_id_map`, reached as `aero.require_box_id_to_k()`).
  `box_forces` is the trimmed per-box physical force already on `Sol144TrimResult`.
- **`MONPNT3` (aero + inertia + applied + reaction):** per SET1 grid, sum the 6-DOF block from
  `grid_loads` (aero, splined to grids — inherits RBE3/RBAR pass-through), `inertial_loads`
  (inertia; zero for a plain trim, non-zero for a balanced maneuver / 1g gravity trim), the
  subcase's applied `LOAD` set (`applied_loads`, #6; its own `applied` column, None without a
  `LOAD`), and the recovered SPC/SUPORT reaction (only for constrained grids inside the
  collection; balances the net aero + inertial + applied load via `sol101.recover_reactions`,
  R = K·u − f). Forces add directly; moments add `m_grid + (r_grid − ref) × f_grid`.
- **Parity:** a single `SYMXZ` factor (from the post-mirror `AEROS`) scales every component — 1.0 for
  the normal full-span pipeline (mirror zeros SYMXZ), 2.0 with a `*WHOLE-AIRPLANE*` annotation if a
  half model is fed directly. The full 3-component force is carried (no Fz-only projection), so
  dihedral `Fy`/`Fz` splits survive.

- **Mass-coverage warning (DEF-M10).** A `MONPNT3` whose SET1 misses a mass-bearing grid reports a
  spurious force imbalance on a balanced trim — the shipped HA144A deck omitted one 93.236-slug
  grid (18.75 % of the model) and showed ~+3000 lb of phantom lift. A section cut legitimately
  covers only part of the model, so the check qualifies on **aero** scope first: only a monitor
  whose z-force matches the model total (within 1 %) is treated as whole-aircraft, and only then is
  its grid set compared against the CONM2-bearing grids. Wing-root and per-wing cuts therefore never
  trigger it. Masses come from the **active MASSCASE case** (`mass_overlay.effective_conm2s`), not
  from every `CONM2` card, so mutually exclusive overlays are not double-counted. The warning names
  the omitted grids, their mass and the omitted fraction.

  A whole-aircraft `MONPNT3` should list every grid that carries mass, not only the grids a spline
  transfers force to — these differ whenever a mass sits on a structural grid outside the spline
  target set.

The results are attached as `Sol144TrimResult.monitor_loads = {name: MonitorLoad}`, where
`MonitorLoad` carries `totals` plus the per-contribution `aero` / `inertia` / `reaction` 6-vectors
(and `applied` when the subcase selected a `LOAD`, #6).
The integrator is split into a state-free `MonitorPlan` (`prepare_monitor_points`, once per
run) and `evaluate_monitor_point` (per load state); `compute_monitor_loads` is the two in
sequence. On a transient (`MANVR`) subcase the same monitors are taken at **every output
sample** and carry two further columns — see *Monitor points on transient maneuvers (#2)*
under Step 68.

### Output (MON4)

- **f06 block** `MONITOR POINT INTEGRATED LOADS` (`results/f06_writer.py`): one metadata row
  (name, label, type, axes, cid, reference) + the six totals per monitor per subcase, annotated
  `*WHOLE-AIRPLANE*` when parity ≠ 1.
- **CSV** `<stem>.monitor_loads.csv` (`results/load_export.py`, written by `main.py`): one row per
  monitor per subcase — identity block `case, massset, mass_case`, then name/type/label/frame,
  the six totals and the `Fz_aero` / `Fz_inertia` / `Fz_react` / `Fz_applied` diagnostic
  breakdown (the fastest way to debug a wrong sum; `Fz_applied` is `0.0` without a `LOAD`).
  The f06 source line reads `+ APPLIED` only when the subcase selected a `LOAD`. Exact header,
  types and ordering: `10_export_schemas.md` §3.1.
- **HDF5** hierarchical export is a deferred follow-on (f06 + CSV shipped).

### Validation

`tests/aero/test_monitor_ha144a.py` (V-MON1) gates the chain on the full-span HA144A deck: the
whole-aircraft `MONPNT1` aero resultant equals the whole-aircraft `MONPNT3` aero resultant by spline
conservation (force to machine precision, moment to ~1e-6 relative — the spline rotational-row
numerics), and the whole-aircraft `MONPNT3` aero Fz equals the trimmed 1g weight (~16000 lb) within
1%. **Note:** the exact `MONPNT1`==`MONPNT3` equality holds only over a collection whose grids
receive load *exclusively* from those boxes; a shared centreline root grid (right/left wing + canard)
makes per-surface equality approximate, hence the whole-aircraft gate.

> **An `AELIST` does not follow the mesh.** A `MONPNT1` collection is a literal list of box
> IDs, so boxes added to the model later are simply not in it and the monitor goes on
> returning a confident, slightly wrong number — no warning. The flagship shows this
> deliberately: with body panels active, the bulk's 324-box `AELIST 1400` returns
> 1.0404e4 N where the weight is 1.0605e4 N, short by exactly the 200.5 N injected body
> resultant, while the overlay's 372-box `AELIST 1401` returns n·W. Whenever a deck gains
> `CAERO1`s, every `AELIST` that is meant to say "the whole airplane" has to be extended.
> The `SET1` side of this is the same trap in `MONPNT3` form (DEF-M10). Gated by
> `tests/aero/test_cessna210_flagship_body.py` (B7).

---

## Section-Cut Running Loads (Monitor Phase 2 — `MONSECT`)

Phase 1 gives **one** resultant per named collection. The artefact a stress group
actually sizes a surface from is the **running-load table**: at each of N stations along
the span, the shear, bending moment and torque carried across a cut plane, for every
trim condition and every mass case. `MONSECT` produces it.

The physics is free-body equilibrium — the load carried across a cut is the resultant of
everything on one side of it — which is exactly the `MONPNT3` integrand with the
collection filtered by a plane test and the moment reference moved onto the plane. So
`sbeam/results/section_cuts.py` is a station sweep around the Phase 1 sum: no new solve,
no re-splining, no re-reduction. It consumes the `box_forces` / `grid_loads` /
`inertial_loads` / recovered-reaction arrays `run_sol144_trim` has already built.

![Section-cut geometry and component labelling](../20_theory/figures/section_cut.svg)

### Card

```
$ Collection: SET1 grids (aero+inertia+reaction) or AELIST boxes (aero only)
AECOMP,  RWINGEA, SET1, 1300
$ Cut definition; continuations carry the stations
MONSECT, SECRW, RIGHT WING LOADS, RWINGEA, 991, 2, POS
+, 0.30, 1.50, 4.20, 6.50
+, NORMAL, 0.26, 1.0, 0.0            $ optional: tilt the cut plane
```

Full field table in `docs/10_standard/02_card_reference.md`. The essentials:

- `CID` + `AXIS` define the station axis. **`AXIS` defaults to 2 (CID y)** — sbeam's
  `SPLINE2` convention — so a cut can reuse the surface's spline CORD2R verbatim, as
  both shipped samples do (HA144A CID 2, flagship CID 991).
- `SIDE` (`POS` default) picks which side of each plane is integrated.
- Stations must be **strictly increasing**; every downstream consumer assumes a monotone
  table.

### Integration semantics (`sbeam/results/section_cuts.py`)

With `(P, R) = get_transform(CID)`, `â` the `AXIS` column of `R` and `n̂` the cut normal
(`â` unless overridden), a member at basic position `r` has **station coordinate**
`s_m = (r − P)·n̂`. For `SIDE = POS` it enters station `s` when `s_m > s + TOL`.

The **reference point** is the plane's intercept with the reference line:

```
r_ref(s) = P + (s / (â·n̂))·â          →   P + s·â  with the default normal
```

When `CID` is the surface's spline CID that line *is* the elastic axis, so the reported
moments are EA-referenced — and it stays correct on a swept surface, because the
stations and the reference line share the axis.

The sum is then Phase 1's, per station:

- **`SET1` collection** — over the outboard grids, `F += f_g`,
  `M += m_g + (r_g − r_ref) × f_g`, applied separately to `grid_loads` (aero),
  `inertial_loads` (inertia) and the recovered SPC/SUPORT reaction. All three are
  reported, plus `totals = aero + inertia + reaction`.
- **`AELIST` collection** — over the outboard boxes, `F += box_forces[k]`,
  `M += (force_point[k] − r_ref) × box_forces[k]`. Inertia and reaction are zero.

Results are rotated into the `CID` frame and attached as
`Sol144TrimResult.section_loads = {name: SectionCutResult}`, each carrying a
`stations: list[SectionCutStation]` with the contribution split and the per-unit-span
differences `d_ds` to the previous station.

### Component labelling

Only two of the six components carry a **role** name: the force along the station axis
(`N`) and the moment about it (`Mt`). The other four keep the name of the CID axis they
act along or about, so nothing is silently renamed by the choice of axis:

| `AXIS` | Labelled order | Raw CID components |
|--------|----------------|--------------------|
| 1 (x)  | `N, Vy, Vz, Mt, My, Mz` | `Fx, Fy, Fz, Mx, My, Mz` |
| **2 (y, default)** | `N, Vx, Vz, Mt, Mx, Mz` | `Fy, Fx, Fz, My, Mx, Mz` |
| 3 (z)  | `N, Vx, Vy, Mt, Mx, My` | `Fz, Fx, Fy, Mz, Mx, My` |

For a spanwise wing cut (`AXIS = 2`) that makes `Vz` the vertical shear and `Mx` the
wing bending moment — the quantities a loads engineer means by those names. The f06
header prints the mapping actually in use, and the CSV writes both the labelled and the
raw components, so no consumer has to reconstruct it.

### Conventions that must be deliberate

1. **On-plane members count as inboard** — the test is strictly `s_m > s + TOL`. A grid
   load is a point load, so a cut *at* a node must exclude it for the outboard free
   body's resultant to equal the beam internal force there; that identity is what
   V-SEC2 gates. Any member within `TOL` of a plane raises a `UserWarning` naming it and
   the station, because that is exactly where the table steps and where the convention
   and a user's expectation can differ.
2. **No symmetry parity, ever.** `monitor_points._apply_symmetry` doubles the symmetric
   components of an `AEROS SYMXZ ≠ 0` half model to report the whole airplane. None of
   that applies to a section cut: a wing cut is *already* the physical per-side load, its
   reference is deliberately off-centreline, and the antisymmetric cancellation is
   meaningless there. `parity` is fixed at 1.0 and the output is annotated
   `HALF-MODEL (LOADS PER SIDE)` instead. The new module deliberately does not import the
   Phase 1 parity helper.
3. **An empty outboard set is a zero row, not an error.** A station outboard of every
   member is a legitimate closure check — it must return exactly zero.
4. **Mass cases come for free.** The inertia column is built from `inertial_loads`, which
   already reflects the active `MASSCASE` (Step 60), so a payload sweep produces a table
   per mass case with no extra cards.

> **A `SET1` does not follow the mesh either.** `MONSECT` recomputes *membership* from
> the current model, so a station table can never go stale the way a hand-built
> per-station collection would — but the `AECOMP` it cuts is still a literal list. A
> `MONSECT` over a `SET1` that has not kept up with the model is as wrong as a stale
> `AELIST`, and harder to notice because the table still looks plausible. Same trap as
> the `MONPNT1` box-list note above, in `MONPNT3` form (DEF-M10).

### Output

- **f06 block** `SECTION CUT RUNNING LOADS` (`results/f06_writer.py:_section_cut_block`):
  per cut, a header with the collection, frame, axis, side and source
  (`AERO ONLY` / `AERO + INERTIA + REACTION`, `+ APPLIED` when the subcase selected a
  `LOAD`, #6), the explicit component legend, then one row per station with the reference
  point and the six labelled components.
- **CSV** `<stem>.section_loads.csv` (`results/load_export.py:write_section_loads_csv`,
  written by `main.py`): one row per cut per station per subcase. Carries the mass-case
  columns, the labelled components *and* their names (`comp_1..comp_6`), the raw
  `Fx..Mz`, the aero / inertia / reaction / applied split (`c*_applied` is `0.0` without a
  `LOAD`), `n_members`, and the `d*_ds` running-load differences. The contribution split is the section-cut analogue of the monitor CSV's
  `Fz_*` diagnostic — the fastest way to find a wrong sum. Exact header:
  `10_export_schemas.md` §3.2.
- **Viewer**: a "Section-cut running loads" panel per cut — the station table plus a
  spanwise chart with selectable components and contribution (total / aero / inertia /
  reaction, plus applied when the subcase selected a `LOAD`).

### Validation

| ID | Gate | Where |
|----|------|-------|
| V-SEC1 | Tip point load: `Vz = P`, `Mx = P(L−s)` in closed form, machine precision | `tests/results/test_section_cuts.py` |
| V-SEC2 | **Free-body equilibrium** — outboard resultant == CBAR internal force from `K·u`, ~1e-8 rel | `tests/aero/test_section_cuts_sol144.py` |
| V-SEC3 | Cut inboard of everything == whole-aircraft `MONPNT3` (transferred to the cut reference) | `tests/aero/test_section_cuts_sol144.py` |
| V-SEC4 | Station outboard of every member returns exact zero | both |
| V-SEC5 | Whole-model net (aero+inertia+reaction) ≈ 0, reproducing the maneuver closure | `tests/aero/test_section_cuts_sol144.py` |
| V-SEC6 | **Wing-fuel bending relief** across three `MASSCASE` cases | `tests/aero/test_section_cuts_massset.py` |
| V-SEC7 | `AELIST` cut == `SET1` cut aero over a whole collection (spline conservation) | `tests/aero/test_section_cuts_sol144.py` |
| V-SEC8 | `NORMAL` override reassigns members by geometry; reference stays on the EA and on the plane | `tests/results/test_section_cuts.py` |
| V-SEC9 | Half model is annotated, never doubled | `tests/results/test_section_cuts.py` |
| V-SEC10 | On-plane grid warns and counts inboard | `tests/results/test_section_cuts.py` |
| P-SEC1–11 | Parser rejections (non-monotone stations, bad AXIS/SIDE, unknown COMP/CID, degenerate NORMAL, name collision) | `tests/parser/test_monsect.py` |

**V-SEC2 is the load-bearing gate.** It ties the cut to a quantity computed by an
entirely different route — element stiffness times displacement — so it pins the plane
test, the reference point, the moment transfer and the on-plane convention at once. On
the HA144A deck, stations 8 and 10 (CID 2, along the swept EA) cross only `CBAR 120`,
and the outboard resultant matches its end-B internal force to machine precision.

**V-SEC6 is the one a loads engineer will recognise.** On the flagship's three payload
cases the aero root bending rises steeply with weight (9.0 → 11.1 → 14.5 kN·m), the
wing-fuel inertia relief grows against it (−2.4 → −4.4 → −6.4 kN·m), and the *net* root
bending therefore rises far more slowly (6.7 → 6.7 → 8.0 kN·m). A cut that ignored the
mass case, or got the inertia sign wrong, could not reproduce that.

> **A station-by-station `AELIST` cut is not a `SET1` cut's aero column.** The two agree
> over a whole collection (V-SEC7, spline conservation) but not per station: near a cut
> plane, a box and the grids its load splines to can fall on opposite sides. Use the
> `SET1` cut's `*_aero` split for the airload carried across a *structural* station, and
> an `AELIST` cut for the airload distribution in its own right.

## Section Cuts on Transient Maneuvers (Step 68)

A deck carrying `MONSECT` cards and an `MANVR` subcase produces the running-load table at
**every output sample**, on both transient solvers. No new card and no new field: the
presence of the cards is the request, exactly as for a static trim.

### The extra load column, and why it is not optional

A static trim's free body is `aero + inertia + reaction`. A transient sample's is not.
The structure is accelerating elastically, so the free body outboard of the plane carries
its own d'Alembert load:

```
totals(t) = aero(t) + inertia_rigid(t) + inertia_elastic(t) + damping(t) + reaction(t)

inertia_elastic(t) = −M_gg · ü_g,elastic(t)      the elastic d'Alembert load
damping(t)         = −M_gg · w_g(t)              modal (ζ) or Rayleigh (α) damping force
```

`ManeuverStep.inertial_loads` is `M_ax_g·δ_basic` — the **rigid-body** term only. The
elastic term is recovered separately (`ManeuverStep.elastic_inertial_loads`) and reported
as its own cut column rather than folded into `inertia`, so a static table keeps exactly
the three-column split it was verified against. Both transient terms **are** in
`ManeuverStep.net_loads` (#3, 2026-09-05), so the cut `totals` and the exported cards for
the same sample are the same load.

> **Why no existing diagnostic caught this.** Every global check sbeam had is blind to the
> elastic term: mean-axis orthogonality makes the rigid-row resultant of `M·Φ_e ξ̈_e`
> **exactly zero**, so the Step 63 free-flight closure is ≈ 0 whether or not the term is
> present. A section cut is a *local* resultant and carries it in full. On the HA144A
> elevator-step deck the worst sample's wing cut was out by **1.21 %** without it and by
> **3.7e-11** with it, measured against `CBAR 120`'s internal force. A quantity that
> cancels globally and does not cancel locally needs a local gate — which is V-TSEC3.

The columns are formed once, in `maneuver_qs.recover_step`, and both solvers feed it the
acceleration field: Newmark's `a_l` for the direct l-set solver, `Φ_e ξ̈_e` for the modal
one. In `maneuver_modal` they are built **outside** the recovery-mode branch, so the
`displacement` recovery cannot silently report cuts without elastic inertia.

### Critical sample vs driving sample

Two "worsts" coexist and are labelled differently everywhere they appear:

| | Meaning | Scope |
|---|---|---|
| **Critical sample** | `result.crit_index`, selected by `peak_grid_force` (DEF-M5) | one per subcase; selects the f06 detail table and the exported load cards |
| **Driving sample** | the sample at which *this* station's *this* component peaks | per station, per component, from the envelope |

They routinely differ — on the shipped `ha144a_fullspan_mloads` run the wing station's
driving sample is 5 (t = 0.4) while the critical sample is 11. The f06 envelope header
says so explicitly. The critical-sample metric is **not** redefined to be
section-cut-based; DEF-M5's one-metric-one-numbering ruling stands.

### Envelope

`results/section_envelope.py` reduces the run's samples to, per cut / station / labelled
component, the max and min with the sample and time that drove each, plus `absmax` (the
sizing number). The reduction is **within one subcase**; enveloping across subcases and
mass cases is a groupby over the CSV, whose `case`/`massset` columns exist for exactly
that. Ties resolve to the earliest sample.

### Output

- **f06**: `SECTION CUT RUNNING LOADS ( SAMPLE n, T = … )` at the critical sample, with the
  `SOURCE:` line naming the transient columns
  (`AERO + INERTIA + REACTION + ELASTIC INERTIA + DAMPING`), followed by a
  `SECTION CUT ENVELOPE` block. The full per-sample history is deliberately **not** in the
  f06 — samples × stations × cuts would swamp it.
- **CSV** `<stem>.maneuver_section_loads.csv`: one row per cut per station per sample. The
  static `section_loads.csv` schema verbatim, with `mloads` / `mass_case` / `sample` (1-based) /
  `time` / `critical` inserted up front and `c*_elastic` / `c*_damping` appended. A tool that
  reads the static file reads this one; a pivot on station × time is the running-load history.
- **CSV** `<stem>.maneuver_section_envelope.csv`: the envelope, with `max_sample` /
  `min_sample` / `critical_sample` side by side. Exact headers: `10_export_schemas.md` §3.3, §3.6.
- **Viewer**: the station table at the sample the existing slider selects, a
  cut × station × component time-history chart marking both the critical and the driving
  sample, the envelope table, and both CSVs as downloads.

### Validation

| ID | Gate | Where |
|----|------|-------|
| V-TSEC1 | **Anchor** — commands held at trim: every sample's cut == the static Step 53 table, both solvers | `tests/aero/test_section_cuts_transient.py` |
| V-TSEC3 | **Load-bearing** — on a dynamic sample the cut == `CBAR 120`'s internal force (~1e-8 rel), plus a companion asserting it *fails* without the elastic column | same |
| V-TSEC4 | Station outboard of everything is exactly zero, including the new columns | same |
| V-TSEC5 | A cut over the **entire** model closes to 1e-8·lift at every sample — pins the signs of both new columns and the reaction | same |
| V-TSEC6 | Envelope max/min/driving-sample == a brute-force reduction; bounds every sample; ties → earliest | `tests/results/test_section_envelope.py`, `..._transient.py` |
| V-TSEC9 | The `prepare`/`evaluate` split is **bitwise** identical to the one-shot call; on-plane warning fires once per plan | `tests/results/test_section_cuts.py` |
| V-TSEC10 | Cuts do not dominate runtime (no per-sample geometry rebuild) | `tests/aero/test_section_cuts_transient.py` |
| V-TSEC11 | Both solvers produce cuts; the two modal recovery modes give an identical elastic column | same |
| **G1** (#3) | **Static re-apply** — a sample's `net_loads` applied as SOL 101 (SPC + SUPORT DOFs fixed) reproduces its CBAR forces: 1.6e-14 direct and modal (mode-acceleration recovery); 4.6e-7 through the exported cards (DEF-M6 field floor, gate 1e-5), 3.2e-7 on the shipped C210 MANVR deck; companion asserting it **fails** (1.5 %) without the elastic + damping terms; modal `displacement` recovery exact at all modes, 1.49 % at `NMODES=2` (the measured truncation error) | `tests/aero/test_maneuver_reapply.py` |
| G2 / G3 (#3) | Free-flight closure unchanged by the transient terms (resultant < 1e-12·lift); direct closure shifts by exactly their resultant; commands held at trim reproduce the static `net_loads` to 1e-8 | same |

> **V-TSEC5 is not `closure ≈ 0`.** Under the direct (prescribed-rigid) solver the closure
> is *genuinely non-zero* during a maneuver: the rigid state is held at the trim URDD while
> the elevator adds lift, and the imbalance is reacted at the SUPORT. The free body closes
> only once that reaction is counted — which also means a whole-model cut whose `AECOMP`
> omits the SUPORT grid cannot balance. The deck's own `ALLGRID` omits GRID 90 for exactly
> this reason, so the gate builds its own collection.

### Monitor points on transient maneuvers (#2)

The same `MONPNT1`/`MONPNT3` cards a static trim reports are evaluated at every output
sample of an `MANVR` subcase (`ManeuverStep.monitor_loads = {name: MonitorLoad}`), by the
same prepare/evaluate split the section cuts use: `MonitorPlan`s are resolved once in
`build_operators`, and `recover_step` sums them against the sample's load state. A
`MONPNT3` on a transient sample carries the two Step 68 columns as its own fields —
`MonitorLoad.elastic_inertia` (`−M·ü_e`) and `.damping` (`−M·w`) — **present-and-zero**
when held at trim, `None` on a static trim; `totals` includes them, `inertia` stays the
rigid inertia, exactly as on `SectionCutStation`. A `MONPNT1` is aero-only and never has
them. Reactions are recovered whenever the deck has a `MONPNT3` (not only a `SET1` cut),
against the full applied load (#3). The DEF-M10 mass-coverage warning is issued by the
IC trim the run starts from and **not** re-issued per sample.

Consequences a reader should expect, all gated below:

- **Held at trim, the transient monitor is the static monitor** (V-TMON1).
- **A whole-model `MONPNT3` is a closed free body at every sample.** Under the direct
  (prescribed-rigid) solver `aero + rigid inertia + elastic inertia + damping` equals the
  sample's `closure` (all six components when the monitor reference is the SUPORT
  point) and the reaction brings it to zero — provided the collection includes the SUPORT
  grid (the V-TSEC5 lesson; the HA144A deck's own `ALLGRID` omits GRID 90). In free flight
  nothing is reacted and the monitor itself is ≈ 0 (V-TMON2). On the shipped C210 MANVR
  deck `MALLEA` closes to ~1e-10 against a 1e4 lift at every sample.
- **A monitor over the members outboard of a cut station, referenced at that station,
  *is* the section-cut row** — column by column, including the elastic and damping
  columns (V-TMON3). The cut is tied to the beam internal force by V-TSEC3, so the monitor
  inherits that gate.

**Envelope.** `build_monitor_envelope` (`results/section_envelope.py`) reduces the run to,
per monitor and cp-frame component, the max and min with the driving sample and time, plus
`absmax` — the same within-subcase contract as the section envelope, ties to the earliest
sample.

**Output.**

- **f06**: `MONITOR POINT INTEGRATED LOADS ( SAMPLE n, T = … )` at the critical sample,
  with a `SOURCE:` line and the per-source rows printed under `TOTAL` (`AERO`,
  `INERTIA (RIGID)`, `ELASTIC INERTIA`, `DAMPING` when non-zero, `REACTION`) so the elastic
  share is visible; then a `MONITOR POINT ENVELOPE` block. The static block is unchanged.
- **CSV** `<stem>.maneuver_monitor_loads.csv`: one row per monitor per sample — the static
  `monitor_loads.csv` schema verbatim with `mloads` / `sample` (1-based) / `time` /
  `critical` up front, then `Fz_elastic` / `Fz_damping` beside the static `Fz_*` diagnostics
  and the full six-component split of all five sources as `aero_Fx … react_Mz`.
- **CSV** `<stem>.maneuver_monitor_envelope.csv`: the envelope with `max_sample` /
  `min_sample` / `critical_sample` side by side. Exact headers: `10_export_schemas.md` §3.4, §3.5.
- **Viewer**: the monitor table at the selected sample with the Fz split, the envelope
  table, and both CSVs as downloads.

| ID | Gate | Where |
|----|------|-------|
| V-TMON1 | **Anchor** — commands held at trim: every sample's monitor == the static monitor, both solvers; transient columns present-and-zero | `tests/aero/test_monitor_transient.py` |
| V-TMON2 | **Load-bearing** — every-grid `MONPNT3` on a dynamic sample: applied load == `closure` (6 components, 1e-8·lift) and `+ reaction` == 0, direct solver with and without α-damping; free-flight modal run closes to 1e-6·lift with the damping column populated | same |
| V-TMON3 | Monitor over the members outboard of `SECRW` station 8 == that station's row, every column, 1e-10 rel; companion asserting it **fails** without the elastic column | same |
| — | DEF-M10 warning once per run (IC trim), not per sample; envelope bounds every sample and names the driving sample, both solvers; shipped C210 deck's `MALLEA` closes at every sample | same |
| — | f06 static block byte-identical; transient block prints the split, names `DAMPING` only when non-zero; envelope == brute force, per component, ties → earliest; CSV schema (no duplicate columns, static columns verbatim), text builders == written files | `tests/results/test_monitor_transient_output.py` |

### Not covered (follow-ons)

- **Cross-subcase / cross-mass-case envelopes.** A pivot over the CSVs, and the same gap
  exists for static tables; it belongs with the sweep post-processing.

---

## Quasi-Static Gust Load Cases — Pratt Formula (issue #1)

FAR/CS 23.341 gust load factors delivered as ordinary balanced-maneuver trims. No
DLM, no unsteady aerodynamics: the regulation collapses the airplane's response to a
1-cosine gust into a closed-form alleviation factor and applies the result as an
incremental load factor — exactly the input the Step-53 balanced-maneuver path
already takes. Design note: `docs/25_notes/gust_pratt_23341.md`.

### The split: script owns the units, solver owns the trim

The regulation is dimensional — `U_de` is 50 ft/s, the schedule is keyed to altitude
in feet, `ρ₀` is a sea-level density — while sbeam's card fields are unit-neutral by
charter (`09_conventions.md` §7) and the solver has no atmosphere model. So:

```
sbeam_tools/cases/gust.py          sbeam solver
─────────────────────────────        ─────────────────────────
ISA atmosphere ρ(h)                  reads N (dimensionless)
23.333(c) U_de schedule       ──▶    URDD3 = −N·G
μ, K_g, Δn  →  n                     ordinary SOL 144 trim
reads S, c̄, W, CZ_α from the deck    echoes the provenance to f06
```

**sbeam does not compute, and cannot verify, the gust derivation.** The `GUSTLF` card
carries the derivation as recorded provenance; the f06 block states the limitation in
the listing itself. The one thing the parser *can* falsify is the recorded `K_g`,
which must lie strictly inside `(0, 0.88)`.

### Generating a case set

```bash
sbeam-cases sample/cessna210_flagship/cessna210_flagship_trim.bdf \
    --units SI --trim-template 1 --vc 86.0 --vd 105.0 --altitude 0 \
    --massset 10,20,30 --g 9.81 -o sample/cessna210_flagship/cessna210_flagship_gust.bdf
```

The tool reads reference area and mean chord from `AEROS`, the weight from GPWG for
each `MASSCASE`, and the **rigid** `CZ_α` from a structure-free derivative run — so it
needs no trim solve and adds no second source for any number already in the deck. It
emits one `TRIM` + `GUSTLF` pair and one subcase per
`(design speed × altitude × mass case × sense)`, reusing the input deck's `INCLUDE`
list and SPC. Speeds and altitudes are in the model's own units; `--units` tells the
tool which system that is, and is echoed into the generated deck's header.

`q = ½·ρ₀·V_EAS²` and `ρ(h)` is the true-airspeed density (echoed in the deck comment; a
maneuver would carry it as MANTRIM RHO, #87), while Pratt uses equivalent airspeed — the two
densities never meet.

### Reading the output

Each gust subcase produces the ordinary trim output plus a provenance block before
`T R I M   V A R I A B L E S`:

```
                        G U S T   L O A D   C O N D I T I O N   (GUSTLF, FAR/CS 23.341)

      GUSTLF = 9000     TRIM = 9000     SENSE = UP-GUST
      U-DE = 1.524000E+01     V-EAS = 8.600000E+01     ALTITUDE = 0.000000E+00
      MASS RATIO MU = 1.276566E+01     K-G = 6.218310E-01     A = 5.333485E+00 (RIGID)
      LOAD FACTOR N = 5.425060E+00     DELTA-N (N-1) = 4.425060E+00     URDD3 = -5.321984E+01

      RECORDED PROVENANCE ONLY — N AND G ENTER THE SOLUTION; SBEAM DOES NOT COMPUTE THE GUST.
```

`URDD3` then appears as **PRESCRIBED** in the trim-variable table even though it is
absent from the TRIM card — it came from the gust card, and it is not a solved unknown.

### What to expect

On `sample/cessna210_flagship/cessna210_flagship_gust.bdf` the gust cases run from `n = +5.43 / −3.43`
(FERRY at V_C) to `n = +2.93 / −0.93` (MTOW at V_D). Two results worth recognising:

- **Gust load factor is highest at the lightest weight** — `μ` falls with wing loading,
  and the alleviation factor falls with it. Light-weight gust cases routinely size
  structure that the maneuver envelope does not.
- **V_C dominates V_D**, because `U_de` halves from 50 to 25 fps while the speed rises
  by much less.

Both cases exceed the deck's 2.5 g maneuver condition, which is the reason the
omission mattered.

### Scope

Symmetric vertical gusts only, at the design speeds the user supplies. **Not** covered:
horizontal-tail gust loads (23.423 — its own formula and a controls-fixed posing; see
that issue), flap-extended gusts (23.345), and dynamic/tuned gust and continuous
turbulence (Phase D, SOL 146). The script implements the V_B rough-air schedule, but no
shipped deck exercises it.
