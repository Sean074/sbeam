# SOL 103 — Normal Modes Analysis

## Overview

SOL 103 computes the natural frequencies and mode shapes of the undamped structural system. The generalised eigenvalue problem is:

```
[K]{phi} = omega^2 [M]{phi}
```

Where:
- `[K]` is the global stiffness matrix
- `[M]` is the global mass matrix
- `omega` is the natural circular frequency (rad/s)
- `{phi}` is the mode shape (eigenvector)

Natural frequency in Hz: `f = omega / (2 * pi)`

---

## Beam Theory

Same Euler-Bernoulli assumptions as SOL 101 (see `docs/10_standard/03_static_analysis.md`).

---

## Mass Matrix

Phase 1 uses a **consistent mass matrix**. The consistent formulation distributes the element mass using the same shape functions as the stiffness matrix. This gives more accurate natural frequencies than the lumped mass approach, particularly for bending modes.

Each CBAR element contributes a 12×12 local consistent mass matrix `[m_e]` based on element length L, cross-sectional area A, and material density rho from the referenced MAT1:

- Translational inertia: `rho * A * L` terms distributed via cubic Hermite shape functions
- Rotational inertia: second-order terms (can be optionally included or excluded)

A `CROD`/`CONROD` (#38) contributes the consistent **translational** rod mass only:
`(ρA + NSM)·L/6·[2 1; 1 2]` on each of the three translation pairs (the 3D-truss consistent
mass, what MSC `COUPMASS` gives for a rod) and **no torsional or rotary inertia**, as in MSC
and NASTRAN-95 — a rod has no `I1`/`I2` for the CBAR `ρ(I1+I2)` term and `J` is a stiffness
constant. Rigid-body mass is exactly `(ρA + NSM)·L`. Gate: V26 (`CONM2` on two massless
struts, exact 2-DOF closed form; with `ρ > 0` the pair drops by < 1 %).

CONM2 concentrated masses contribute a full 6×6 symmetric block to the global mass matrix at the referenced grid's DOFs: translational mass `m·I₃`, offset-induced translation-rotation coupling `−m·skew(r)`, and rotational inertia from the parallel axis theorem plus the CM inertia tensor (I11–I33). When the CONM2 CID field is non-zero, the offset vector `r` and inertia tensor `I` are rotated from the CID frame into global CID 0 before assembly (`R @ r` and `R @ I @ Rᵀ`). For zero offset and no inertia tensor, only the translational diagonal is affected.

---

## Global Mass Assembly

1. Initialise `M_global` as a `(6N × 6N)` zero matrix.
2. For each line element (CBAR, CROD, CONROD through `iter_line_elements`, `assembly/elements.py`): compute the local consistent mass matrix `[m_e]` and transform to global coordinates using the same `[T]` as used for the stiffness matrix. On a pin-flagged element (PA/PB) the local mass is first condensed congruently with the stiffness release transformation, `M' = TᵀMT` (NASTRAN-95 `bard.f`), so the released DOF follows the static deflected shape; on a 4-element clamped–pinned span this is the difference between +1.5 % and +0.07 % on f₁ (V23).
3. Scatter into `M_global` at DOF positions of GA and GB.
4. For each CONM2: assemble the full 6×6 symmetric mass block into `M_global` at the referenced grid's DOF base. Block includes: `m·I₃` (translational), `−m·skew(r)` / `m·skew(r)ᵀ` (coupling, non-zero only when offset r ≠ 0), and `I_cm + m·(|r|²·I₃ − r·rᵀ)` (rotational, parallel axis + CM inertia).

---

## RBE3 Constraint Assembly

RBE3 elements are applied as a DOF transformation (same approach as SOL 101 — see `docs/10_standard/03_static_analysis.md`).

Since Step 59 the RBE3-then-SPC reduction is the **shared a-set path**
`sbeam/assembly/reduction.py:reduce_to_aset(bulk, grid_index, spc_sid)`, used
identically by SOL 103, SOL 144, and the Phase G0 maneuver solver. In
`run_sol103` — after full assembly:

```
red    = reduce_to_aset(bulk, grid_index, spc_sid)   # T + a-set partition
K_free = red.reduce_matrix(K)    # Tᵀ K T then SPC partition (RBE3 present)
M_free = red.reduce_matrix(M)    # sparse K/M stay sparse when no RBE3
phi_free solved (a-set)
phi_full = T @ phi_red   (phi_red is phi_free scattered to n_red DOFs)
```

`reduce_matrix` preserves input sparsity when no dependent DOFs exist, so the
sparse `eigsh` shift-invert path for large SPC'd models is unchanged.

Mode shapes in `full_phi` thus include the interpolated displacement at the dependent (REFGRID) grids.

---

## Eigenvalue Solution

### Boundary Condition Application

SPC constraints are applied by elimination (same as SOL 101):

1. Identify constrained DOF indices from the active SPC set (mapped to reduced-space indices when RBE3 is present).
2. Remove constrained rows/columns from both `K_red` (or `K_global`) and `M_red` (or `M_global`) to obtain `K_free` and `M_free`.

### Solver

```python
eigenvalues, eigenvectors = scipy.linalg.eigh(K_free, M_free)
```

`scipy.linalg.eigh` is used (symmetric positive semi-definite matrices). Returns eigenvalues sorted in ascending order.

Natural circular frequencies: `omega = sqrt(max(eigenvalue, 0))`  
Natural frequencies: `f = omega / (2 * pi)`

**Negative-eigenvalue diagnostic:** if any eigenvalue is below `−1.0 rad²/s²` after solving, a `UserWarning` is emitted listing the count and suggesting the model may have a mechanism or missing constraint. Values between `−1.0` and `0` (typical numerical noise for near-zero rigid-body modes) are clipped silently.

The number of modes returned is the lesser of:
- `ND` from the EIGRL card
- Rank of the free mass matrix: the DOFs and directions that carry mass (see "Massless DOFs" below)

**V1/V2 frequency filtering is not implemented in sbeam Phase 1.** If V1 or V2 are present on the EIGRL card, sbeam emits a `UserWarning` and returns all ND modes regardless of the bounds. Use the ND field to limit the number of extracted modes.

---

## Massless DOFs

When `rho = 0` and the mass is in CONM2s, many motions carry no mass, and `M` is singular:

- every DOF of a grid with no CONM2, and the rotations of a CONM2 with no inertia and no
  offset: a DOF whose whole row of `M` is zero;
- the three rotations about the mass point of a CONM2 with an offset and no inertia, or of
  such a mass on its own grid tied by an RBE2. Each is a direction, a rotation of the grid
  with a translation; no single DOF is massless.

`solve_modes` condenses both out statically before the eigensolve
(`sol103.mass_directions` finds them, `sol103.condense_massless` is the single owner of
the transformation; the maneuver basis of `modal_basis.py` uses the same path). The
condensation is exact and not a Guyan approximation: the equations along a massless
direction are static at every frequency (`20_theory/04_modal_model.md`, Eq. 6). The
eigenproblem is solved on the directions with mass, and each mode shape is expanded back,
so massless DOFs print their static displacement.

A direction is massless when its eigenvalue in the scaled mass block is below `1e-12`. The
scale of a DOF is `AsetReduction.mass_scale`: the largest translation, or rotation, mass of
its own grid, before a rigid link cancels any of it. It is not the DOF's own diagonal, which
is mostly round-off when one offset component is much smaller than another. The answer does
not depend on the deck's units, and a small real inertia is kept as mass. A caller of
`solve_modes` or `mass_directions` passes `mass_scale`; a guard test holds the two in `sbeam/`.

Consequences a user sees:

- **A model has as many modes as it has mass-carrying free DOFs and directions.** Three for
  each point mass, offset or not. When `ND` asks for
  more, the modes that exist are returned with a warning that gives both counts.
  `sample/beam/beam_vib.bdf` (one tip CONM2, no inertia) has three.
- **A massless mechanism is refused.** If a massless motion has no stiffness either
  (`NᵀKN` singular, tested on a scale that does not depend on units: for example a torsion DOF with no torsional restraint and no rotary
  inertia), the run stops with an error naming each grid and component.
- **`NORM = MAX`** scales to the largest component of the expanded shape, which may be on
  a massless DOF.
- **A negative mass is refused.** Products of inertia larger than the moments give a mass
  matrix with a negative eigenvalue; the error names the grid and components.
- A model with massless DOFs or directions is solved dense whatever its size.

Do not replace the condensation with a small mass on the massless DOFs. That creates
artificial modes whose eigenvalues are about `1e12` times the model's own, and a dense
eigensolve resolves an eigenvalue only to machine precision times the largest: the lowest
modes are lost (0.26 Hz for the 0.356 Hz mode of `beam_vib.bdf`; a free plunge mode at
0.06 Hz on the BAH wing). Gates: V28 (BAH wing against MSC's printed modes),
`TestBeamVibTipMass`, and `TestMasslessDofsCondensed`, `TestMasslessDirectionCondensed` and `TestSmallOffsetComponent` in `tests/solver/test_sol103.py`.

---

## Free-Free Models

If no SPC constraints are applied, the model is free-free. The first 6 eigenvalues should be zero (or near-zero within numerical tolerance, typically < 1e-6 Hz). These are rigid body modes. They are retained in the output but flagged as rigid body modes.

Tolerance for identifying a zero frequency: `|f| < 1e-4 Hz`.

---

## Mode Shape Normalisation

Controlled by the `NORM` field of EIGRL:

**MASS normalisation (default):**
```
phi_norm = phi / sqrt(phi^T M_free phi)
```
The returned eigenvectors are M-orthonormal: `phi_i^T M phi_j = delta_ij`. Generalised mass = 1.0 for every mode.

**MAX normalisation:**
```
phi_norm = phi / max(abs(phi))
```
Maximum component of each mode shape = 1.0. Generalised mass (`phi^T M phi`) is **not** 1.0 in general; its value depends on the mass distribution and mode shape.

**Generalised mass in the f06:** The GENERALIZED MASS column of the Real Eigenvalue Table is computed as `phi_free_i^T M_free phi_free_i`. For `norm=MASS` this evaluates to ≈ 1.0 (within numerical tolerance); for `norm=MAX` the actual physical value is written.

---

## Modal Effective Mass

For each mode `i` and each global DOF direction `d` (X, Y, Z translation):

```
L_id = {phi_i}^T {M} {T_d}
effective_mass_id = L_id^2 / (phi_i^T M phi_i)
```

Where `{T_d}` is the unit rigid body vector for direction `d`. Sum of effective mass fractions across all modes in each direction should approach 1.0 for a well-constrained model with sufficient modes extracted.

Effective mass output is optional in phase 1.

---

## .f06 Output (SOL 103)

Output sections written to `results.f06`:

- **Mass case** — when the subcase selects one (`MASSCASE` or `MASSSET`), the head of its block names the case, its mass and C.G.: the modes are of that mass (#157)

- **Bulk data read and not used** — first in the file, only when the deck holds a card this run does not use (#153; see `02_card_reference.md`, "Cards a run does not use")

0. **Grid Point Weight Generator** — only with `PARAM,GRDPNT` (#90; see `02_card_reference.md`, PARAM)
1. **Real Eigenvalue Table** — MSC's columns (AAUG 2023.1 PDF p.437; #90): MODE NO., EXTRACTION
   ORDER (equal to the mode number: the modes are extracted in ascending order), EIGENVALUE
   (rad²/s²), RADIANS, CYCLES (Hz), GENERALIZED MASS, GENERALIZED STIFFNESS (φᵀKφ from the
   a-set matrices)
2. **Mode Shape Table** — per mode, MSC's heading `EIGENVALUE = …` / `CYCLES = …   R E A L   E I G E N
   V E C T O R   N O .   n`, then GID, T1, T2, T3, R1, R2, R3 (normalised per NORM setting).
   Before v0.4.1 the heading was `E I G E N V E C T O R   NO. n   FREQ = … Hz` and the table had
   no EXTRACTION ORDER or GENERALIZED STIFFNESS; Sean074/smodal#12 tracks its parser

No effective-mass table is written.

---

## Reduced Modal Model Export (MODEXP, #100)

`MODEXP(OP4,UF) = n` in a SOL 103 subcase writes the modal model sgear (C-1 flexible
airframe) and Flaps read; files and layouts in `10_export_schemas.md` §7.
With an `MKAERO1` table the OP4 also holds the generalized aerodynamic forces `QHHL`,
and with `RFAFIT` their rational-function fit for a time-domain model (§8 of that guide;
`20_theory/06_rational_function_fit.md`).

- **MHH = ΦᵀMΦ, KHH = ΦᵀKΦ** on the a-set, formed explicitly (never assumed to be I and
  diag(ω²)). The modes must be mass-normalised: EIGRL NORM = MAX is refused.
- **PHIA** is the a-set modes (MSC's meaning). **PHIX** is the modes at the grids of SET n,
  six rows per grid in SET order, basic axes. A SET member that is not a grid is skipped
  with a warning, as MSC ignores it (QRG p.625).
- **Free-free models** (no SPC, six zero-frequency modes) have the eigensolver's rigid
  modes, an arbitrary mixture, replaced by the geometric rigid motions about the C.G.
  (from the GPWG MO, #90), mass-orthonormalised (Löwdin). They stay M-orthogonal to the
  elastic modes; MHH = I and the rigid KHH block is zero. A partly restrained model keeps
  the eigensolver's zero-frequency modes, with a warning.
- **Units** are the deck's own; nothing is converted.
- **Animating a stick model (#107).** The `.uf` carries every grid, with its full g-set
  shape. Flaps `amviz` draws translations only, so on beam-axis grids a torsion mode
  animates as bending. Give the deck a massless outline with standard cards:
  - leading- and trailing-edge grids on `RBE2 … 123456` to the beam grids, so they move as
    u + θ × r;
  - `PLOTEL`s along the LE and TE lines and across each chord.

  Leave the outline grids out of the MODEXP SET and PHIX is unchanged; so are the
  frequencies, since the grids carry no mass. `sample/goland_wing/goland_wing_modes.bdf` carries one:
  its torsion mode 5 twists the tip chord (LE +0.182, TE −0.172 against beam T3 0.065).
- **Flaps import.** Upstream Flaps 2.3.4 reads the `.op4` but rejects a real-mode
  dataset 55 (it takes complex modes only). The `.uf` imports and animates on flaps_env's
  patched `flaps:2.3.4-local` image (I/O and `amviz` fixes only; Sean074/flaps_env#1).

Benchmark: `sample/goland_wing/goland_wing_modes.bdf` is the Flaps demo Goland wing (equal lumping
over grids 1–13, inertia about the C.G.: inferred from the match). Its flap and torsion
modes are 7.370 / 14.119 Hz, Flaps 2.3.4's printout, to 4 figures, with or without its
visualisation outline. The same wing with
tributary lumping and cg = 0 gives 49.32 / 87.05 rad/s against the closed form's
49.48 / 87.10 (`tests/results/test_modal_export.py`, 0.5 %). goland.fp's EA = 2.0e5 N
puts an axial mode near 3 Hz, so modes are picked by shape. pyNastran reads the OP4 back
to 1e-12 (`tests/compat/test_op4_roundtrip.py`). The Flaps `import` and `amviz` animation
check is manual.

## Verification Cases

### Case 1 — Cantilever Beam, Fundamental Frequency

- Configuration: fully fixed at x=0, free at x=L; uniform CBAR elements along x-axis.
- Analytical first bending frequency:
  ```
  f_1 = (beta_1^2 / 2*pi) * sqrt(EI / rho*A*L^4)
  ```
  where `beta_1 * L = 1.8751` (first root of the cantilever characteristic equation).
- Tolerance: < 1% relative error (consistent mass matrix converges well).

### Case 2 — Free-Free Beam, Rigid Body Modes

- Configuration: no SPC constraints.
- Expected: first 6 eigenvalues ≈ 0 (rigid body modes).
- Tolerance: |f| < 1e-4 Hz for all rigid body modes.

### Case 3 — Simply Supported Beam, First Bending Mode

- Analytical first frequency:
  ```
  f_1 = (pi^2 / 2*pi*L^2) * sqrt(EI / rho*A)
  ```
- Tolerance: < 1% relative error.

### Case 4 — CONM2 Torsional Inertia (V8)

- Configuration: massless cantilever, only Rx DOF free at tip. CONM2 with `i11` specified directly.
- Analytical: `f = sqrt(G·J / (L·i11)) / (2π)`
- BDF: `tests/integration/bdf/v8_conm2_torsional_inertia.bdf`
- Tolerance: < 1% relative error.

### Case 5 — CONM2 Transverse-Offset Torsional Mode (V12)

- Configuration: massless cantilever, only Rx DOF free at tip. CONM2 at tip with `x2=d` (transverse offset). No `i11`.
- Torsional inertia comes from the parallel-axis theorem: `I_eff = m·d²`.
- Analytical: `f = sqrt(G·J / (L·m·d²)) / (2π)`
- BDF: `tests/integration/bdf/v12_conm2_offset_torsion_sol103.bdf`
- Parameters: G=1.0, J=2.0, L=1.0, m=2.0, d=1.0 → I_eff=2.0, f≈0.15915 Hz
- Tolerance: < 1% relative error.
- **Cross-check:** same analytical frequency as V8 (I_eff=2.0 via offset equals i11=2.0 directly).

### Case 6 — Coupled Bending-Torsion Pair from an Offset Tip Mass (shipped sample, 2026-08-01)

- Configuration: steel cantilever (L = 10 m, 10 CBARs, 0.1 m solid square), tip CONM2
  (m = 5000 kg, `x2` = 1.5 m transverse offset, `i11` = 5000 kg·m²). SPC1 suppresses the
  axial and XY-bending families so the deck isolates the coupled Tz/Rx/Ry family. Unlike
  V12, both partitions stay free — the offset mass block (`m·[r]×` coupling + `m·d²`
  parallel-axis) produces two genuinely **coupled** bending-torsion modes.
- Analytical: tip-dominant 2-DOF eigenproblem with Rayleigh beam-mass corrections —
  `M = [[m + (33/140)·ρAL, m·d], [m·d, m·d² + i11 + ρ·Ip·L/3]]`, `K = diag(3EI/L³, GJ/L)`
  → f₁ ≈ 0.1489 Hz (bending-dominant, tip Rx·d/Tz ≈ +0.10), f₂ ≈ 0.7466 Hz
  (torsion-dominant, Rx·d/Tz ≈ −0.99). Measured FE error 1.4e-5 / 9.6e-4 relative.
- BDF: `sample/validation/val_cantilever_offset_mass_modes.bdf` (user-facing; header carries the full
  derivation). CI gate: `tests/integration/test_sample_verification.py`
  (`TestValCantileverOffsetMassModes`), including a decoupling check with the offset zeroed.

### Note — RBE2 and CONM2

Unlike RBE3 (which uses weighted DOF-by-DOF interpolation), RBE2 enforces true rigid-body kinematic coupling. The correct place for a CONM2 representing tip equipment or payload mass is on the **independent (GN) node** of the RBE2. The assembly pipeline applies `M_red = Tᵀ M T` after full-space assembly, which correctly projects the concentrated mass and any offset inertia into the reduced system.

Example (illustrative — see the note below):
```
RBE2,  20, 7, 123456, 6     $ GN=7 (independent), GM=[6] (dependent)
CONM2, 30, 7, 0, 100000.0   $ mass on node 7 = independent node ✓
```

> **No shipped deck currently uses this pattern.** This snippet cited
> `sample/beam/beam_vib.bdf` until 2026-08-03; that deck carried the two cards above only
> between commits `b0d81b5` and `516016a`, and `516016a` removed its `GRID 7`, `PLOTEL`
> and `RBE2` without updating the doc. `beam_vib.bdf` today places its `CONM2` directly
> on the tip node with no rigid element at all. The RBE2 kinematics themselves are gated
> by `tests/integration/bdf/v13_rbe2_rigid_coupling.bdf` and `v18_rbe2_offset.bdf`
> (neither carries a `CONM2`), so the mass-through-RBE2 path above is documented but not
> demonstrated by a sample deck — treat the snippet as the recommended pattern, not as a
> file you can run.

Placing a CONM2 on an RBE2 **dependent (GM) node** is implicitly handled by the same congruence transformation and is mathematically valid, but this configuration is untested. Contrast this with the RBE3 limitation below: for RBE2, the kinematic constraint is exact, so mass at GN is always correctly transferred.

### Note — RBE3 and Offset Mass

Placing a CONM2 at an RBE3-dependent node does **not** correctly transfer torsional inertia from an offset mass. The RBE3 transformation in sbeam uses DOF-by-DOF interpolation (`u_dep = u_indep` for each DOF independently) and does not include rigid-body offset kinematics. As a result, the translational mass at the dependent node maps only to the same translational DOFs on the independent node, with no torsional coupling.

**Correct approach for offset mass:** specify the CG offset directly in the CONM2 `X1/X2/X3` fields at the beam-tip node. The CONM2 assembly applies the parallel-axis theorem automatically, giving `M[Rx,Rx] += m·(X2²+X3²)` torsional inertia. Alternatively, put the mass on the offset node and tie it to the tip with an RBAR, which is an exact rigid link. `sample/beam/beam_vib1.bdf` does this, and its spectrum equals the offset-CONM2 one to round-off (gate `tests/assembly/test_rbe3_dependency.py`).

Since #60 an RBE3 whose independent grids are offset from REFGRID **warns**. Until then `beam_vib1.bdf` carried its mass through an RBE3 and gave 1.0334 / 11.80 / 37.28 Hz with no torsional inertia from the offset. With the RBAR it gives 1.0168 / 1.0239 / 9.1735 / 9.5743 / 20.861 Hz.

---

## Solver Module: `solver/sol103.py`

Key functions:

```python
def run_sol103(bulk: BulkData, case: SubcaseControl) -> Sol103Result:
    ...

def assemble_mass(bulk: BulkData) -> np.ndarray:
    ...

def solve_eigenproblem(
    K_free: np.ndarray,
    M_free: np.ndarray,
    eigrl: Eigrl
) -> tuple[np.ndarray, np.ndarray]:
    ...

def normalise_modes(
    eigenvectors: np.ndarray,
    M_free: np.ndarray,
    norm: str
) -> np.ndarray:
    ...
```

### `Sol103Result` a-set retention (Step 59)

Besides the primary outputs (`frequencies_hz`, `mode_shapes`, `eigenvalues`,
`generalized_masses`), `run_sol103` populates four optional a-set fields
(default `None`, so hand-built results stay valid):

| Field | Contents |
|-------|----------|
| `phi_free` | (n_a, n_modes) a-set mode shapes (pre-expansion) |
| `free_dofs` | a-set indices into the g-set |
| `K_free` / `M_free` | (n_a, n_a) a-set stiffness / mass (dense, or sparse CSR when no rigid elements) |

These are consumed downstream by the Phase G0 modal basis (Step 61) and the
GAF driver `solver/gaf.py` (#12: Q_hh over the `MKAERO1` table, written as `QHHL`;
`10_export_schemas.md` §7) without re-running the reduction.
