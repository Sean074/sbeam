# Doublet-lattice kernel: Q_hh(M, k) for k > 0 (#14)

**Status:** SHIPPED 2026-12-25 (#14; review findings in #144). AGREED 2026-12-24 (S. O'Meara; Q1–Q5 ruled in §7). Replaces the proposal of 2026-07-05, which is in git
history: that text planned SOL 145, a rational-function fit and SOL 146 on top of the
kernel. SOL 145 is out of the mission (flutter is solved in Flaps); the fit and the gust
response have no named consumer and are parked (§2).

## 1. What MSC and ZAERO do (SB-3)

| | MSC NASTRAN | ZAERO |
|---|---|---|
| Method | Doublet-lattice: a pressure doublet line on the ¼-chord of each box, one control point at mid-span of the ¾-chord line; "an extension of the steady Vortex-Lattice method to unsteady flow". The theory is "not reproduced" in the guide ([MSC-AAUG-2021-3] p. 17) | ZONA6, a panel method of its own; not followed (page *unverified*) |
| Downwash | `w_j = (D¹_jk + ik·D²_jk)·u_k` ([MSC-AAUG-2021-3] Eq. 2-2 p. 16) | — |
| Kernel along the doublet line | Parabolic by default; quartic on request (`NASTRAN QUARTIC DLM=ON`) ([RODDEN-1998], Abstract and Examples) | — |
| Box size | Δx < 0.08·V/f, aspect ratio below three, at least four boxes on a chord ([MSC-AAUG-2021-3] p. 107) | — |

The equations are taken from Blair's compilation `[WL-TR-92-3028]` (planar kernel,
Laschka's integral, the parabolic quadrature, a C program and its printed output) and,
for the terms Blair does not print, from `[PANELAERO]`, which cites Rodden's papers
equation by equation. Neither `WL-TR-92-3028` nor `RODDEN-1998` is in the citation
register yet; they are added there before the code cites them (Q4).

## 2. Scope

| In | Out |
|---|---|
| Complex `A_jj(M, k)` for CAERO1 boxes, 0 ≤ M < 1, k > 0 | SOL 145 (mission); PK, KE, FLUTTER, FLFACT |
| The downwash term `ik·D²` | Rational-function fit, state space, SOL 146, GUST, gust columns `Q_hj`: parked, no consumer (rule 10) |
| `Q_hh(M, k)` in `QHHL` for every pair of the `MKAERO1` table: the refusal of D6 of `matrix_gaf_export.md` goes | Quartic quadrature; the Desmarais integral fit |
| Surfaces in different planes (Q1) | Symmetry planes: sbeam stays full-span, so no image system |
| | Bodies (CAERO2); supersonic flow; control-surface columns |

Consumer: Flaps, through `QHHL` (Sean074/flaps_env#2).

## 3. What the existing code assumes, and what stops holding (rule 1)

| Assumption today | After #14 |
|---|---|
| `AeroModel.ajj` and `ajj_inv_corr` are real and built once per Mach | Still true: they are the k = 0 matrices. The matrix at k > 0 is formed in the driver and not stored on the model |
| `D_jk` is the incidence only | Still true for `D¹`. `D²` is new and is used only for k > 0 |
| `coupling.build_qaa` returns a real `Q_gg` | Unchanged. `gaf.qgg_at(aero, k)` returns a complex matrix for k > 0: the one seam `matrix_gaf_export.md` left |
| `gaf.gaf_request_faults` and `build_gaf_set` refuse k > 0 | The refusal is removed; a deck with `MKAERO1` runs |
| Corrections (`WKK`, `AECORR`) are folded into the stored inverse | Stops holding at k > 0: the correction is applied to the complex matrix as an operator (D6) |
| Every box force acts at the ¼-chord through `g_load`; `w_g` (W2GJ, CPINJ) is not part of `Q` | Unchanged |
| The OP4 writer, the csv, the f06 block and the round-off rule take a complex `Q_hh` | Already true (#12) |

## 4. Theory and conventions

| Item | Statement | Source |
|---|---|---|
| Time factor | e^{+iωt}; k = ω·REFC/(2V) | `matrix_gaf_export.md` §3; [MSC-QRG-2024-1] p. 1118 |
| Integral equation | `w_r = Σ_s D_rs·ΔCp_s`, `D_rs = −(Δξ_s/8π)·∫ K dl` over the sending box's ¼-chord line, collocation at the receiving box's ¾-chord mid-span | [WL-TR-92-3028] Eq. 276 p. 91 |
| Kernel | Landahl's form, `K = e^{−iωx₀/U}·(K₁T₁ + K₂T₂)/r₁²`; planar part printed by Blair | [WL-TR-92-3028] §XIII p. 79–92 |
| Non-planar factors T₁, T₂, K₂, I₂ and their limits at r₁ → 0 | As PanelAero codes them from Rodden, Giesing and Kálmán | [PANELAERO] `kernelfunction`, `get_integrals12` |
| I₁, I₂ | Laschka's 11-term exponential fit, c = 0.372, coefficients as printed; reflection for u₁ < 0 | [WL-TR-92-3028] p. 88–89, Eq. 275 |
| Line integral | Parabola through the kernel numerator at the inboard end, the middle and the outboard end; closed forms, with the limits for an unswept line | [WL-TR-92-3028] p. 95–99 |
| Steady part | `A(M, k) = A_VLM(M) + [D(M, k) − D(M, 0)]`: the vortex lattice carries k = 0, the doublet line only the increment | [WL-TR-92-3028] p. 102; [PANELAERO] `calc_Ajj` |
| Downwash | `w = (D¹ + ik·D²)u`; `D²` = (2/REFC) × the displacement normal to the box at its control point | [MSC-AAUG-2021-3] Eq. 2-2 p. 16 |

## 5. Decisions

| # | Decision | Why |
|---|---|---|
| D1 | New module `sbeam/aero/dlm.py`: `kernel_matrix(boxes, mach, k_per_length)` returns the doublet-line matrix `D(M, k)` with no steady part; nothing else in it | The function Blair's benchmark and PanelAero are compared with, free of sbeam's VLM |
| D2 | `A(M, k) = aero.ajj + [D(M, k) − D(M, 0)]`, in ΔCp units with the row scaling the steady chain uses. `D(M, 0)` is computed once per Mach | k → 0 is the SOL 144 matrix exactly; the quadrature error of the parabola cancels to first order |
| D3 | Parabolic quadrature and Laschka's fit only | MSC's default. Quartic is an MSC option with no consumer here |
| D4 | The kernel is the general one: boxes may lie in different planes (Q1) | A fin, or a tail above the wing plane, is the normal aircraft; the only MSC-written `QHH` available has a tail 0.5 m off the wing plane |
| D5 | `D²` is formed from operators the model already has: the displacement at the ¾-chord is the ¼-chord displacement of `g_disp` plus half the box chord times the slope of `g_slope` | sbeam's splines carry a chord as a rigid line, so this is exact; no second spline to keep consistent. Boxes with no slope row (LOADINJ, un-splined) get no `D²` row either |
| D6 | A correction is applied at every k as the steady chain applies it at that Mach: `WKK` multiplies the box forces, `AECORR` the ratio it formed. The f06 block of #12 already lists them per Mach | The same statement D7 of `matrix_gaf_export.md` made for k = 0. The imaginary part gets a steady factor: registered as a limitation |
| D7 | `gaf.qgg_at(aero, k)` builds `G_loadᵀ·S_kj·A*(M, k)⁻¹·(D¹ + ik·D²)` on the g-set for k > 0; `AeroCache` keeps `D(M, 0)` beside the model | One seam; the driver, the writers and the block order do not change |
| D8 | Refused, naming the card: a CAERO1 box with zero chord or span; M ≥ 1 (already). Warned: k above REFC/(4·Δx) (exists, D10 of #12) and a box aspect ratio above three | [MSC-AAUG-2021-3] p. 107; [MSC-QRG-2024-1] p. 2257 remark 5 |
| D9 | `gaf_table_wing.bdf` runs from the command line and its files are a regression snapshot; the tests that empty the k lists in memory are rewritten to run the deck as written | The work-around of #12 is no longer needed |

## 6. Gates

| Gate | Case | Expected | Tol. | Independent source |
|---|---|---|---|---|
| G0 | Before any kernel code: pyNastran's `bah_plane` as a mirrored full-span deck in basic +x flow, symmetric modes. sbeam's steady `Q_hh` against the real part of MSC's block at k = 0.001, M = 0 | equal within the VLM's known agreement with MSC | sets G5's tolerance | MSC-written `bah_plane_qhh.op4`. Proves the deck, the modes and the normalisation before the kernel is in doubt |
| G1 | `A(M, k → 0)`: `D(M, k) − D(M, 0)` at k = 0 | zero | exact | None: identity |
| G2 | Blair's benchmark: rectangular wing AR 2, 3 × 3 boxes on the half span (run full-span), M 0.5, ωb/U = 1.0 with b the semichord, plunge w/U = −i; `kernel_matrix` alone, no VLM | C_L = −2.5038 + 2.8453i; the nine printed box ΔCp | 0.1 % | [WL-TR-92-3028] p. 140, printed output. The page is a scan: the nine values are read from the image and must sum to the printed C_L |
| G3 | `A(M, k)` element by element against PanelAero `calc_Ajj` (parabolic): a swept tapered wing; wing with a tail in a parallel plane and a fin; M 0, 0.5, 0.8; k 0.1, 1, 2 | equal | rel 1e-6 of the largest element | [PANELAERO], an independent program (Q2) |
| G4 | Two-dimensional limit: rectangular wing AR 20, M 0, plunge and pitch about the ¼-chord, k = 0.1, 0.3, 1.0; mid-span section lift | Theodorsen's C(k) lift | 3 % in magnitude, 2° in phase | [NACA-R-496], closed form. Rule 2's physics closure; the error left is the finite span and the box count, shown by a run at twice the chordwise boxes |
| G5 | `bah_plane` deck of G0: `Q_hh(M, k)` for M 0 and 0.2, k 0.05 to 2.0 | MSC's 10 × 10 blocks, compared sign-free (diagonal terms and the products Q_ij·Q_ji) | from G0 | MSC-written file: the vendor's number (SB-4) |
| G6 | `Q_hh(M, k)` with a `WKK` of 2 on every box | twice the uncorrected matrix at every k | rel 1e-12 | None: D6 as decided |
| G7 | Rigid pitch about a point: `D²·u` against the geometric normal displacement of each control point | equal | rel 1e-12 | Geometry: proves D5 |
| G8 | Decks without `MKAERO1`; SOL 144 results | byte-identical | exact | None: regression |

## 7. Questions

| # | Question | Ruling (2026-12-24) |
|---|---|---|
| Q1 | Planar only first, as the issue says, or the general kernel in this item? | **General kernel now** (accepted). The extra terms are in PanelAero with their sources and G3 checks them element by element. Planar-only would refuse HA144A (it has a fin) and would lose G5 |
| Q2 | PanelAero in CI: add `panelaero` to the `compat` extra and run G3 in the pyNastran job, or commit matrices computed once on this machine? | **The `compat` extra** (accepted). A live comparison cannot go stale. If the package does not install on the job's Python, fall back to committed matrices with the script that wrote them |
| Q3 | G5 depends on G0. If the mirrored deck cannot be made to reproduce MSC's steady block, is G5 dropped? | **Reported to the developer at G0 before going on** (accepted). G2, G3 and G4 stand without it; G5 is the only vendor number |
| Q4 | `WL-TR-92-3028` (Blair 1992) and `RODDEN-1998` (Rodden, Taylor, McIntosh, MSC 1998) are not in the sstandards citation register | **The two rows are drafted in the session; the developer adds them to sstandards** (accepted). The register is vendored, not edited here |
| Q5 | The fit, SOL 146 and the gust columns of the old proposal | **Parked** (accepted) in `30_future/02_parked.md` with a pointer to the 2026-07-05 text in git history |
