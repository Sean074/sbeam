# Rational-function fit of Q(k) and the aeroelastic state space (#147)

**Status:** SHIPPED 2026-12-25. Ruled after the independent review (S. O'Meara, 2026-12-25): the gust columns take lag roots of their own, `NGUST`, default 8, and a wing-tail gate is added; other departures from this text and the review's open findings are in #151. AGREED 2026-12-25 (S. O'Meara; Q1–Q6 ruled in §7). PROPOSED 2026-12-25. Follows `dynamic_gust_sol146.md` Q1 (the developer wants a
time-domain model for sgear, time-domain flutter and nonlinear control laws); its §2 lists
the k → 0 mechanisms F1–F5, the checks R1–R5 and the remedies M1–M6 studied here.

## 1. What MSC and ZAERO do (SB-3)

| | MSC NASTRAN | ZAERO |
|---|---|---|
| Fit | None: SOL 145 and 146 use Q(k) in the frequency domain ([MSC-AAUG-2021-3] p. 82–90; no rational-function fit in the guide) | ASE module: `Q(ik) ≈ A₀ + A₁(ik) + A₂(ik)² + D(ik·I − R)⁻¹E(ik)`, least squares on the tabulated k ([ZAERO-TM-9-2] Eq. 8.5 p. 8-2) |
| Methods | — | Roger: D = identity blocks, R repeated roots, `N_h·N_lag` states (Eq. 8.11 p. 8-4). Karpel minimum state: D and E free, `N_lag` states, a nonlinear iteration (Eq. 8.12 p. 8-5) |
| Lag roots | — | The user's; default `R_i = −1.7·k_max·(i/(N_lag+1))²` (Eq. 8.6 p. 8-3) |
| Constraints | — | Up to three: `A₀ = Q(0)`; the damping slope `Im Q(k_l)/k_l` at the smallest non-zero k (Eq. 8.14); `Re Q` at one k (Eq. 8.15). "imposing constraints … always increases the overall error" (p. 8-6, 8-7) |
| State space | — | `{ξ, ξ̇, x_a}`, Eq. 8.16–8.23 p. 8-7, 8-8; `M̄ = M − q(L/V)²A₂` |
| Gust column | Frequency domain only | Fitted with `A_hg2 = 0` (p. 10-5); "may not give satisfactorily accurate RFA results" because of the phase `e^{−ik(x−x₀)/L}` (p. 10-5); its remedy is the hybrid of §10.5: gust force by inverse Fourier |

## 2. Scope

| In | Out |
|---|---|
| Roger fit of `Q_hh(M, k)` on the modes of the modal export, per Mach of the `MKAERO1` table | Karpel minimum state (nonlinear fit; no consumer needs the smaller state count yet) |
| Fit of the gust column `Q_hg` and of the aerodynamic part of each monitor load, on the same lag roots | Control-surface columns `Q_hc`: sbeam has no oscillating-surface downwash (Q3) |
| The coefficients written beside the modal model (OP4 + CSV); a Python function that assembles `[A, B, C, D]` at one (V, q) | A time-integration solver and a control law: the consumer's. A flutter solution: its own issue (Q6) |
| Checks R1–R5 and a flutter point as gates | Optimised lag roots (M4: §4) |

## 3. Theory and conventions

`b = REFC/2`, `k = ωb/V`, `p = sb/V`. Sign as `QHHL`: `q·Q` adds to the right-hand side.

1. Fit ([ZAERO-TM-9-2] Eq. 8.5 p. 8-2 with Eq. 8.11): `Q(p) = A₀ + A₁p + A₂p² + Σₙ Eₙ·p/(p + βₙ)`,
   `βₙ > 0`, all coefficients real. Linear least squares on real and imaginary parts, each
   element scaled by its largest tabulated magnitude.
2. Constraints (p. 8-6): `A₀ = Q(0)` exactly; slope `A₁ + Σ Eₙβₙ/(k₁² + βₙ²) = Im Q(k₁)/k₁` (Eq. 8.14).
3. States (Eq. 8.16 p. 8-7): `ẋₙ = ξ̇ − (V/b)βₙxₙ`. Equation of motion (Eq. 8.17, 8.21, 8.23):
   `M̄ξ̈ + (B − q(b/V)A₁)ξ̇ + (K − qA₀)ξ = qΣEₙxₙ + f`, `M̄ = M − q(b/V)²A₂`.
4. Gust: `f_g = q[A₀ᵍw + (b/V)A₁ᵍẇ + ΣEₙᵍxₙᵍ]`, `ẋₙᵍ = ẇ − (V/b)βₙxₙᵍ`, `A₂ᵍ = 0` (p. 10-5), `w = w_g/V`
   delayed by `(x_ref − X0)/V`: the column is fitted about `x_ref`, the pure delay is the consumer's.
5. Monitor load: `L = q[A₀ˡξ + (b/V)A₁ˡξ̇ + (b/V)²A₂ˡξ̈ + ΣEₙˡxₙ] + (gust terms) + a_mass·ξ̈`: rows of the same
   fit (Roger's states do not depend on the row), with the inertia operator of SOL 146.

## 4. Study (2026-12-25; scripts outside the repository, numbers to be reproduced by the gates)

Goland wing, `sample/goland_wing/goland_wing_gaf.bdf`, two symmetric modes, Mach 0.5, 13 k
from 0 to 1. Reference flutter point: p-k with Q evaluated at the iterated k, 148.629 m/s,
10.207 Hz, k = 0.395. Slope error is `|A₁ + ΣEₙ/βₙ − Im Q(0.001)/0.001|`, relative.

| 4 lags, ZAERO roots | `A₀ − Q(0)` | Slope error | Fit error | Flutter speed |
|---|---|---|---|---|
| Unconstrained | 4.4e-4 | 3.8 % | 0.60 % | +0.10 % |
| M1 `A₀ = Q(0)` | 0 | 3.6 % | 0.60 % | +0.11 % |
| M1 + M2 slope | 0 | 4e-5 | 0.64 % | +0.09 % |
| M3 (M1, weights 1/k) | 0 | 0.10 % | 1.3 % | −0.07 % |
| M4 (M1, roots optimised) | 0 | 2.6 % | 0.15 % | no crossing found |

Aircraft free in plunge (the G7 model of #16 with its elastic modes, 9 modes, q = 6125,
V = 100, 1 − cos gust of 0.915 s), exact gust force, against SOL 146:

| | Zero eigenvalues | Slowest other root | Peak acceleration | Rebound | z at 20 s |
|---|---|---|---|---|---|
| Unconstrained, 4 lags | 0 | **+0.0175 /s (unstable)** | +0.45 % | −3.6 % | 1.30 and growing |
| Unconstrained, 2 lags | 0 | **+0.090 /s** | +0.64 % | −5.5 % | 4.57 and growing |
| M1 | 1 | −1.00 /s | +0.43 % | −3.1 % | 0.957 |
| M1 + M2 | 1 | −1.05 /s | +0.07 % | +0.12 % | 0.915 |

Findings:

- **F1 is the odd low-frequency behaviour.** Without M1 the plunge column of `A₀` is 6.5e-6
  where `Q(0)` has 6e-12: a negative aerodynamic spring on a free mode, a real positive
  root and a drift. M1 removes it at no cost.
- **F2 is real and M2 removes it.** The damping slope is 4 % wrong with M1 alone and the
  rebound peak 3 % wrong; with M2 both are below 0.2 % and the fit error rises from 0.60 to 0.64 %.
- **F3 does not apply to a finite wing.** `Im Q/k` of the Goland wing is −0.5586, −0.5580,
  −0.5561 at k = 0.001, 0.005, 0.01: a finite slope. Theodorsen's C(k) ([NACA-R-496]) has
  −7.0, −4.6, −1.7 at 0.001, 0.01, 0.1 (unbounded): on it M2 raises the largest error from
  0.044 to 0.38. M2 is right for the doublet lattice and wrong for two-dimensional strip data.
- **M3** is between M1 and M2 on the slope and doubles the fit error. Not used.
- **M4** drove roots to 280 and 15 600, or made three coincide: a smaller residual on the
  table and no usable state matrix. Not used; the user may give the roots.
- **F4** (slow drift from small roots): not seen. The smallest ZAERO root, 0.068, is a
  state at −(V/b)β = −7.4 /s; the slow root at −1.05 /s is the aircraft's own plunge damping.
- **The SOL 146 displacement of a free aircraft is not physical.** The Fourier method is
  periodic and has no f = 0 term, so its z returns to zero over the period: 0.4963 at
  9.15 s, where the state space holds 0.915 (0.915·(1 − 9.15/20) = 0.4964). Accelerations
  and loads agree. The gates below score acceleration; this goes to the gust guide.
- **F5, the gust column.** Fitted about GUST's X0 (5.6 m upstream) the error is 35 % with
  2 lags and 3.9 % with 4. About the wing with a pure delay, `A₂ᵍ = 0`: 4.5 % of the
  column with 4 lags, but the force history of the 1 − cos gust is within 0.4 % and the
  peak acceleration +0.22 %. An aircraft with a tail has no single `x_ref` (Q4).

## 5. Decisions (proposed)

| # | Decision |
|---|---|
| D1 | Roger's form, §3 Eq. 1; `A₀ = Q(0)` always (not an option); the slope constraint on by default, at sbeam's own evaluation of Q at k = 0.001 (not a table entry) |
| D2 | Lag roots: ZAERO's Eq. 8.6 from the table's largest k by default, 4 of them; or the user's list. Refused: a root ≤ 0, two equal roots, fewer table k than unknowns |
| D3 | Request: one sbeam bulk card `RFAFIT` (SB-2: no vendor defines it; checked against the QRG), fields NLAG, SLOPE (`YES`/`NO`), then optional roots. It needs `MODEXP` and `MKAERO1`; alone it is refused |
| D4 | Written into the modal export's OP4: `AHH0`, `AHH1`, `AHH2`, `EHH` (n × n·N_lag), `AHG0`, `AHG1`, `EHG` when the deck has `GUST`, and the monitor-load rows `ALH0`…`ELH`, `ALG0`…, `AMASS`; one set per Mach as `QHHL` blocks. `<stem>_rfa.csv`: Mach, b, roots, `x_ref`, the fit error of each matrix and the slope error |
| D5 | `sbeam.solver.rfa`: `fit_roger(...)` and `state_space(fit, velocity, q)` returning A, B, C, D (§3 Eq. 3–5). Public Python (`11_python_api.md`); no state matrix is written to a file, because it depends on V and q |
| D6 | A fit error above 5 % of an element's largest magnitude, or a state matrix asked for with a positive real aerodynamic-only root, warns with the element named. The report prints the errors |
| D7 | `20_theory/06_rational_function_fit.md` and a section of `10_export_schemas.md`; the free-aircraft displacement finding goes into `05d_sol146_gust.md` |

## 6. Gates

| # | Gate | Expected | Tolerance |
|---|---|---|---|
| G1 (R1) | `A₀ − Q(0)`; zero eigenvalues of A on the free-plunge aircraft at q = 6125 | 0; exactly 1 | 1e-12 relative; count |
| G1b | The same without M1 (test-only switch): explains the gate | a positive real root, 0.0175 /s | sign; 20 % |
| G2 (R2) | Slope of the fit against `Im Q(0.001)/0.001`, Goland | 4e-5 | < 1e-3 |
| G3 (R3) | Fit of Theodorsen's C(k), `A₀ = 1`, no slope constraint, 4 and 6 ZAERO roots, k to 2 | largest error 0.044, 0.020 | < 0.05, < 0.025 |
| G4 (R4) | Free-plunge aircraft, 1 − cos gust, state space with fitted gust column against SOL 146: peak and rebound acceleration; plunge velocity at 20 s; z(20 s) against SOL 146's z(9.15 s)/(1 − 9.15/20) | +0.22 %, +0.33 %; 0; 0.915 | 1 %; 1e-6; 1 % |
| G5 (R5) | Gust force history, fitted against inverse Fourier of the exact column | 0.4 % of peak | < 1 % |
| G6 | Goland flutter point from the eigenvalues of A against p-k with exact Q, and against Flaps' mesh-converged 149.375 m/s (flaps_env `docs/demo_results.md`, the #145 gate) | +0.09 % speed, −0.08 % frequency; −0.41 % | 0.5 %; 1 % |
| G7 | Monitor-load transfer function `C(iωI − A)⁻¹B + D` against SOL 146's `h_load`, V30 deck, root shear, bending and torque, 0.25 to 17 Hz | within the fit error | 2 % of each row's largest |
| G8 | OP4 round trip: matrices read back by pyNastran and the state matrix rebuilt from the file equals `state_space` | equal | 1e-12 |

## 7. Questions

| # | Question | Ruling (S. O'Meara, 2026-12-25) |
|---|---|---|
| Q1 | File contract: coefficients in the OP4 (D4), the consumer assembles A and B from §3? | **Yes**: sgear and Flaps both read the OP4 already; a state matrix per (V, q) would be a file per flight point |
| Q2 | Are the monitor-load rows wanted now (loads from a time simulation with a nonlinear control law), or modal forces only? | **Now**: on Roger's form the rows cost no extra states, and without them a time-domain run gives no loads |
| Q3 | Control-surface columns `Q_hc`: a control law needs them, and sbeam has no oscillating-surface downwash | **Their own issue after this one**; this note leaves the columns' place in the contract (the `AHC*` names) |
| Q4 | Gust column for an aircraft with a tail: one `x_ref` and more lags, one gust input per `CAERO1` group each with its own delay, or the hybrid (sbeam writes the exact gust force history) | **One delayed input per lifting surface** (zone), each fitted about its own mean chord point; to be confirmed by a gate on a wing-tail model before it is fixed |
| Q5 | Is Roger's state count acceptable (4 lags × n modes; 20 modes → 120 states), or is minimum state needed? | **Roger now**; minimum state only if sgear's run time shows the need |
| Q6 | A time-domain flutter check inside sbeam (eigenvalues of A over a speed sweep), or only as gate G6? | **Gate only in this item.** The developer wants a limited flutter solver shipped in sbeam (SOL 145, PK method): its own issue and design note, which also changes the scope line of `CLAUDE.md` |
