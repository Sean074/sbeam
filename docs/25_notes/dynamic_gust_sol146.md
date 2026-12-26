# Dynamic gust loads: SOL 146, and the rational-function fit (#16)

**Status:** SHIPPED 2026-12-25 (SOL 146; the fit of §2 is #147; independent review P1 §8.2 done, its open findings in #148). AGREED 2026-12-25 (S. O'Meara; Q1–Q6 ruled in §7). PROPOSED 2026-12-25. Q4 outcome, 2026-12-25: **G6 is not met**. sbeam's stick BAH wing, free in plunge only, has elastic modes 2.454, 3.495, 8.703, 9.002 Hz against the 3.540, 4.643, 10.598, 14.873 Hz MSC prints for HA146: a different model. MSC's own needs `GENEL`, `CMASS2`, `CONM1`, `CELAS2` and `MPC` (#92); the developer ruled not to add them for this gate. Activates the gust items parked by
`dlm_rfa_flutter_gust.md` Q5; the 2026-07-05 proposal in git history is its starting text.

## 1. What MSC and ZAERO do (SB-3)

| | MSC NASTRAN SOL 146 | ZAERO |
|---|---|---|
| Domain | "MSC Nastran performs the primary analyses in the frequency domain"; time loads go through a Fourier transform and back ([MSC-AAUG-2021-3] p. 82). **No rational-function fit anywhere** | Three approaches: state space (fit of `Q_hh`, `Q_hc` and the gust column), frequency domain, hybrid (fit of `Q_hh` only, gust force by inverse Fourier). The frequency domain is the one "intended for … industrial gust loads analysis … where robustness and accurate dynamic loads … are of critical importance" ([ZAERO-TM-9-2] §10.2 p. 10-4) |
| Equation | `[−ω²M_hh + iωB_hh + (1+ig)K_hh − ½ρV²Q_hh(m,k)]u_h = P(ω)` (Eq. 2-183 p. 82) | Same in the frequency domain; singular at ω = 0 with rigid-body modes, which "does not affect the accuracy of the component loads" (p. 10-4) |
| Gust force | `Q_kj = S_kj·A_jj⁻¹`; downwash `w_j = cos γ_j·e^{−iω(x_j − x_0)/V}`; `P = q·w_g·PP(ω)·Q_hj·w_j` (Eq. 2-184, 2-185 p. 83): a one-dimensional gust | Gust column `Q_hg`; its phase "spiral … is difficult to be fitted" by a rational function (p. 10-4) |
| Discrete gust | `GUST` + `TLOAD1` + `TABLED1`, `FREQ1` (equal Δf), `TSTEP` for output times; a dummy `DAREA`; `DLOAD` required. Periodic: Δf ≤ 1/(T_pulse + T_decay) (p. 84; HA146A p. 646–648) | `DGUST` |
| Continuous | `S_j = \|H_ja\|²·S_a`; RMS and N₀ by trapezoid over the frequency set (Eq. 2-193, 2-199, 2-200 p. 86–88); `RANDPS`, `TABRNDG` (von Kármán, Dryden) or `TABRND1` | `CGUST` |
| Fit, where used | — | Roger or minimum-state; lag roots are user input, default Eq. 8.6; up to three constraints: `A₀ = Q(0)`, the slope `Im Q/k` at the smallest k (Eq. 8.14), the real part at one k (Eq. 8.15). "Imposing constraints … always increases the overall error" (§8.1 p. 8-6, 8-7). The frequency-domain solution is the reference the fit is tuned against (§9.6) |
| Damping | `SDAMP` + `TABDMP1`; not extrapolated beyond the table (p. 646) | — |
| Output | "There is no default output" (p. 646) | — |

## 2. The fit at k → 0: what goes wrong, checks, and ways to remove it

Roger's form is `Q(ik) ≈ A₀ + A₁(ik) + A₂(ik)² + Σₙ Aₙ₊₂·ik/(ik + bₙ)`. It is a Padé-type
approximant: Vepa's matrix Padé approximants are its origin, and [NASA-CR-172232] §2.3
p. 10 uses an [N, N] Padé approximant of the gust transfer function for the same purpose.
At k → 0 it gives `Q → A₀` and `dQ/d(ik) → A₁ + Σ Aₙ₊₂/bₙ`.

| # | Mechanism (**H** = hypothesis, *unverified*, to be shown by its gate) | Check (gate) |
|---|---|---|
| F1 | An unconstrained least-squares fit leaves `A₀ ≠ Q(0)`. Columns of `Q(0)` for rigid translation are exactly zero in sbeam (no incidence); the fit makes them non-zero, an aerodynamic spring on a free mode. ZAERO enforces the count of zero eigenvalues for this reason ([ZAERO-UM-9-2] release notes) | R1: `A₀ − Q(0)` exactly zero; the state matrix has as many zero eigenvalues as free translations, at every q |
| F2 | The damping slope `A₁ + Σ Aₙ₊₂/bₙ` is a sum of fitted terms that nearly cancel, so `Im Q/k` at low k (the rate derivatives: plunge damping, pitch damping) is wrong while the fit looks good at flutter frequencies | R2: slope against `Im Q(k₁)/k₁` from the doublet lattice at k₁ = 0.001, column by column |
| F3 **H** | The true `Q(ik)` is not analytic at k = 0 (Theodorsen's function has a `k ln k` term); no rational function has that, so the fit trades error between k = 0 and the first few k | R3: fit of Theodorsen's C(k) itself ([NACA-R-496]); the error against k, with and without constraints |
| F4 **H** | Small lag roots (ZAERO's default, Eq. 8.6, puts `b₁` at `0.07·k_max` for four lags) are slow aerodynamic states: a slow drift after a transient | R4: step and 1 − cos response of a free aircraft, state space against the frequency-domain route; drift at t = 10 × the gust length |
| F5 | The gust column carries `e^{−iω x/V}` and winds round the origin; a few lags cannot follow it ([ZAERO-TM-9-2] p. 10-4) | R5: gust force history, fitted against inverse Fourier |

| # | Way to remove it | Cost |
|---|---|---|
| M1 | Constrain `A₀ = Q(0)` (sbeam has the exact k = 0 block) | None: removes F1 |
| M2 | Also constrain the slope (ZAERO Eq. 8.14), from a tabulated k = 0.001 | Fit error rises elsewhere |
| M3 | Fit `[Q(ik) − Q(0)]/(ik)` instead of `Q`: the slope becomes the fitted function's own value at 0 | To be studied |
| M4 | Lag roots bounded below, or optimised; more table points near k = 0 with weights | More states, or a nonlinear fit |
| M5 | Hybrid: fit `Q_hh` only; gust force by inverse Fourier (ZAERO §10.5) | Removes F5; F1 to F4 remain |
| M6 | **No fit: the frequency domain** (MSC; ZAERO's recommended route) | Removes F1 to F5. No time-domain model: no nonlinear element, no control law |

## 3. Scope

| In (proposed) | Out |
|---|---|
| `SOL 146` on the modes of a `METHOD` subcase: frequency response to a one-dimensional vertical or lateral gust | Flutter; control systems; extra points; `K2PP`; applied dynamic loads other than gust (`RLOADi` with a real `DAREA`) |
| Gust column `Q_hj(M, k)` beside `Q_hh` | Two-dimensional (spanwise-varying) turbulence |
| Discrete gust by the Fourier method; continuous turbulence: RMS (Ā) and N₀ | Which gusts exist: the gradient sweep, `U_ds`, `F_g`, `U_σ` of CS 25.341 are written into decks by `sbeam_tools` (architecture boundary) |
| Loads at monitor points and section cuts, at every output time and as PSD | Phased or equal-probability design loads across monitors: see Q5 |
| Lateral gust on the fin (Q2). Correlation coefficients between monitor loads in turbulence (Q5) | The fit and the state space: issue #147, which takes §2 as its starting gates (Q1) |

Consumer: `sbeam_tools` `--gust dynamic` (`30_future/loads_process.md` §3), which refuses today naming #16.

## 4. What the existing code assumes, and what stops holding (rule 1)

| Assumption today | After #16 |
|---|---|
| `Q_hh(M, k)` is formed only for export, at the `MKAERO1` pairs | Also used inside the solver, interpolated in k to every analysis frequency |
| The only right-hand side of the unsteady chain is structural motion | A gust downwash drives `A*(k)⁻¹` directly; corrections (`WKK`, `AECORR`) apply to it as they do to motion |
| Modal damping exists only as `MANVR` `ZETA` | `SDAMP` and `TABDMP1` are read |
| Transient results come from time integration of quasi-steady aerodynamics (`MANVR`) | A second kind of time history, periodic, from an inverse transform. `MANVR` is unchanged |
| Net loads are summed from applied, aerodynamic and inertia forces (`transient_net_loads_elastic_inertia.md`) | The same sum, with complex amplitudes per frequency |
| Rigid-body modes for a free aircraft: geometric, mass-orthonormal (`20_theory/04_modal_model.md` §5) | Reused. ω = 0 is singular for free translations: handled per D5 |

## 5. Decisions (proposed)

| # | Decision | Why |
|---|---|---|
| D1 | The load path is the frequency domain, M6 | It is what MSC does and what ZAERO recommends for loads; F1 to F5 cannot occur |
| D2 | MSC's cards with MSC's layouts: `GUST`, `TLOAD1`, `TABLED1`, `DLOAD`, `DAREA` (dummy), `FREQ1`, `TSTEP`, `SDAMP`/`TABDMP1`, `RANDPS`, `TABRNDG`, `TABRND1`, `PARAM,Q`, `PARAM,MACH`. Every other field refused (SB-1, SB-2) | The deck runs in MSC; printed QRG pages go into the card reference with each card |
| D3 | `Q_hh` and `Q_hj` are computed at every analysis frequency, k = ω·REFC/(2V): no interpolation (Q3). The Mach number is `PARAM,MACH`. `MKAERO1` is not needed by SOL 146; if present it is checked and reported as not used by the response, and still drives the `MODEXP` export (deviation register) | MSC interpolates from the `MKAERO1` table (p. 83), which makes the answer depend on the k list. One kernel solve per frequency is affordable on a stick model |
| D4 | The gust downwash is evaluated at each box's ¾-chord control point, normal component of the gust velocity, Eq. 2-184 | MSC's equation; the kernel's own collocation point |
| D5 | ω = 0 is not solved with free modes: the Fourier sum starts at Δf and the mean is fixed by zero response before the gust | ZAERO's statement on the singularity; MSC's guideline 2 (p. 84) |
| D6 | Refused: a `TSTEP` window longer than 1/Δf; a gust still non-zero at the end of the period; `FREQ1` not from Δf in equal steps. Warned: response at the end of the period above 1 % of its peak | Wrap-around is silent otherwise (NASTRAN-95 D11-03-2A, issue #16) |
| D7 | No default output; monitor and section loads on request, as time histories or as Ā, N₀ and PSD | MSC p. 646 |
| D8 | Cross-PSDs between requested monitor loads are formed with the auto-PSDs; the f06 prints Ā, N₀ and the correlation coefficient ρ of each requested pair | Q5. The equal-probability ellipse itself (which pairs, `U_σ`) is `sbeam_tools`' |

## 6. Gates

| Gate | Case | Expected | Tol. | Independent source |
|---|---|---|---|---|
| G1 | Gust column, two-dimensional limit: AR 20 wing, M 0, sinusoidal gust; mid-span section lift | Sears: k 0.1 (0.821, −0.164); 0.4 (0.568, −0.085); 1.0 (0.369, +0.126); 2.0 (0.082, +0.268) | 5 % | [NASA-CR-172232] Table I p. 27 (Sears' values, copied there from Kemp 1952). The phase reference of the table is fixed when the gate is written |
| G2 | ω → 0 of the gust force on a restrained wing | The SOL 144 load for incidence w_g/V | 1e-9 | Steady chain: a different code path |
| G3 | Fourier round trip, q = 0: one-mode oscillator, 1 − cos force | Closed-form response | 0.5 % | Closed form |
| G4 | `TABRNDG` von Kármán and Dryden: ∫S df; Ā and N₀ of a one-mode system | σ²; `scipy.integrate.quad` | 0.5 % | Closed form; NASTRAN-95's formula (issue #16) |
| G5 | Refusals and the warning of D6 | Fire on D11-03-2A's pattern | exact | NASTRAN-95 demo |
| G6 | Vendor number: HA146C, BAH wing, M 0.62, plunge free | Root bending Ā = 20,501.9 in-lb, N₀ = 1.620235 Hz ([MSC-AAUG-2021-3] p. 681) | per Q4 | MSC, printed (SB-4) |
| G7 | Free aircraft, long 1 − cos gust (H ≫ chord): peak load factor | The quasi-steady `MANVR`-class result | 5 % | sbeam's own quasi-steady route: the operating-condition gate |
| G8 | Correlation of two monitor loads in turbulence: two loads made proportional by construction, and two that are in quadrature at one frequency | ρ = +1 (−1 with the sign reversed); ρ = 0 | 1e-9 | Definition: ρ = ∫Re S_xy df / (σ_x σ_y); the design ellipse of [ZAERO-TM-9-2] §11.3 p. 11-5 |
| — | R1–R5 of §2 are gates of #147, not of this item | | | |

## 7. Questions

| # | Question | Ruling (2026-12-25) |
|---|---|---|
| Q1 | The issue names "RFA state-space". With D1 the loads need no fit. Build it? | **Loads by the frequency domain. The fit is wanted**, for sgear, for time-domain flutter, and for loads and flutter with a nonlinear control law: issue #147 on this milestone, after #16, with its own design note. §2 stays here as the record of what it must check |
| Q2 | Is the lateral gust (on the fin; CS 25.341 lateral) in this item? | **Yes** |
| Q3 | `Q` at each analysis frequency: MSC's interpolation between `MKAERO1` points, or direct evaluation? | **Direct evaluation** (D3). MSC's guide says the matrices "must be interpolated" from the tabulated k (p. 83) and gives no reason; the reason offered here is computing cost (the aerodynamic matrix was the expensive step and a response needs hundreds of frequencies), which is an inference, *unverified*. The cost of interpolating is an answer that depends on the user's k list, with no message when the list is too coarse |
| Q4 | G6 needs MSC's BAH model (`GENEL`); sbeam's BAH is pyNastran's `bah_plane` | **Try first and report**, as G0 of #14. If the stick model does not reproduce MSC's plunge-free modes, G6 is recorded as not met and the other gates stand |
| Q5 | Correlation between monitor loads in turbulence | **Now** (D8, G8) |
| Q6 | `NASA-CR-172232` is not in the citation register | **Added** by Claude (sstandards #20, branch `sources`; the developer merges). Table I p. 27 was read from the page image: the values of G1 are as printed |
