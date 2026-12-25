# GAF export: MKAERO1, the Mach × k loop and `QHHL` in OP4 (#12)

**Status:** SHIPPED 2026-12-24 (#12; review findings in #143). AGREED 2026-12-24 (S. O'Meara; Q1–Q4 ruled in §7). Replaces the proposal of
2026-06-11, which is in git history; that text predates MODEXP (#100), the audit of
2026-11-16 and the Flaps conventions of 2026-11-22, and nothing of it was built.

Tier L. Named consumer: Flaps 2.3.4 through `flaps_env/docs/sbeam_handoff.md`; the DLM (#14)
supplies the k > 0 matrices to the machinery built here.

## 1. What MSC, ZAERO and Flaps already do

| Topic | Vendor behaviour | Source |
|---|---|---|
| Mach × k table | `MKAERO1`: fields 2–9 `m1…m8`, continuation fields 2–9 `k1…k8`. `mi` and `kj` are "Real > 0.0". Blank fields end the list, "and thus cannot be used for 0.0". All (mi, kj) combinations are used. The continuation is required. Several entries are permitted | `[MSC-QRG-2024-1]` MKAERO1, remarks 1–4, p. 2257 |
| Largest k | max kj below one quarter of the boxes on a representative chord, k < C/(4Δx) | same, remark 5 |
| Reference chord | `AERO`: ACSID, VELOCITY, REFC ("reference length for reduced frequency"), RHOREF, SYMXZ, SYMXY. Required; one entry. VELOCITY is used only in response analysis | `[MSC-QRG-2024-1]` AERO, remarks 1 and 5, p. 1118 |
| k = 0 | ZAERO: when every listed frequency is above zero the program adds k = 0, and "reduced frequency index = 1 is always assigned to k = 0.0". `MKAEROZ` MACH is "Real ≥ 0.0" | `[ZAERO-UM-9-2]` CPFACT remark 3, p. 4-123; MKAEROZ and its remark 8, p. 4-258, p. 4-262 |
| Getting Q out of MSC | No bulk or case-control request: a DMAP alter in SOL 145, `OUTPUT4 QHH//0/94` | pyNastran `models/aero/bah_plane/bah_plane_qhh.bdf` (a deck MSC ran) |
| What Flaps reads | OP4. A matrix whose name starts with `Q` is cut into n × n blocks `<name>1…N` in column order; it must be complex. Equation s²M + (1+id)K − q·A = 0, q = ρV²/2: MSC's QHH, no sign change. Its reduced frequency is rf = ω/V, so rf = k/b with b = REFC/2 | `[FLAPS-UM-2-3-4]` Eq. 2.2.5, §8.8, §8.12; `flaps_env/docs/formats.md` §GAF |

## 2. Scope

| In | Out, and where it goes |
|---|---|
| `MKAERO1` and `AERO` read in MSC's layout | `MKAERO2` (refused; no consumer) |
| One driver: Q_hh(M, k) for every pair of the table, on the mode set MODEXP exports | The k > 0 kernel: #14. Until it lands a pair with k > 0 is refused (D6) |
| k = 0 from the existing VLM | Flutter solution, `FLUTTER`, `FLFACT`: Flaps |
| `QHHL` (complex) added to MODEXP's `<stem>.op4`; new `<stem>_qhh.csv` | `KGG`, `MGG`, `KAA`, `MAA`, Matrix Market, `.mat`, `manifest.json`, the `EXPORT` command of the old proposal: no named consumer (rule 10); parked |
| | ZAERO's `QHHsiijj` names and `SAVE`/`ACQUIRE`: no ZAERO consumer; parked |
| | A `MACH` field on `WKK`: not MSC's layout; `AECORR` already carries its Mach (#72) |

## 3. Existing code this extends, and what stops holding

| Code | Assumption today | After #12 |
|---|---|---|
| `aero_model.build_aero_model(mach=…)`, `sol144_util.AeroCache` | One real steady AIC per Mach, built on demand | Holds. The driver asks the cache for each table Mach |
| `aero/coupling.build_qaa`, `build_gaf` | Real Q_aa, Q_hh = ΦᵀQ_aaΦ | Holds at k = 0. The driver takes the AIC from a per-(M, k) provider, so #14 adds a provider and changes no caller |
| `AECORR` WT2 ratio | Formed at the card's own MACH, applied at whatever Mach the model is built for | Holds, and now matters: one ratio is applied at every table Mach. Stated in the f06 (D7) |
| `results/modal_export.write_op4` | Every matrix is real, TYPE 2 | **Stops holding:** a complex TYPE 4 matrix is added |
| `modal_export.build_modal_model` | A free-free model's rigid modes are replaced by geometric vectors about the C.G. | Holds. Q is projected on this exported Φ, never on `Sol103Result.phi_free` (D4) |
| `main.py`, SOL 103 | Builds no aerodynamic model | **Stops holding** for a MODEXP subcase of a deck with `MKAERO1` |
| Parser | `AERO` and `MKAERO1` are unknown cards and refused | Read |

## 4. Theory and conventions

| Item | Statement | Source |
|---|---|---|
| Q_hh | Q_hh(M, k) = Φᵀ G_loadᵀ S A⁻¹(M, k) D G_slope Φ on the a-set; at k = 0 this is `build_gaf(build_qaa(...))` unchanged | `docs/20_theory/01_aeroelastics_theory.md` (GAF derivation) |
| Sign | q·Q_hh adds to the right-hand side: (K − q·Q)u = f in sbeam, −q·A in Flaps. No sign change, no transpose | `[FLAPS-UM-2-3-4]` Eq. 2.2.5 |
| Reduced frequency | k = ω·REFC/(2V); the csv gives rf = k/b, b = REFC/2, in the deck's length unit | `[MSC-QRG-2024-1]` AERO p. 1118; `formats.md` §GAF |
| Block order | Each distinct Mach in the order it first appears on the cards; within a Mach, k = 0 first, then its k values in card and field order. `<stem>_qhh.csv` is the authority for the order | D5; `[ZAERO-UM-9-2]` MKAEROZ remark 8, p. 4-262 (index 1 is k = 0). `sbeam_handoff.md` §Files item 1 states the table's pairs only and is to be revised |
| Units | The deck's own. No conversion | `10_export_schemas.md` §7 |

## 5. Decisions

| # | Decision | Reason |
|---|---|---|
| D1 | `MKAERO1` in MSC's layout exactly: continuation required, k > 0, blank ends a list, every combination, several cards. A repeated (M, k) pair across cards is refused by name | SB-2. MSC's handling of a repeat is not in the QRG, and two identical blocks would give Flaps a singular interpolation table (rule 9) |
| D2 | Mach range 0 ≤ M < 1. M = 0 is a registered deviation from "Real > 0.0" | The VLM is exact at M = 0; ZAERO allows it; MSC itself ran `bah_plane.bdf` with m1 = 0. M ≥ 1 is refused as today |
| D3 | `AERO` is read: REFC used; ACSID must be blank or 0; SYMXZ and SYMXY must be blank or 0 (sbeam is full-span); VELOCITY and RHOREF are read and not used, documented as such. A deck may carry `AERO` and `AEROS`; their REFC must agree | SB-1. VELOCITY and RHOREF belong to the flutter solution, which is Flaps'. MSC requires RHOREF, so refusing it would refuse every MSC deck |
| D4 | The request is the existing `MODEXP` in a SOL 103 subcase: when the deck has `MKAERO1`, the OP4 gains `QHHL` and the csv is written. `MKAERO1` in a deck with no MODEXP subcase is refused. No new command | The modes and Q must share one Φ, and MODEXP already owns that Φ. MSC has no command to copy |
| D5 | k = 0 is always computed (ZAERO's rule) and **written**: for each Mach, `QHHL` holds the k = 0 block, then the table's k values. The block is complex with a zero imaginary part. Registered as a deviation: MSC's `QHHL` has no k = 0 block | Ruled Q2. That MSC cannot take k = 0 is a limitation of NASTRAN's card, not of the aerodynamics; Flaps gets the exact steady matrix for divergence and as the low end of its interpolation. #14 anchors its kernel to the same matrix |
| D6 | Until #14, a table pair with k > 0 stops the run: "MKAERO1 k = … needs the doublet-lattice kernel (#14)". The deck parses and cross-parses | SB-1: no k is skipped. Consequence: no MSC-legal deck writes `QHHL` before #14, since MSC requires at least one k > 0; the gates of §6 run on the driver (Q1) |
| D7 | Corrections (`WKK`, `AECORR`) apply at every table Mach as `build_aero_model` applies them. The f06 lists, per Mach, each correction card and the Mach its ratio was formed at | A flutter engineer must see a ratio formed at M 0.6 applied at M 0.8 |
| D8 | `QHHL`: one complex double matrix, n × n·N, N = the table's pairs plus one k = 0 block per Mach, written by `write_op4`. `<stem>_qhh.csv`: `block, mach, k, rf, b`. The real matrices keep their names; no real matrix is named `Q…` | `sbeam_handoff.md`; a real `Q…` matrix crashes Flaps |
| D9 | The complex OP4 record layout is taken from the MSC-written `QHHL` of `flaps_env/work/demo/ha145b.op4` and proved by pyNastran reading it back | The same route as #100. No OUTPUT4 specification is cited from memory (rule 8) |
| D10 | k above C/(4Δx) of any CAERO1 is a warning naming the panel, not a refusal | MSC states it as "should" (remark 5) |

## 6. Gates

| # | Gate | Expected | Tolerance | Reference |
|---|---|---|---|---|
| G1 | QRG's example card `MKAERO1 .1 .7` / `.3 .6 1.0` | 6 pairs: (0.1, 0.3), (0.1, 0.6), (0.1, 1.0), (0.7, 0.3), (0.7, 0.6), (0.7, 1.0) | exact | `[MSC-QRG-2024-1]` p. 2257; pyNastran reads the same pairs (compat job) |
| G2 | Refusals: no continuation; k = 0.0 written; M ≥ 1; repeated pair; `MKAERO1` without MODEXP; `AERO` with SYMXZ = 1; REFC of `AERO` and `AEROS` differ; k > 0 before #14 | error naming the card and field | exact text | QRG remarks 1 and 3; D1–D6 |
| G3 | HA144A full-span, M 0.9, k = 0: the rigid heave and pitch columns of Q_hh give the rigid-airplane derivatives | C_Zα = 5.071, C_Mα = −2.871 | that of `tests/aero/test_ha144a_rigid_derivs.py` | `[DTIC-ADA370433]` Table 3.1.1 (MSC's values). The independent gate (rule 2) |
| G4 | Same deck: Q_hh(M 0.9, 0) from the driver against `Sol144Result.q_hh` of the SOL 144 ROM path | equal | rel 1e-12 | None: two routes in sbeam. Proves one Φ and one reduction |
| G4b | Block order for two cards that share a Mach: the csv and the matrix columns | per Mach k = 0 first, then card order; the k = 0 block's imaginary part is zero | exact | D5 |
| G5 | Three Machs in one run: K_hh, M_hh and Φ identical before and after the loop; each Q_hh(M) equals a single-Mach run | equal | exact / rel 1e-12 | None: basis-consistency guard |
| G6 | A known complex n × n·N matrix through `write_op4`, read by pyNastran | every term | 1e-15 rel; no reader warning | pyNastran 1.4.1 (compat job) |
| G7 | Decks without `MKAERO1` | every existing OP4, csv and f06 byte-identical | exact | None: regression |
| — | Goland through Flaps, within 1 % of Flaps' own `fem+dlm` | 170.72 m/s, 9.820 Hz | 1 % | `sbeam_handoff.md`. **#14's gate, not this item's.** It is also the first measurement of Flaps `pz` with an rf = 0 block (D5): if `pz` refuses rf = 0, the generated `pz` line leaves the block out and the file keeps it |

## 7. Questions

Ruled 2026-12-24 by S. O'Meara.

| # | Question | Ruling |
|---|---|---|
| Q1 | D6 leaves #12 with no deck that writes `QHHL` until #14. Accept that, or fold #12 into #14 as its phase D0? | **Keep #12 separate.** Card, driver and writer with their own vendor gate (G3); the DLM change is then the kernel alone |
| Q2 | Should the k = 0 block be written to `QHHL`? | **Yes.** The output that goes to Flaps carries k = 0; its absence from MSC's table is a limitation of NASTRAN (D5). The handoff in flaps_env is revised to match, and whether `pz` accepts rf = 0 is measured with #14's Goland gate |
| Q3 | Accept M = 0 against the QRG's "Real > 0.0"? | **Yes**, as a registered deviation (D2) |
| Q4 | `AERO` and `AEROS` with different REFC in one deck | **Refuse the deck** (D3) |
