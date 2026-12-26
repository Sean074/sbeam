# CLAUDE.md

Process: sstandards P1 · profile solo
@docs/10_standard/00_process_standard_P1.md

This file holds what is true of sbeam only: rules and pointers. The process (rules 1–10,
closure tiers, git profile, close script) is the imported standard above. Status and
explanations live in `docs/`.

## Mission and scope

`sbeam` (Simple Beam FEA; **not** related to RAM SBeam) is a **NASTRAN/ZAERO-format beam
aeroelastic solver for aircraft loads** (#99): MSC NASTRAN and ZAERO are the reference for
every card, pyNastran the parse gate. It writes NASTRAN-style results and two reduced models:
a **modal model** (OP4 + Universal 55; consumer sgear) and **GAFs Q(k, M)** for flutter,
solved externally in Flaps (`Sean074/flaps_env`). On it `sbeam_tools` builds the FAR/CS-23
and -25 **loads process** (`docs/30_future/loads_process.md`).

- In scope: SOL 101, 103, 144 and 146 on Euler-Bernoulli CBAR models; SOL 145 by the PK method
  (a check; flutter clearance is solved in Flaps); transient maneuver loads; the route is
  **solver first, process second**.
- Out of scope: what does not serve the mission is parked in `docs/30_future/02_parked.md`.
- Order of work: GitHub milestones; map in `docs/30_future/00_backlog.md`.

## Architecture boundary

- **The solver reads a deck and writes results for the cases it is given. It never decides
  which cases exist, and it never reduces across runs.** `sbeam/` is the solver core:
  unit-neutral card fields, per-case physics, within-run envelopes.
- `sbeam_tools/{common,cases,report,viewer}` is the pre/post tooling and *may* know units,
  atmospheres and regulatory constants. It imports `sbeam`, never the reverse; `sbeam/`
  imports neither `streamlit` nor `plotly`. Guard: `tests/tools/test_import_boundary.py`.
- Inside `sbeam/`: solver → assembly → model → parser.
- No code link to sloads, sgear or Flaps: files only (the deck, OP4, Universal 55).

## Single sources

| What | Where |
|---|---|
| Supported cards: fields, defaults, validation | `docs/10_standard/02_card_reference.md` |
| Module and file structure; verification-case tables; known limitations | `docs/10_standard/00_program_overview.md` |
| Signs, axes, frames, reference points, units | `docs/10_standard/09_conventions.md` |
| Solver behaviour and outputs | `docs/10_standard/` guides `03`, `04`, `05a`–`05c` |
| Export schemas; public Python entry points | `10_export_schemas.md`; `11_python_api.md` |
| Differences from MSC NASTRAN and ZAERO | `docs/10_standard/12_deviation_register.md` |
| Equations; the sources this repository cites | `docs/20_theory/`; keys in `docs/20_theory/00_sources.md` |
| Pages the viewer and the wheel carry | `sbeam_tools/common/user_docs.py` |
| Release cut and review, as sbeam runs them | `docs/10_standard/08_release_process.md`; `07_code_review_process.md` |
| Gate values at each tag | `docs/90_record/verification/` (record) |

## Project rules

From `docs/50_reviews/2026-11-16_nastran_zaero_audit.md` §7 unless another source is named.

- **SB-1** Refuse input that is not acted on, on every input surface: executive control,
  case control, bulk data, PARAM, file structure. Each field of a vendor card is read,
  refused if non-blank, or documented as ignored with the reason.
- **SB-2** A vendor card name keeps the vendor layout; an sbeam extension takes a name and
  fields no vendor defines.
- **SB-3** A design note for a card or method opens with what MSC and ZAERO already do, cited.
- **SB-4** A vendor-named capability is gated on the vendor's printed number where the
  manuals print one.
- **SB-5** A defect class is listed from the external manual or an independent parser, not
  from sbeam's own code.
- **SB-6** A red CI run blocks the next item: read `gh run list` for the previous push
  before closing, and reproduce a failure on a `.venv` built from `uv.lock` (#54).
- **SB-7** GPWG is the mass and CG summary (Grid Point Weight Generator); OLOAD is the
  applied-load output request. They are not the same thing.

## Commands

Milestone branch: `release/X.Y.0`, merged to `main` with `git merge --no-ff`. A hotfix of a
released version is on `hotfix/vX.Y.Z`. Plain `python` is not on PATH: use `.venv/bin/`.

```bash
uv sync --locked --extra dev                           # .venv from uv.lock
.venv/bin/ruff check sbeam/ sbeam_tools/ tests/        # lint
.venv/bin/pyright                                      # types: 0 errors
.venv/bin/python -m pytest -q                          # the gate (about 12 minutes)
scripts/close.sh --slug <slug> --tier S <issue> "<Outcome sentence>"   # close one item
.venv/bin/sbeam <deck.bdf>                             # run a deck; writes the f06 beside it
```

## Deviations from P1

| ID | Check or clause | What this repository does | Reason |
|---|---|---|---|
| P-SB1 | §11 | CI runs Python 3.9, 3.11 and 3.12, and a pyNastran job on its own `compat` extra | 3.9 is the declared minimum (#54); pyNastran needs numpy < 2 (#83) |
| P-SB2 | §9, §10.6 | The wheel and the viewer carry `10_standard` pages and the verification archive; no book, no verification PDF, no distribution attached to the release; no generated card reference in `60_guide` | Shipped in v0.4.2 (#128, #133); waits for the shared release workflow and tools (sstandards #5, #6, #8) |
| P-SB3 | §10.1, §10.3, §10.5 | `00_INDEX.md` is written by hand; document classes and line budgets are not enforced | Waits for the shared dev tools (sstandards #5) |
| P-SB4 | §10.7 | Existing citations of the MSC and ZAERO manuals give PDF pages | To be converted to printed pages (#141) |
