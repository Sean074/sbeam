# Release Process — sbeam FEA Application

How sbeam versions, validates and cuts a release. Issues, milestones, branches, the
closure tiers, the close script and the conditions of a release cut are the process
standard (`00_process_standard_P1.md` §3 to §6, §9); this guide holds what sbeam adds.
Practices marked *(sloads)* were adopted from the sloads project after its 2026-08/09
review cycle: each is a failure mode sloads hit and fixed.

---

## 1. Version Numbering

sbeam uses **semantic versioning**: `MAJOR.MINOR.PATCH`

| Component | When to increment |
|---|---|
| `MAJOR` | Breaking change to the BDF input format, case control syntax, f06 output format, or the exported CSV / load-BDF schemas (`10_export_schemas.md`) |
| `MINOR` | A milestone completes (§2) — new BDF card support, new solver (SOL), new viewer capability |
| `PATCH` | Hotfix to a released version that does not change the public interface (§6) |
| `X.Y.0-beta.N` | Interim regression baseline cut on a release branch mid-milestone (§2) |

The current version is recorded in `pyproject.toml` under `version =`. Never publish an
unversioned build.

**Before 1.0.0** (SemVer §4: `0.y.z` makes no stability promise), a breaking change to the
f06 layout, the exported CSV / load-BDF schemas, or the BDF/case-control syntax ships in the next **MINOR** release and is listed
under a **Breaking changes** heading in the changelog; the `MAJOR` rule above applies from
the v1.0.0 interface-stability promise onward (decided 2026-10-02 with #21, D4).

---

## 2. What Constitutes a Release (milestone model, 2026-09-05)

**Releases are milestone-driven.** Each planned release is a GitHub **milestone**
(`v0.3.0`, `v0.4.0`, …) whose issues define its scope; the authoritative milestone map
(definition of done per release, ladder to 1.0.0) is `docs/30_future/00_backlog.md`.
A MINOR release is cut when — and only when — its milestone's issues are all closed and
the §3 gate passes.

**Interim baselines (replaces the 2026-08-04 R13 minor-bump cadence):** the
release-small-and-often principle survives as **pre-release tags on the release branch**.
When ~1 month has passed since the last tag or ~5 issues have closed — whichever comes
first — and the §3 gate passes, tag `vX.Y.0-beta.N` on `release/X.Y.0` (annotated tag, no
GitHub Release needed, no verification archive). Unreleased work must never go
untagged past roughly a month: unreleased work has no regression baseline (the pre-2026-08
tagless precedent stands as the caution).

Do not cut any tag for documentation-only changes.

## 2a. Milestones, issues and branches (2026-09-05)

**Issues** (standard §6.1) carry, besides the tier label, the mission tag
(`mission:E`/`mission:V`), the kind (`defect`, `physics` = design note before code,
`decision` = carries a convention-decision checklist) and `opportunistic` (small, no
milestone). `docs/30_future/00_backlog.md` holds the mission and milestone map only;
`docs/30_future/02_parked.md` keeps unscheduled ideas **out** of the tracker: activating a
parked item means opening an issue and deleting the parked entry.

**The milestone branch** (standard §6.3) is `release/X.Y.0`, cut from `main` when the
milestone opens.

**Closing an item** (standard §3, §5):

```bash
scripts/close.sh --slug <slug> --tier S|M|L <issue> "<Outcome sentence>"
```

The item's work is left uncommitted with its one fragment (`changes/README.md`). The
gate the script runs is ruff, pyright and the whole suite, about 12 minutes; after a gate
run by hand on the same tree, `--skip-gate` and say so in `--body`.

**Milestone end:** §3 gate on the branch → merge to `main` locally with a merge commit
(`git merge --no-ff release/X.Y.0` — **never squash**: the per-item commits are the
record *(sloads)*) → §4 cut → close the milestone on GitHub → delete the release branch →
open the next milestone's branch.

**CI runs on release and hotfix branches** (`.github/workflows/ci.yml` triggers on push to
`main`, `release/**` **and** `hotfix/**`): the full ruff → pyright → pytest matrix, same as `main`, plus the
`compat` job (pyNastran cross-parse of every repo deck, #83, the `compat` extra). Without
this the beta gate would be unverifiable — a branch CI never sees is a branch no gate
covers *(the sloads CI-shape lesson; sbeam runs the full matrix on every push, with no
fast/full split)*. **A red run blocks the next item** (#54: pyright failed
for 13 pushes, so pytest never ran in CI, while the drifted local `.venv` showed only
noise). Check `gh run list` for the previous push before closing an item, and reproduce
failures on a `.venv` built by `uv sync --locked --extra dev`, not a drifted one.

---

## 3. Pre-Release Gate (slim, 2026-08-04)

The gate is **deliberately small and bounded** — documentation consistency is enforced
per-change by the closure tiers of the standard (§3), not re-audited at release
time. Each item is a hard gate (for a `-beta.N` tag, the first two items suffice):

- [ ] **CI green:** `ruff` + `pyright` + full `pytest tests/ -v` — zero failures, zero
  errors, no `skip`/`xfail` without a documented reason in an open issue. The closed-form
  verification cases (≤ 0.1% tolerance), the VAL2 shipped-deck gates, and the coordinate
  regression tests are all part of the suite and pass with it (authoritative case tables:
  `00_program_overview.md`).
- [ ] **No open `[CRITICAL]`/`[MAJOR]` review findings** (see `07_code_review_process.md`).
- [ ] **Milestone empty:** every issue on the milestone is closed (spot-check the
  milestone page, not an audit).
- [ ] **Deviation register reviewed** (`12_deviation_register.md`, #95): for every card or
  case-control command touched in the milestone, its rows say what the code now does, and
  every row marked *defect* names an open issue. List the touched cards from the milestone's
  closed issues, not from memory. The sample-deck `$ COMPAT:` tags need no review here:
  CI holds them (`tests/docs/test_sample_compat_tags.py`, and the `compat` job).
- [ ] **Changelog built** for this version from the fragments (§4 step 2).
- [ ] **Viewer smoke test** — only if viewer code changed since the last tag: app starts,
  a representative model loads/solves/displays. *(From v0.4.0 on, the scripted GUI
  journey test in CI is the first line and this hand walk is the second — see issue #11.)*

---

## 4. Cutting the Release

Steps 1–2 are commits on the release branch; step 3 happens after the merge to `main`.

### Step 1 — Bump the version

Update the version string in `pyproject.toml`:

```toml
[project]
version = "X.Y.Z"
```

Commit with message: `Bump version to X.Y.Z`

### Step 2 — Update the changelog

```bash
.venv/bin/python scripts/build_changelog.py X.Y.Z
```

writes one dated section from the fragments in `changes/`, grouped by type, above the
newest release, and deletes the fragments. `--dry-run` prints the section. The changelog
is never edited by hand. Commit with message: `Cut the X.Y.Z changelog`.

### Step 3 — Merge, tag, release

Merge the release branch into `main` (`--no-ff`, §2a), then:

```bash
git tag -a vX.Y.Z -m "Release vX.Y.Z"
```

The user pushes `main` and the tag:

```bash
git push origin main vX.Y.Z
```

Then create a GitHub Release from the tag with the changelog entry (or a curated summary
linking it) as the release body, close the milestone, and delete the release branch.

### Step 4 — Archive verification results

Create `docs/90_record/verification/vX.Y.Z.md` recording the numerical output of the closed-form
verification cases run against the release tag (pasting the CI verification-test output is
sufficient). This provides a permanent regression baseline for future releases.

---

## 5. Post-Release Steps

- [ ] The GitHub milestone is closed and empty; any deliberately-deferred issue is moved
  to the next milestone (with a comment saying why), never left on a closed one.
- [ ] Update `docs/30_future/00_backlog.md` — milestone map row updated (tag + date);
  file any new defects found in final testing as issues.
- [ ] Open the next milestone's `release/X.Y.0` branch (§2a).
- [ ] If the release introduced any new BDF cards or solver types, confirm they appear in
  `docs/10_standard/02_card_reference.md` (supported-card list) and
  `docs/10_standard/00_program_overview.md` (solver types). The per-change Tier M/L closure
  should already have done this; never copy the list into `CLAUDE.md`.

---

## 6. Hotfix Process

A hotfix is a `PATCH` release that corrects a critical defect in a **released** version.
A defect found mid-milestone in unreleased work is **not** a hotfix — it is the next
issue on the release branch *(sloads)*.

1. Branch from the release tag: `git checkout -b hotfix/vX.Y.Z+1 vX.Y.Z`
2. Apply the minimal fix — **no new features**, no refactoring.
3. Run the full pre-release checklist (§3), focusing on the affected subsystem.
4. Close the fix with `scripts/close.sh` (its fragment is the record), bump to
   `X.Y.Z+1`, build the changelog, tag, and release.
5. Merge the fix back to `main`: `git cherry-pick <fix-commit>` or `git merge hotfix/...`.
6. **Immediately merge `main` back into the open release branch**
   (`git checkout release/X.Y.0 && git merge main`) before the next item — this is the
   only path that puts a commit on `main` mid-milestone, and deferring the sync is where
   divergence bites *(sloads, corrected at their 0.7.2 cut)*.

---

## 7. Release Artefacts

| Artefact | Location | Notes |
|---|---|---|
| Source tag | `git tag vX.Y.Z` (or `vX.Y.0-beta.N`) | Permanent point-in-time reference |
| Changelog entry | `docs/90_record/CHANGELOG.md` | Human-readable summary |
| Verification record | `docs/90_record/verification/vX.Y.Z.md` | Numerical regression baseline (full releases only) |
| GitHub Release | GitHub UI | Links tag + release notes (full releases only) |
| Closed milestone | GitHub UI | The release's issue-level record |

sbeam is not published to PyPI; distribution is via git clone or zip archive from the GitHub release page.

---

## Appendix — sloads practices reviewed and *not* adopted (2026-09-05)

Recorded so their absence is a decision, not an oversight; revisit at the first second
collaborator. Changelog fragments and the scripted close, once listed here, are adopted
with process standard P1 (#135):

- **Branch protection + PR-only `main`, process-conformance guard tests** (branch-
  protection snapshot asserted by pytest, backlog↔issue drift checks): sbeam's `main` is
  unprotected and its backlog file no longer duplicates issue state, so there is nothing
  to guard yet.
- **Docs-only fast gate**: sbeam's full suite is ~3 min in CI; scaling the gate to the
  change set isn't worth the predicate.
- **Version single-sourcing in `_version.py`** (sloads' stale-`importlib.metadata`-stamp
  bug): sbeam stamps no version into its outputs today. If an f06/report provenance
  stamp is ever added, read the version from source, not install metadata.
