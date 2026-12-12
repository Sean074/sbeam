# sstandards process standard -- P1

How work moves in every repository of the loads tool chain. Normative.

## 0. How this standard works

- **0.1** **Vendored, never fetched.** A repository copies this file, unedited, to
  `docs/10_standard/00_process_standard_P1.md` and imports it from `CLAUDE.md` by
  that path after an `@`. It copies the conformance test and its manifest into `tests/`.
- **0.2** **Versions.** A change to a requirement is a new process issue (P2, P3).
  A fix to a template or to the conformance test that changes no requirement is
  P1.1, P1.2; the manifest states which. An issued text is never edited in place.
- **0.3** **Deviations.** A repository may differ from this standard only by a row in
  the deviations register of its `CLAUDE.md` (§1.4). Nothing else overrides this text.

## 1. The CLAUDE.md contract

- **1.1** `CLAUDE.md` holds what is true of this repository only. It restates nothing
  from this standard. Status, counts and feature lists live in `docs/`.
- **1.2** Within the first ten lines it declares the process and the git profile:
  `Process: sstandards P1 · profile solo` (or `handoff`).
- **1.3** Its second-level sections are these, in this order, and no others:

| Section | Holds |
|---|---|
| Mission and scope | What the tool is for, what is out of scope, where the order of work is |
| Architecture boundary | What may import or read what, and the guard test |
| Single sources | A table: what, and the one place that owns it |
| Project rules (optional) | Rules of this repository only, numbered after its letter (`SL-1`) |
| Commands | Environment, gate, the close script, the commands a session needs |
| Deviations from P1 | The register (§1.4), or the one word `None.` |

- **1.4** The register is a table with the columns ID, check or clause, what
  this repository does, reason. The ID is `P-<letters><n>`. The second column
  holds only conformance checks (`C6`) and clauses of this standard (`§4.2`).
- **1.5** `CLAUDE.md` is at most **100 lines**, imports nothing but the standard,
  and is the only rules file: none in `.claude/rules/` or at `.claude/CLAUDE.md`.

## 2. Rules

1. **Design note before code.** New physics, a new capability, or a schema or
   contract change starts with a design note (§7), agreed before implementation.
   When it extends existing code, the note lists that code's assumptions and
   says which stop holding.
2. **Benchmark-first done.** A physics change is done when an end-to-end number
   from an independent source (closed form, printed oracle, reference program)
   passes in CI, written with the feature. A printed oracle has an independent
   physics closure beside it. Gates that prove only consistency are not enough:
   one gate sits at the real operating condition, scored outside the code under test.
3. **Make it structural.** A cross-cutting convention gets one code owner plus a
   guard test the first time it is needed, never a prose rule alone.
4. **Generalize on first find.** A defect fix sweeps the whole defect class in
   the same change and adds a guard where feasible. The class is the broken
   assumption, not the function it was found in.
5. **Findings are filed with bodies.** A review finding becomes an issue with a
   body in the session that raised it. A list of names is not a finding. Findings
   below rule 6's bar go into one collector issue per review. No new ID series.
6. **Effect against error bar.** A fidelity item is ranked only if its stated
   effect on a delivered result exceeds the base method's own uncertainty; below
   that it is parked with the number that parks it. A defect with a first-order
   effect on shipped content outranks every fidelity item.
7. **Explain before you gate.** A gate that asserts a non-zero effect needs an
   independent prediction of its size. Output quoted in a document is checked
   against the case's invariants first.
8. **Never derive an equation from memory.** Cite the source and page in the
   code and in the test. A rule stated from memory is labelled *unverified* and
   justifies no gate, no refusal and no statement in a standard document.
9. **Never return a guess.** Raise an error that names the offending field;
   never a silent NaN, a default, or a skipped input.
10. **No speculative features.** Nothing is built without a named consumer or a
    named validation target.

## 3. Closure tiers

- **3.1** An item is closed in the session that finishes it, in one commit that
  carries what its tier requires (a design note is committed earlier, §7.2).
  Closure is never batched or deferred.

| Tier | Applies to | Required |
|---|---|---|
| **S** | Fix, hygiene, documents; no change in behaviour | One fragment `changes/<slug>.<type>.md`: one bullet of at most 60 words |
| **M** | A change in the behaviour of an existing capability | S + the affected standard-document sections; generated documents regenerated |
| **L** | New physics or capability, a schema or contract change | M + the source citation + a design note agreed first (§7) |

- **3.2** `<type>` is `added`, `changed`, `fixed`, `removed` or `breaking`. The
  changelog is built from the fragments at the release cut and never edited by hand.
- **3.3** There is no history entry at any tier. Every closure asks one question:
  *does a reader of the code today need this?* If yes, it goes to `10_standard` or
  `20_theory` in the present tense. If no, the fragment's sentence is all that is written.

## 4. Git profiles

- **4.1** **Solo.** Claude commits, tags and branches locally and verifies each with
  `git log` and `git status`; an item's closing commit is the close script's (§5).
  Claude pushes a milestone branch when the stop hook asks: fast-forward only,
  never forced. That push and the close script's are its only unasked remote writes.
- **4.2** **Handoff.** The developer is the author of record. Claude runs read-only
  git and gh freely. Every command that changes a repository, a remote or GitHub
  (a chained command if any part does; a script that runs one) is the developer's,
  unless they ask for that specific action: Claude offers one command, stops, and
  waits for the pasted output before offering the next.
- **4.3** In both profiles: published history is never rewritten; a milestone's
  commits reach the default branch unsquashed; the milestone branch name and the
  merge method are stated in `CLAUDE.md` under Commands.

## 5. The close script

- **5.1** Every item closes through `scripts/close.sh`, never by hand-run equivalents.
  Under *solo* Claude runs it; under *handoff* the developer does.
- **5.2** **Preflight: nothing changes until every check passes.** Not on the default
  branch; exactly one fragment for the slug, within §3's limit; the commit subject,
  suffix included, at most 100 characters; the issue open; the remote branch not
  ahead of the local one; work to commit, or the closing commit itself unpushed.
- **5.3** **Then, in order:** the gate (lint, types, tests: the commands of
  `CLAUDE.md`); one commit, subject an outcome sentence plus `(#N, tier S|M|L)`,
  which also removes the item's backlog row where the backlog has rows; the
  push; `gh issue close N` with a comment naming the commit; a check that the
  tree is clean, the remote has the commit and the issue is closed.
- **5.4** `--dry-run` prints the sequence and changes nothing. The script stops at
  the first failure and prints the recovery. An issue is closed explicitly:
  `Closes #N` in a commit or pull request is never relied on and never written.

## 6. Issues, milestones and branches

- **6.1** Every open item is a GitHub issue whose body states the problem, the
  acceptance test and the tier (label `tier:S`, `tier:M` or `tier:L`). A backlog
  file is a generated view of the issues or a milestone map; nobody edits a row by hand.
- **6.2** A milestone is a release; an item with no milestone is parked with its reason.
- **6.3** One branch per milestone, cut from the default branch. Every item of the
  milestone is committed directly on it. No per-item branch or pull request while
  the repository has one collaborator.

## 7. Design notes

- **7.1** A design note is its tables, at most about 150 lines: a **Status** line
  (PROPOSED, AGREED, SHIPPED, each dated, with who ruled); **Scope**, and what is
  out; **Theory and conventions** (each equation's source and page); **Decisions**;
  **Gates** with expected numbers and tolerances; **Questions**, ruled in place.
- **7.2** It is agreed in chat, then committed on its own before the implementation.
- **7.3** It lives in `docs/25_notes/` whatever its status. After AGREED only its
  status line changes: a shipped note is still the authority for what it decided.

## 8. Done, and independent review

- **8.1** An item is done when the gate is green on the closing commit, the tier's
  artefacts are in that commit, and the issue is closed with the commit named.
- **8.2** **Tier L is reviewed independently before it closes.** The reviewer has not
  seen the implementation session. It is given the design note and the result
  and checks the result against the note's gate numbers. Its findings follow
  rule 5. A fresh agent session meets this; the implementing session does not.
- **8.3** Severities: `[CRITICAL]` a wrong answer delivered; `[MAJOR]` a wrong
  answer possible, or a standard broken; `[MINOR]`; `[NIT]`.

## 9. Release cut

A release is cut when, and only when: the milestone has no open issue; no
`[CRITICAL]` or `[MAJOR]` finding is open; the full gate is green in CI on the
milestone branch. The cut then builds the changelog from the fragments, bumps
the version, archives the verification record under `docs/90_record/verification/`,
merges to the default branch unsquashed, tags from it, attaches the built
distribution to the GitHub release, publishes the book and the verification
PDF (§10.6) and closes the milestone.

## 10. Documentation

- **10.1** **Tree.** The top level of `docs/` holds only these. A figure sits in a
  `figures/` folder inside the entry that uses it.

| Entry | Holds |
|---|---|
| `00_INDEX.md` | The map, generated, with each standard document's lines against its budget |
| `10_standard/` | For the developer: present-tense truth that tracks the code |
| `20_theory/` | For developer and user: equations, the sources document (§10.7), approved corrections |
| `25_notes/` | Design notes (§7) |
| `30_future/` | Backlog (generated), parked items, plans of record |
| `50_reviews/` | Dated reviews; their findings live in issues |
| `60_guide/` | For the user: quickstart, tutorials, worked examples, generated input reference and validation status |
| `90_record/` | Changelog, archived history, verification archive per tag: what was true on a date |

- **10.2** Current truth is `10_standard`, `20_theory` and `25_notes`. `90_record` is
  read only to answer *when* or *why did this change*, never *how does this work*.
- **10.3** **Classes.** Every Markdown file under `docs/` is exactly one of three.
  *Standard*: written by hand, in the present tense. *Generated*: its first lines
  name the generator, and a guard test fails when it is stale. *Record*: frozen:
  an AGREED design note (§7.3), a dated review, a vendored copy, and all of
  `90_record`, where a generated file archived at a tag becomes a record.
- **10.4** **Owner, not copy.** A standard document points at the owner of a value
  and never copies it: no version, count or percentage that code or a generated
  document holds, and no status or validation result, which belong in generated
  documents and their archived records. A doc-currency test guards this.
- **10.5** **Budget.** Every standard document has a line budget, set by the
  repository and shown in the index. A document over budget is settled before the
  release cut: §3.3's question is asked of its text, and what fails it moves to
  `90_record`. Raising a budget needs its reason in the same commit.
- **10.6** **Delivery.** `60_guide` and `20_theory` are published; no other entry
  of `docs/` is. The release cut builds them into the *book*, published on the project's
  documentation site under the tag and as `latest`; GitHub Pages mirrors it for a
  public repository. `60_guide`, and only it, also ships inside the distribution,
  where the program can show it. The cut also builds a PDF of the verification
  record and attaches it to the GitHub release.
- **10.7** **Citations.** A source is cited by its key in the sstandards citation
  register, then section, equation and printed page, never the page of a PDF:
  `[ROSKAM-PT5] Eq. 5.7 p. 69`. A key is upper-case letters and digits in groups
  joined by hyphens: a report's own number (`NASA-TP-1863`), a regulation's part
  (`CS-25`, the amendment given at the citation), otherwise the first author and
  the year or part. Keys are never renamed or reused; a source missing from the
  register is added there first. `20_theory/00_sources.md` lists the keys the
  repository cites and names the file of its approved corrections; it holds no
  bibliographic data. A local name it maps to a key (*Reference 1*) is a valid
  citation. The register is vendored beside it as `01_citation_register.md`.

## 11. Environment

uv in every repository: `uv.lock` is committed and `uv sync --locked` builds
`.venv`. One interpreter per repository; the CI workflow is the authority for which.

## 12. Conformance

A repository complies when the vendored test passes. A check that fails passes
only when a register row names it (§1.4); the test then reports it as skipped.
C2, C3 and C4 cannot be registered. The checks do not reach §10.3 to §10.7: a
repository that does not yet meet one of those clauses registers it by number.

- **C1** `CLAUDE.md` has the sections of §1.3, in order, and no others.
- **C2** `CLAUDE.md` is within the budget of §1.5: lines, one import, no other rules file.
- **C3** `CLAUDE.md` declares the process and a profile (§1.2).
- **C4** The standard, vendored (§0.1), matches the manifest hash and is imported.
- **C5** `scripts/close.sh` exists and is executable, as git records it (§5).
- **C6** `docs/` exists and its top level is within §10.1.
- **C7** `changes/README.md` and `uv.lock` exist (§3, §11).
