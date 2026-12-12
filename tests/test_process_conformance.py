"""Conformance test for the sstandards process standard, P1 (standard §12).

Vendored: copy this file and ``process_p1_manifest.json`` together into the
repository's ``tests/``. Copy them; never import or fetch them. Do not edit
either: a repository that differs from P1 says so in the deviations register of
its ``CLAUDE.md`` (standard §1.4), and the check that fails is then reported as
skipped with the register row's ID. The checks the manifest lists as fixed
cannot be registered. sstandards publishes the SHA-256 of both files in
``process/conformance/SHA256SUMS``.

Standard library and pytest only.
"""

from __future__ import annotations

import hashlib
import json
import os
import pathlib
import re
import subprocess

import pytest

HERE = pathlib.Path(__file__).resolve().parent
MANIFEST_PATH = HERE / "process_p1_manifest.json"
MANIFEST = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
# The manifest this test was issued with. Written by sstandards, never by hand.
MANIFEST_SHA256 = "3de1d519af473df4a41ac25dcc00f7411c369a0a65f24df8453b6d05c0328de0"


IGNORED_IN_DOCS = {"__pycache__", "Thumbs.db", "desktop.ini"}


def repo_root() -> pathlib.Path:
    """The repository under test: the nearest ancestor holding .git, else CLAUDE.md.

    .git comes first so that a nested CLAUDE.md (in tests/, say) is not taken
    for the root; CLAUDE.md is the fallback for a copy of the source without .git.
    """
    for marker in (".git", "CLAUDE.md"):
        for parent in [HERE, *HERE.parents]:
            if (parent / marker).exists():
                return parent
    raise RuntimeError(f"no .git or CLAUDE.md above {HERE}")


def _claude_md(root: pathlib.Path) -> str | None:
    path = root / "CLAUDE.md"
    return path.read_text(encoding="utf-8") if path.is_file() else None


FENCE = re.compile(r" {0,3}(`{3,}|~{3,})(.*)")


def _visible(text: str) -> list[str]:
    """What CLAUDE.md declares: its lines with fenced code and HTML comments blanked.

    One pass, so neither hides the other: a fence marker inside a comment opens
    nothing, and a comment marker inside a fence comments nothing. An unclosed
    comment or fence runs to the end. Line numbers are kept.
    """
    out: list[str] = []
    fence = ""
    comment = False
    for line in text.splitlines():
        if fence:
            closing = FENCE.fullmatch(line.rstrip())
            same = closing and closing[1][0] == fence[0] and len(closing[1]) >= len(fence)
            if closing and same and not closing[2]:
                fence = ""
            out.append("")
            continue
        kept = ""
        while line:
            if comment:
                end = line.find("-->")
                if end < 0:
                    line = ""
                else:
                    comment, line = False, line[end + 3 :]
            else:
                start = line.find("<!--")
                kept += line if start < 0 else line[:start]
                comment, line = start >= 0, "" if start < 0 else line[start + 4 :]
        opening = FENCE.fullmatch(kept.rstrip())
        if opening and not (opening[1][0] == "`" and "`" in opening[2]):
            fence = opening[1]
            kept = ""
        out.append(kept.rstrip())
    return out


LIST_OR_BLOCK = re.compile(r"[#|>\-*+<\[\s]|\d+[.)]")


def _headings(text: str, level: int) -> list[str]:
    """ATX (``## Title``) and setext (``Title`` over ``---``) headings of a level.

    A setext underline is of any length, one character included. A heading inside
    a block quote or a list item, or written as HTML, is not a section.
    """
    lines = _visible(text)
    atx = re.compile(rf" {{0,3}}{'#' * level}(?:[ \t]+(.*?))?[ \t#]*")
    underline = "=" if level == 1 else "-"
    found = []
    for i, line in enumerate(lines):
        match = atx.fullmatch(line)
        if match:
            found.append((match[1] or "").strip())
        elif (
            i + 1 < len(lines)
            and line.strip()
            and not LIST_OR_BLOCK.match(line)
            and re.fullmatch(rf" {{0,3}}{underline}+\s*", lines[i + 1])
        ):
            found.append(line.strip())
    return found


def _h2(text: str) -> list[str]:
    return _headings(text, 2)


def sha256_normalised(path: pathlib.Path) -> str:
    """SHA-256 of the file with CRLF read as LF, so a Windows checkout agrees."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


ROW_ID = re.compile(r"P-[A-Z]+[0-9]+")
ROW_TARGET = re.compile(r"C[0-9]+|§[0-9]+(\.[0-9]+)*")


CLAUSE = re.compile(r"^(?:## (\d+)\. |- \*\*(\d+\.\d+)\*\* )", re.MULTILINE)


def _clauses(root: pathlib.Path) -> set[str]:
    """The clauses the standard has (§4, §4.1); empty when it cannot be read (C4)."""
    path = root / _standard(root)
    if not path.is_file():
        return set()
    return {"§" + (m[1] or m[2]) for m in CLAUSE.finditer(path.read_text(encoding="utf-8"))}


def _register_rows(root: pathlib.Path) -> tuple[dict[str, str], list[str]]:
    """The register: {check or clause: row ID}, and what is wrong with its form."""
    text = _claude_md(root)
    if text is None:
        return {}, []
    lines = _visible(text)
    heading = "## " + MANIFEST["sections"]["required"][-1]
    if heading not in lines:
        return {}, []
    found: dict[str, str] = {}
    problems: list[str] = []
    ids: list[str] = []
    clauses = _clauses(root)
    body = []
    for line in lines[lines.index(heading) + 1 :]:
        if line.startswith("## "):
            break
        body.append(line.strip())
    if not any(ln == "None." or ln.startswith("|") for ln in body):
        problems.append("the register is neither the word 'None.' nor a table (standard §1.3)")
    for line in body:
        if not line.startswith("|"):
            continue
        # A pipe escaped as GitHub writes it inside a table (\|) divides no cell.
        cells = [c.strip() for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]
        if cells[0] == "ID" or set(line) <= set("|-: "):
            continue
        targets = [x for x in re.split(r"[,\s]+", cells[1]) if x] if len(cells) > 1 else []
        if len(cells) != 4:
            problems.append(f"register row has {len(cells)} cells, not 4: {line}")
        elif not ROW_ID.fullmatch(cells[0]):
            problems.append(f"register ID {cells[0]!r} is not P-<LETTERS><n>, without markup")
        elif not targets or not all(ROW_TARGET.fullmatch(x) for x in targets):
            problems.append(f"{cells[0]}: {cells[1]!r} is not checks (C6) and clauses (§4.1) only")
        elif clauses and (unknown := [x for x in targets if x[0] == "§" and x not in clauses]):
            problems.append(f"{cells[0]}: {', '.join(unknown)} is not a clause of the standard")
        elif not cells[2] or not cells[3]:
            problems.append(f"{cells[0]}: an empty cell; a deviation states what and why")
        elif cells[0] in ids:
            problems.append(f"register ID {cells[0]} is used by two rows")
        else:
            ids.append(cells[0])
            found.update({x: cells[0] for x in targets})
    return found, problems


def registered(root: pathlib.Path) -> dict[str, str]:
    """Map each check ID named in a well-formed register row to that row's ID."""
    return {k: v for k, v in _register_rows(root)[0].items() if k.startswith("C")}


def _imports(text: str) -> list[str]:
    """Every @token of CLAUDE.md outside fences, comments and code spans, whole.

    Wider than what an assistant imports, on purpose: a token that only looks
    like an import is put in backticks.
    """
    found = []
    for line in _visible(text):
        line = re.sub(r"(`+).+?\1", "", line)
        found += re.findall(r"(?:^|[\s*_\[(>|])@((?:[^\s\\]|\\.)+)", line)
    return found


OTHER_INSTRUCTIONS = (".claude/CLAUDE.md", ".claude/rules")


def _other_instruction_files(root: pathlib.Path) -> list[str]:
    """Files an assistant loads as rules beside CLAUDE.md, which the budget cannot see."""
    found = []
    for rel in OTHER_INSTRUCTIONS:
        path = root / rel
        if path.is_file():
            found.append(rel)
        elif path.is_dir():
            found += sorted(p.relative_to(root).as_posix() for p in path.rglob("*.md"))
    return found


def _standard(root: pathlib.Path) -> str:
    """Where the standard is: the vendored copy, else the original (sstandards itself)."""
    vendored, source = MANIFEST["vendored_standard"], MANIFEST["standard_source"]
    return source if not (root / vendored).is_file() and (root / source).is_file() else vendored


# ---- The checks: each returns the list of problems, empty when it passes -----


def check_c1(root: pathlib.Path) -> list[str]:
    text = _claude_md(root)
    if text is None:
        return ["CLAUDE.md does not exist"]
    required = MANIFEST["sections"]["required"]
    optional = MANIFEST["sections"]["optional"]
    got = _h2(text)
    problems = [f"missing section '## {s}'" for s in required if s not in got]
    problems += [
        f"section '## {s}' is not in the contract" for s in got if s not in required + optional
    ]
    titles = _headings(text, 1)
    if len(titles) > 1:
        problems.append(f"more than one first-level heading: {titles[1:]}")
    order = [s for s in MANIFEST["sections"]["order"] if s in got]
    if not problems and got != order:
        problems.append(f"sections are out of order: got {got}, expected {order}")
    return problems


def check_c2(root: pathlib.Path) -> list[str]:
    text = _claude_md(root)
    if text is None:
        return ["CLAUDE.md does not exist"]
    n, budget = len(text.splitlines()), MANIFEST["claude_md_max_lines"]
    problems = [f"CLAUDE.md is {n} lines, budget {budget}"] if n > budget else []
    extra = [f"@{path}" for path in _imports(text) if path != _standard(root)]
    if extra:
        problems.append(
            f"CLAUDE.md imports more than the standard: {extra}"
            " (text that is not an import goes in backticks)"
        )
    outside = _other_instruction_files(root)
    if outside:
        problems.append(f"rules outside CLAUDE.md and its budget: {outside}")
    return problems


def check_c3(root: pathlib.Path) -> list[str]:
    text = _claude_md(root)
    if text is None:
        return ["CLAUDE.md does not exist"]
    process, profiles = MANIFEST["process"], "|".join(MANIFEST["profiles"])
    pattern = rf"Process: sstandards {process} · profile ({profiles})"
    declared = [ln for ln in _visible(text)[:10] if re.fullmatch(pattern, ln)]
    if len(declared) == 1:
        return []
    wanted = f"Process: sstandards {process} · profile <{profiles}>"
    return [f"{len(declared)} lines '{wanted}' in the first ten lines, need exactly one"]


def check_c4(root: pathlib.Path) -> list[str]:
    rel = _standard(root)
    path = root / rel
    if not path.is_file():
        return [f"{rel} does not exist"]
    problems = []
    if sha256_normalised(path) != MANIFEST["standard_sha256"]:
        problems.append(f"{rel} differs from the issued {MANIFEST['issue']} text")
    text = _claude_md(root) or ""
    if "@" + rel not in _visible(text):
        problems.append(f"CLAUDE.md does not import it: no line '@{rel}'")
    if rel != MANIFEST["vendored_standard"] and "§0.1" not in _register_rows(root)[0]:
        problems.append(f"the standard is at {rel}, not vendored: a register row must name §0.1")
    return problems


def _git_mode(root: pathlib.Path, rel: str) -> str | None:
    """The mode git records for a tracked file, or None (untracked, or no git)."""
    try:
        run = subprocess.run(
            ["git", "ls-files", "-s", "--", rel],
            cwd=root, capture_output=True, text=True, check=False, timeout=30,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    return run.stdout.split()[0] if run.returncode == 0 and run.stdout.strip() else None


def check_c5(root: pathlib.Path) -> list[str]:
    rel = MANIFEST["close_script"]
    path = root / rel
    if not path.is_file():
        return [f"{rel} does not exist"]
    mode = _git_mode(root, rel)
    if mode is not None:
        fix = f"git update-index --chmod=+x {rel}"
        return [] if mode == "100755" else [f"{rel} is not executable in git (mode {mode}): {fix}"]
    return [] if os.access(path, os.X_OK) else [f"{rel} is not executable"]


def check_c6(root: pathlib.Path) -> list[str]:
    docs = root / "docs"
    if not docs.is_dir():
        return ["docs/ does not exist"]
    allowed = set(MANIFEST["docs_tree"])
    return [
        f"docs/{entry.name} is not in the tree of standard §10.1"
        for entry in sorted(docs.iterdir())
        if not entry.name.startswith(".")
        and entry.name not in IGNORED_IN_DOCS
        and entry.name not in allowed
    ]


def check_c7(root: pathlib.Path) -> list[str]:
    missing = [rel for rel in MANIFEST["required_files"] if not (root / rel).is_file()]
    return [f"{rel} does not exist" for rel in missing]


CHECKS = {
    "C1": check_c1,
    "C2": check_c2,
    "C3": check_c3,
    "C4": check_c4,
    "C5": check_c5,
    "C6": check_c6,
    "C7": check_c7,
}


def run_checks(root: pathlib.Path) -> dict[str, tuple[str, list[str]]]:
    """Every check's outcome: ('pass' | 'deviation <ID>' | 'fail', problems)."""
    register = registered(root)
    results: dict[str, tuple[str, list[str]]] = {}
    for check, function in CHECKS.items():
        problems = function(root)
        if not problems:
            results[check] = ("pass", [])
        elif check in MANIFEST["fixed_checks"]:
            results[check] = ("fail", problems)
        elif check in register:
            results[check] = (f"deviation {register[check]}", problems)
        else:
            results[check] = ("fail", problems)
    return results


@pytest.mark.parametrize("check", sorted(CHECKS))
def test_process_conformance(check: str) -> None:
    status, problems = run_checks(repo_root())[check]
    if status.startswith("deviation"):
        pytest.skip(f"{check}: registered {status}: {'; '.join(problems)}")
    assert status == "pass", f"{check} (process {MANIFEST['issue']}): " + "; ".join(problems)


def register_problems(root: pathlib.Path) -> list[str]:
    """What is wrong with the register itself, apart from the checks."""
    results = run_checks(root)
    register, problems = _register_rows(root)
    for check, row in sorted(register.items()):
        if not check.startswith("C"):
            continue
        if check not in results:
            problems.append(f"{row} names {check}, which does not exist")
        elif check in MANIFEST["fixed_checks"]:
            problems.append(f"{row} names {check}, which cannot be registered (standard §12)")
        elif results[check][0] == "pass":
            problems.append(f"{row} names {check}, which passes: remove the row")
    return problems


def test_register_names_only_failing_checks() -> None:
    """A register row is well formed and names a failing check that may be registered."""
    problems = register_problems(repo_root())
    assert not problems, "; ".join(problems)


def manifest_problems() -> list[str]:
    if sha256_normalised(MANIFEST_PATH) == MANIFEST_SHA256:
        return []
    return [f"{MANIFEST_PATH.name} is not the manifest issued with this test: copy both again"]


def test_manifest_is_the_issued_one() -> None:
    """The manifest holds the budget and the hash of the standard: it may not be edited."""
    assert not manifest_problems(), manifest_problems()[0]
