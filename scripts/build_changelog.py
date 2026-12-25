#!/usr/bin/env python3
"""Build the changelog from the changes/ fragments at a release cut (process P1 §3.2).

    python scripts/build_changelog.py 0.5.0 [--date YYYY-MM-DD] [--dry-run]
                                            [--changelog docs/90_record/CHANGELOG.md]

Every changes/<slug>.<type>.md is read, grouped by type, written as one dated
section above the newest release already in the changelog (below its title, its
preamble and any Unreleased block), and deleted. The changelog is never edited
by hand. Standard library only; the P2 dev-tools package replaces
this file.
"""

from __future__ import annotations

import argparse
import datetime
import pathlib
import re
import sys

HEADINGS = {
    "breaking": "Breaking changes",
    "added": "Added",
    "changed": "Changed",
    "fixed": "Fixed",
    "removed": "Removed",
}


def collect(changes: pathlib.Path) -> dict[str, list[tuple[pathlib.Path, str]]]:
    """Return the fragments by type; refuse a file that is not a fragment."""
    found: dict[str, list[tuple[pathlib.Path, str]]] = {t: [] for t in HEADINGS}
    for path in sorted(changes.glob("*.md")):
        if path.name == "README.md":
            continue
        parts = path.name.split(".")
        if len(parts) != 3 or parts[1] not in HEADINGS:
            raise ValueError(f"{path}: name must be <slug>.<type>.md, type in {list(HEADINGS)}")
        text = path.read_text(encoding="utf-8").strip()
        if not text.startswith("- ") or sum(ln.startswith("- ") for ln in text.splitlines()) != 1:
            raise ValueError(f"{path}: a fragment is exactly one bullet starting with '- '")
        found[parts[1]].append((path, text))
    return found


def section(version: str, date: str, found: dict[str, list[tuple[pathlib.Path, str]]]) -> str:
    lines = [f"## {version} -- {date}", ""]
    for kind, heading in HEADINGS.items():
        if found[kind]:
            lines += [f"### {heading}", ""] + [text for _, text in found[kind]] + [""]
    return "\n".join(lines)


def insertion_line(lines: list[str]) -> int:
    """Index of the newest release heading: the first '## ' that is not Unreleased.

    A changelog with no release yet takes the section at its end.
    """
    for index, line in enumerate(lines):
        if line.startswith("## ") and "unreleased" not in line.lower():
            return index
    return len(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("version")
    parser.add_argument("--date", default=datetime.date.today().isoformat())
    parser.add_argument("--changelog", default="docs/90_record/CHANGELOG.md")
    parser.add_argument("--changes", default="changes")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)

    changelog = pathlib.Path(args.changelog)
    try:
        found = collect(pathlib.Path(args.changes))
    except ValueError as err:
        print(f"build_changelog: {err}", file=sys.stderr)
        return 1
    used = [path for group in found.values() for path, _ in group]
    if not used:
        print("build_changelog: no fragments in changes/; nothing to cut", file=sys.stderr)
        return 1
    if not changelog.is_file():
        print(f"build_changelog: {changelog} does not exist", file=sys.stderr)
        return 1

    new = section(args.version, args.date, found)
    old = changelog.read_text(encoding="utf-8")
    if re.search(rf"^## \[?v?{re.escape(args.version)}\]?(\s|$)", old, flags=re.MULTILINE):
        print(f"build_changelog: {changelog} already has {args.version}", file=sys.stderr)
        return 1
    lines = old.splitlines()
    at = insertion_line(lines)
    head = "\n".join(lines[:at]).rstrip("\n")
    tail = "\n".join(lines[at:])
    built = f"{head}\n\n{new}" + (f"\n{tail}\n" if tail else "")

    if args.dry_run:
        print(new)
        where = f"above line {at + 1}: {lines[at]!r}" if at < len(lines) else "at the end"
        print(f"(dry run: the section goes {where};")
        print(f" {len(used)} fragments would be removed; {changelog} unchanged)")
        return 0
    changelog.write_text(built, encoding="utf-8")
    for path in used:
        path.unlink()
    print(f"{changelog}: section {args.version} written from {len(used)} fragments")
    return 0


if __name__ == "__main__":
    sys.exit(main())
