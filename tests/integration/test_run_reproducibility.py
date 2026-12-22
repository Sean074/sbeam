"""Run-to-run reproducibility of the flagship SOL 144 outputs (#49, #126).

The same code run twice on the same deck must write the same f06, load BDFs and CSVs,
byte for byte apart from the run date and time, so a regression diff of the shipped
decks shows only real changes.

What makes that hold: a result that is zero by symmetry leaves the solver as a
round-off residual whose value depends on the linear-algebra library and, on some
machines, differs between two runs (#126: about half the runs on macOS Accelerate in
November 2026, none a month later, with no change to the solver).  The writers print
such a value as zero (``sbeam/results/noise.py``).

What this gate does and does not show: it runs each deck in two processes with
different hash seeds and compares the files, so it fails only when the machine gives
two different residuals on the day.  It is the end-to-end check.  The check that does
not depend on the machine is ``tests/results/test_noise_floor.py``, which replaces
every residual by another number of the same order and requires the same files.

Not promised: identical files across platforms or library versions.  A value above
the floor is printed to 7 digits, and its last digit can differ between libraries.
"""

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from tests.samples import sample_path

DECKS = ["cessna210_flagship_gust.bdf", "cessna210_flagship_mloads.bdf"]
# Run stamps: the f06 DATE line and the date-time on the transient subcase headers
_STAMP = re.compile(r"DATE.*|\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}")


def _run(deck: str, workdir: Path, hashseed: str) -> dict[str, list[str]]:
    shutil.copytree(sample_path(deck).parent, workdir)   # the deck with its family (INCLUDEs)
    env = dict(os.environ, PYTHONHASHSEED=hashseed)
    subprocess.run([sys.executable, "-m", "sbeam.main", deck], cwd=workdir, env=env,
                   check=True, capture_output=True)
    stem = Path(deck).stem
    out = {}
    for path in sorted(workdir.glob(f"{stem}.*")):
        if path.name == deck:
            continue
        lines = path.read_text().splitlines()
        out[path.name] = [_STAMP.sub("", ln) for ln in lines]
    return out


@pytest.mark.parametrize("deck", DECKS)
def test_two_runs_write_identical_outputs(deck, tmp_path):
    first = _run(deck, tmp_path / "a", "1")
    second = _run(deck, tmp_path / "b", "2")
    assert first.keys() == second.keys()
    assert any(name.endswith(".f06") for name in first)
    for name in first:
        diff = [(i, a, b) for i, (a, b) in enumerate(zip(first[name], second[name]))
                if a != b]
        assert len(first[name]) == len(second[name]), name
        assert not diff, f"{name}: {len(diff)} lines differ, first {diff[0]}"
