"""The SOL 145 report and CSV (#149, gate G7): MSC's flutter summary line for line, the
crossings table, and the files the CLI writes."""
import csv
import re
import shutil
import sys
import warnings
from pathlib import Path

import pytest

from sbeam.parser.bdf_reader import parse_bdf
from sbeam.results.f06_sol145 import (
    CSV_COLUMNS, SUMMARY_HEADING, build_f06_sol145_text, point_heading, summary_row,
    write_flutter_csv,
)
from sbeam.solver.sol145 import FlutterRoot, run_sol145

ROOT = Path(__file__).parents[2]
GOLAND = ROOT / "sample" / "goland_wing" / "goland_wing_flutter.bdf"
MSC_F06 = ROOT / "tests" / "integration" / "data" / "bah_plane_flutter.f06"


@pytest.fixture(scope="module")
def run():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cc, bulk = parse_bdf(GOLAND)
        result = run_sol145(bulk, cc.subcases[0])
    return cc, bulk, result


class TestMscLayout:
    """G7: rebuilt from the numbers on MSC's own lines, each line comes back
    character for character."""

    @pytest.fixture(scope="class")
    def msc_lines(self):
        return MSC_F06.read_text().splitlines()

    def test_column_heading(self, msc_lines) -> None:
        assert msc_lines.count(SUMMARY_HEADING) == 20

    def test_point_heading(self, msc_lines) -> None:
        heads = [ln for ln in msc_lines if "POINT =" in ln]
        assert len(heads) == 20
        for ln in heads:
            m = re.search(r"POINT =\s+(\d+)\s+MACH NUMBER =\s+([\d.]+)\s+DENSITY RATIO =\s+"
                          r"(\S+)", ln)
            assert m is not None
            assert point_heading(int(m.group(1)), float(m.group(2)), float(m.group(3)),
                                 "PK") == ln

    def test_every_row_of_mscs_summaries(self, msc_lines) -> None:
        """An oscillatory row and a real-root row (k = 0, 1/k printed as 9.9999996E+24).
        The last digit of a seven-figure field may differ by one where the value sits
        on a rounding boundary of MSC's single precision, so rows are rebuilt from the
        printed digits themselves."""
        rows = [ln for ln in msc_lines if re.match(r"^ +\d+\.\d{4} +\S+E[+-]\d\d ", ln)
                and len(ln.split()) == 7]
        assert len(rows) == 10 * 30 + 10 * 22            # Mach 0.2 and Mach 0, ten points
        real = 0
        for ln in rows:
            k, _inv, v, g, f, re_p, im_p = (float(x) for x in ln.split())
            root = FlutterRoot(kfreq=k, velocity=v, damping=g, frequency=f,
                               eigenvalue=complex(re_p, im_p))
            got = summary_row(root)
            # 1/k: MSC divides its unrounded k; the printed k has four decimals
            assert got[:14] == ln[:14] and got[34:] == ln[34:]
            if k > 0.0:
                # the printed k is within 5e-5 of the k MSC divided
                assert float(got[14:34]) == pytest.approx(float(ln[14:34]),
                                                          rel=5.1e-5 / k + 1e-6)
            if k == 0.0:
                real += 1
                assert got == ln
        assert real > 50

    def test_vref_divides_the_printed_velocity(self) -> None:
        root = FlutterRoot(0.1, 200.0, -0.02, 3.0, complex(-0.2, 18.8))
        assert summary_row(root, vref=2.0).split()[2] == "1.0000000E+02"
        assert summary_row(root).split()[1] == "1.0000000E+01"


class TestReport:
    def test_blocks_in_order(self, run) -> None:
        cc, bulk, result = run
        text = build_f06_sol145_text(cc, bulk, result, 1)
        order = ["SOL 145 FLUTTER BY THE PK METHOD", "SUBCASE 1        FLUTTER 10",
                 "NO INTERPOLATION IN k", "M O D E S", "NOTE: MKAERO1 is not used",
                 "FLUTTER  SUMMARY", "C R O S S I N G S   O F   Z E R O   D A M P I N G",
                 "* * * END OF JOB * * *"]
        at = [text.index(s) for s in order]
        assert at == sorted(at)
        assert "XZ-SYMMETRY = ASYMMETRIC" in text          # sbeam is full span

    def test_one_summary_per_point_with_a_row_per_speed(self, run) -> None:
        cc, bulk, result = run
        (curve,) = result.curves
        text = build_f06_sol145_text(cc, bulk, result, 1)
        assert text.count("FLUTTER  SUMMARY") == curve.n_points
        assert text.count(SUMMARY_HEADING) == curve.n_points
        rows = [ln for ln in text.splitlines() if re.match(r"^ +\d+\.\d{4} +\S+E[+-]\d\d ", ln)]
        assert len(rows) == sum(len(r) for r in curve.roots)
        first = summary_row(curve.point(1)[0])
        assert first in text and "MACH NUMBER =  0.5000" in text

    def test_nvalue_limits_the_points_printed(self, run) -> None:
        cc, bulk, result = run
        import dataclasses
        short = dataclasses.replace(result, nvalue=3)
        assert build_f06_sol145_text(cc, bulk, short, 1).count("FLUTTER  SUMMARY") == 3

    def test_damping_is_defined_for_both_kinds_of_root(self, run) -> None:
        """Ruled (#152): the report says what the DAMPING column holds."""
        cc, bulk, result = run
        text = build_f06_sol145_text(cc, bulk, result, 1)
        assert "OSCILLATORY ROOT: g = 2 RE(p)/IM(p). REAL ROOT (KFREQ = 0): " \
               "p*REFC/(LN 2 * V), THE" in text
        assert "HALF THE g OF EQ. 2-176 OF MSC'S GUIDE." in text

    def test_crossings_table(self, run) -> None:
        cc, bulk, result = run
        (curve,) = result.curves
        text = build_f06_sol145_text(cc, bulk, result, 1)
        block = text[text.index("C R O S S I N G S"):]
        lines = [ln for ln in block.splitlines() if ln.startswith("      FLUTTER")]
        assert len(lines) == len(curve.crossings) >= 2
        for ln, c in zip(lines, curve.crossings):
            kind, sense, v, f, lo, hi = ln.split()
            assert (kind, sense) == (c.kind, c.direction)
            assert float(v) == pytest.approx(c.velocity, rel=1e-6)
            assert float(f) == pytest.approx(c.frequency, rel=1e-6)
            assert (float(lo), float(hi)) == (c.v_below, c.v_above)

    def test_a_curve_with_no_crossing_says_so(self, run) -> None:
        cc, bulk, result = run
        import copy
        quiet = copy.deepcopy(result)
        quiet.curves[0].crossings = []
        quiet.curves[0].born_unstable = [(0, quiet.curves[0].velocities[0])]
        quiet.curves[0].n_zero = [2] * len(quiet.curves[0].n_zero)
        text = build_f06_sol145_text(cc, bulk, quiet, 1)
        assert "NO ROOT CHANGES THE SIGN OF ITS DAMPING" in text
        assert "UNSTABLE WITHOUT A CROSSING: ROOT AT" in text and "THE FIRST VELOCITY" in text
        assert "NOT LISTED: 2" in text


class TestFiles:
    def test_csv_holds_every_root(self, run, tmp_path) -> None:
        _cc, _bulk, result = run
        path = tmp_path / "f.csv"
        write_flutter_csv(path, {1: result})
        with open(path, newline="") as fh:
            rows = list(csv.DictReader(fh))
        (curve,) = result.curves
        assert tuple(rows[0]) == CSV_COLUMNS
        assert len(rows) == sum(len(r) for r in curve.roots)
        flat = [(n, root) for roots in curve.roots for n, root in enumerate(roots, 1)]
        for row, (n, root) in zip(rows, flat):
            assert (int(row["subcase"]), int(row["point"]), int(row["branch"])) == (
                1, n, root.branch)
            assert float(row["velocity"]) == root.velocity          # full precision
            assert float(row["damping"]) == root.damping
            assert float(row["frequency_hz"]) == root.frequency
            assert complex(float(row["eig_real"]), float(row["eig_imag"])) == root.eigenvalue
            assert (float(row["mach"]), float(row["density_ratio"])) == (0.5, 1.0)

    def test_cli_writes_the_f06_and_the_csv(self, tmp_path, monkeypatch, capsys) -> None:
        from sbeam.main import main
        deck = tmp_path / "wing.bdf"
        shutil.copy(GOLAND, deck)
        monkeypatch.setattr(sys, "argv", ["sbeam", str(deck)])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            main()
        out = capsys.readouterr().out
        assert str(tmp_path / "wing.f06") in out and str(tmp_path / "wing_flutter.csv") in out
        f06 = (tmp_path / "wing.f06").read_text()
        assert "FLUTTER  SUMMARY" in f06 and "C R O S S I N G S" in f06
        with open(tmp_path / "wing_flutter.csv", newline="") as fh:
            rows = list(csv.DictReader(fh))
        # the flutter point can be read off the file alone: the branch whose damping
        # changes sign between 140 and 150 m/s near 10.2 Hz
        by_branch: dict[str, list[dict[str, str]]] = {}
        for row in rows:
            by_branch.setdefault(row["branch"], []).append(row)
        crossing = []
        for pts in by_branch.values():
            for lo, hi in zip(pts, pts[1:]):
                g0, g1 = float(lo["damping"]), float(hi["damping"])
                if g0 < -1e-9 and g1 > 1e-9:
                    v0, v1 = float(lo["velocity"]), float(hi["velocity"])
                    crossing.append(v0 + (v1 - v0) * -g0 / (g1 - g0))
        assert sorted(crossing)[1] == pytest.approx(148.63, rel=0.005)
