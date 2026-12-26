"""V-g and V-f figures of a SOL 145 result (#149)."""
import warnings
from pathlib import Path

import pytest

from sbeam.parser.bdf_reader import parse_bdf
from sbeam.solver.sol145 import run_sol145
from sbeam_tools.viewer.case_control_ui import summarize_case_control
from sbeam_tools.viewer.flutter_view import (
    branch_name, build_vg_vf_figure, crossing_rows, curve_label,
)

GOLAND = Path(__file__).parents[2] / "sample" / "goland_wing" / "goland_wing_flutter.bdf"


@pytest.fixture(scope="module")
def run():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cc, bulk = parse_bdf(GOLAND)
        return cc, bulk, run_sol145(bulk, cc.subcases[0])


def test_one_damping_and_one_frequency_line_per_branch(run) -> None:
    _cc, _bulk, result = run
    (curve,) = result.curves
    fig = build_vg_vf_figure(result, curve)
    lines = [t for t in fig.data if t.mode == "lines+markers"]
    assert len(lines) == 2 * curve.n_branches
    for b in range(curve.n_branches):
        rows = curve.branch(b)
        g, f = lines[2 * b], lines[2 * b + 1]
        assert list(g.x) == [r.velocity for r in rows] == list(f.x)
        assert list(g.y) == [r.damping for r in rows]
        assert list(f.y) == [r.frequency for r in rows]
        assert g.name == branch_name(curve, b) and g.yaxis == "y" and f.yaxis == "y2"
    assert fig.layout.title.text == "Flutter, PK method: Mach 0.5, density ratio 1"
    assert curve_label(curve) in fig.layout.title.text


def test_crossings_are_marked_on_both_plots_and_tabled(run) -> None:
    _cc, _bulk, result = run
    (curve,) = result.curves
    fig = build_vg_vf_figure(result, curve)
    marks = [t for t in fig.data if t.mode == "markers"]
    assert len(marks) == 2
    assert list(marks[0].x) == [c.velocity for c in curve.crossings]
    assert set(marks[0].y) == {0.0}
    assert list(marks[1].y) == [c.frequency for c in curve.crossings]
    rows = crossing_rows(result, curve)
    assert [r["velocity"] for r in rows] == [c.velocity for c in curve.crossings]
    assert rows[0]["kind"] == "flutter" and rows[0]["sense"] == "onset"


def test_vref_scales_the_velocity_axis(run) -> None:
    import dataclasses
    _cc, _bulk, result = run
    scaled = dataclasses.replace(result, vref=2.0)
    (curve,) = scaled.curves
    fig = build_vg_vf_figure(scaled, curve)
    assert fig.data[0].x[0] == curve.branch(0)[0].velocity / 2.0
    assert fig.layout.xaxis2.title.text == "velocity / VREF"
    assert crossing_rows(scaled, curve)[0]["velocity"] == curve.crossings[0].velocity / 2.0


def test_case_summary_names_the_flutter_request(run) -> None:
    cc, bulk, _ = run
    text = " ".join(summarize_case_control(cc, bulk))
    assert "FLUTTER 10" in text and "1 density ratio(s) × 1 Mach × 11 velocities" in text
