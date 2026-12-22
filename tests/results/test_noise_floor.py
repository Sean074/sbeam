"""Round-off residuals are written as zero (#126): guard for ``sbeam/results/noise.py``.

The run-to-run gate (``tests/integration/test_run_reproducibility.py``) only fails when
the machine happens to give two different residuals.  These tests do not wait for that:
they give every writer a result whose residuals have been replaced by other numbers of
the same order, which is what a different linear-algebra library does, and require the
same bytes.
"""

import dataclasses
import random
from pathlib import Path

import numpy as np
import pytest

from sbeam.aero.aero_model import build_aero_model
from sbeam.assembly.load_vector import build_grid_index
from sbeam.parser.bdf_reader import parse_bdf
from sbeam.results import load_export, noise
from sbeam.results.f06_writer import (
    build_f06_sol101_text, build_f06_sol103_text, build_f06_sol144_maneuver_text,
    build_f06_sol144_text,
)
from sbeam.results.maneuver_output import (
    build_maneuver_critical_load_cards_text, build_maneuver_time_history_text,
)
from sbeam.results.noise import NOISE_FLOOR, quiet, quiet6, zero_below
from sbeam.results.results import ManeuverResult, Sol144Result
from sbeam.results.section_envelope import build_monitor_envelope, build_section_envelope
from sbeam.solver.maneuver_modal import ManeuverBasisCache, run_maneuver_modal
from sbeam.solver.maneuver_qs import run_maneuver_qs
from sbeam.solver.sol101 import run_sol101
from sbeam.solver.sol103 import run_sol103
from sbeam.solver.sol144 import AeroCache, run_sol144_trim
from sbeam.solver.sol144_util import flight_mach
from tests.samples import sample_path

_STAMP = "DATE"


# --------------------------------------------------------------------------------------
# The rule
# --------------------------------------------------------------------------------------

def test_floor_sits_between_double_precision_and_the_printed_digits():
    """The two bounds the module's docstring argues from."""
    assert NOISE_FLOOR > 1e4 * 2.0 ** -53            # well above one rounding
    assert NOISE_FLOOR < 1e-3 * 5e-7                 # three decades under 13.6E resolution


def test_zero_below_uses_the_given_scale_and_copies():
    values = np.array([1.0e3, 5.0e-8, -9.0e-8, 2.0e-7, 0.0])
    out = zero_below(values, 1.0e3)                  # floor 1e-7
    assert out.tolist() == [1.0e3, 0.0, 0.0, 2.0e-7, 0.0]
    assert values[1] == 5.0e-8                       # the input is not modified


def test_zero_scale_changes_nothing():
    assert zero_below([1e-300, 0.0], 0.0).tolist() == [1e-300, 0.0]


def test_forces_and_moments_are_separate_blocks():
    """A small force is kept beside a large moment: they do not share a unit."""
    v = np.array([0.0, 1e-13, 2.0, 1e-13, 5.0e6, 1e-5])
    out = quiet6(v)
    assert out.tolist() == [0.0, 0.0, 2.0, 0.0, 5.0e6, 0.0]
    assert quiet6(np.array([0.0, 0.0, 2.0e-3, 0.0, 5.0e6, 0.0]))[2] == 2.0e-3


def test_a_row_that_is_all_residual_is_zeroed_by_its_block():
    """The scale is the block (every grid), not the row: a symmetry-plane grid."""
    g_set = np.array([0.0, 0.0, 100.0, 0.0, 50.0, 0.0,
                      3e-12, -2e-12, 1e-12, 4e-12, 1e-12, -3e-12])
    assert not quiet6(g_set)[6:].any()


def test_quiet6_passes_none_through():
    assert quiet6(None) is None


def test_every_result_field_is_treated_or_listed_with_a_reason():
    """A new result field must be classified before a writer can print it."""
    assert noise.unclassified_fields() == {}
    assert all(reason for reasons in noise.UNTREATED.values() for reason in reasons.values())


def test_a_result_class_without_a_rule_is_refused():
    with pytest.raises(TypeError, match="no round-off rule for Sol144Result"):
        quiet(Sol144Result.__new__(Sol144Result))    # type: ignore[type-var]


# --------------------------------------------------------------------------------------
# Every writer: other residuals, the same bytes
# --------------------------------------------------------------------------------------

def _run_sol144(deck: str):
    """Solve a SOL 144 deck as ``sbeam.main`` does; ``(cc, bulk, trims, maneuvers)``."""
    cc, bulk = parse_bdf(str(sample_path(deck)))
    grid_index = build_grid_index(bulk)
    aero = build_aero_model(bulk, grid_index=grid_index, mach=flight_mach(cc, bulk))
    cache = AeroCache(bulk, grid_index, seed=aero)
    basis_cache = ManeuverBasisCache(bulk, aero)
    trims, maneuvers = {}, {}
    for sc in cc.subcases:
        if sc.mloads_sid is not None:
            mload = bulk.mloads.get(sc.mloads_sid)
            if mload is not None and mload.selects_modal:
                maneuvers[sc.subcase_id] = run_maneuver_modal(
                    bulk, sc, aero, aero_cache=cache, basis_cache=basis_cache)
            else:
                maneuvers[sc.subcase_id] = run_maneuver_qs(bulk, sc, aero, aero_cache=cache)
        else:
            trims[sc.subcase_id] = run_sol144_trim(bulk, sc, aero, aero_cache=cache)
    return cc, bulk, trims, maneuvers


def _other_residuals(raw, clean, rng: random.Random, count: list[int]):
    """``raw`` with every residual replaced by another number of the same order.

    A residual is an entry :func:`quiet` zeroes.  Each one is multiplied by a factor
    drawn from ±[0.2, 5], so its sign and size change and its order does not: the
    difference between two linear-algebra libraries, or two runs of one.  Every
    other entry is left bit for bit as it was.
    """
    if raw is clean or raw is None:
        return raw
    if isinstance(raw, np.ndarray):
        out = raw.astype(float, copy=True)
        mask = (np.asarray(clean) == 0.0) & (raw != 0.0)
        factors = np.array([rng.choice((-1, 1)) * rng.uniform(0.2, 5.0)
                            for _ in range(int(mask.sum()))])
        out[mask] = out[mask] * factors
        count[0] += int(mask.sum())
        return out
    if isinstance(raw, float):
        if clean == 0.0 and raw != 0.0:
            count[0] += 1
            return raw * rng.choice((-1, 1)) * rng.uniform(0.2, 5.0)
        return raw
    if isinstance(raw, dict):
        return {k: _other_residuals(v, clean[k], rng, count) for k, v in raw.items()}
    if isinstance(raw, list):
        return [_other_residuals(a, b, rng, count) for a, b in zip(raw, clean)]
    if dataclasses.is_dataclass(raw) and not isinstance(raw, type):
        return dataclasses.replace(raw, **{
            f.name: _other_residuals(getattr(raw, f.name), getattr(clean, f.name), rng, count)
            for f in dataclasses.fields(raw)})
    return raw


def _perturbed(result, seed: int, count: list[int]):
    out = _other_residuals(result, quiet(result), random.Random(seed), count)
    if isinstance(out, ManeuverResult):
        # The solver builds the envelopes from its samples; so does a second run.
        if result.section_envelope is not None:
            out.section_envelope = build_section_envelope(out)
        if result.monitor_envelope is not None:
            out.monitor_envelope = build_monitor_envelope(out)
    return out


def _written(cc, bulk, trims, maneuvers, tmp: Path) -> dict[str, str]:
    """Every file ``sbeam.main`` writes for a SOL 144 run, as text, run stamps removed."""
    tmp.mkdir()
    f06 = [build_f06_sol144_text(cc, bulk, r, sid) for sid, r in trims.items()]
    f06 += [build_f06_sol144_maneuver_text(cc, bulk, r, sid) for sid, r in maneuvers.items()]
    out = {"f06": "\n".join(ln for text in f06 for ln in text.splitlines()
                            if _STAMP not in ln and "SOL 144 TRANSIENT" not in ln)}
    if trims:
        for name, write in (("aero_loads", load_export.write_aero_load_cards),
                            ("maneuver_loads", load_export.write_maneuver_load_cards)):
            write(str(tmp / name), bulk, trims)
        load_export.write_monitor_csv(str(tmp / "monitor"), trims)
        load_export.write_section_loads_csv(str(tmp / "section"), trims)
    if maneuvers:
        out["mldprnt"] = "".join(build_maneuver_time_history_text(r)
                                 for r in maneuvers.values())
        out["qs_loads"] = "".join(build_maneuver_critical_load_cards_text(bulk, r, sid)
                                  for sid, r in maneuvers.items())
        out["t_monitor"] = load_export.build_maneuver_monitor_csv_text(maneuvers)
        out["t_monitor_env"] = load_export.build_maneuver_monitor_envelope_csv_text(maneuvers)
        out["t_section"] = load_export.build_maneuver_section_loads_csv_text(maneuvers)
        out["t_section_env"] = load_export.build_maneuver_section_envelope_csv_text(maneuvers)
    for path in sorted(tmp.iterdir()):
        out[path.name] = path.read_text()
    return out


@pytest.fixture(scope="module", params=["cessna210_flagship_gust.bdf",
                                        "cessna210_flagship_mloads.bdf"])
def flagship(request):
    return _run_sol144(request.param)


@pytest.mark.parametrize("seed", [1, 2])
def test_other_residuals_write_the_same_files(flagship, seed, tmp_path):
    """The flagship outputs do not depend on the value of any residual (#126)."""
    cc, bulk, trims, maneuvers = flagship
    count = [0]
    trims_b = {sid: _perturbed(r, seed, count) for sid, r in trims.items()}
    maneuvers_b = {sid: _perturbed(r, seed, count) for sid, r in maneuvers.items()}
    assert count[0] > 100, "the decks carry residuals; a test that changes none proves nothing"

    first = _written(cc, bulk, trims, maneuvers, tmp_path / "a")
    second = _written(cc, bulk, trims_b, maneuvers_b, tmp_path / "b")
    assert first.keys() == second.keys()
    for name in first:
        a, b = first[name].splitlines(), second[name].splitlines()
        diff = [(x, y) for x, y in zip(a, b) if x != y]
        assert len(a) == len(b) and not diff, f"{name}: {len(diff)} lines differ, first {diff[:1]}"


def test_quiet_does_not_modify_the_solver_result_and_is_idempotent(flagship):
    _cc, _bulk, trims, maneuvers = flagship
    for result in [*trims.values(), *maneuvers.values()]:
        before = (result.steps[0].net_loads if isinstance(result, ManeuverResult)
                  else result.net_loads).copy()
        once = quiet(result)
        after = (result.steps[0].net_loads if isinstance(result, ManeuverResult)
                 else result.net_loads)
        assert np.array_equal(before, after)
        count = [0]
        _other_residuals(once, quiet(once), random.Random(0), count)
        assert count[0] == 0                         # nothing left for a second pass


def test_real_values_are_not_touched(flagship):
    """Every entry ``quiet`` changes becomes zero, and was below the floor of the peak load."""
    _cc, _bulk, trims, maneuvers = flagship
    for result in [*trims.values(), *maneuvers.values()]:
        steps = result.steps if isinstance(result, ManeuverResult) else [result]
        clean = quiet(result)
        clean_steps = clean.steps if isinstance(clean, ManeuverResult) else [clean]
        peak = max(np.abs(s.net_loads).max() for s in steps)
        for raw_s, clean_s in zip(steps, clean_steps):
            changed = raw_s.net_loads != clean_s.net_loads
            assert not clean_s.net_loads[changed].any()
            assert np.abs(raw_s.net_loads[changed]).max(initial=0.0) < NOISE_FLOOR * peak


# --------------------------------------------------------------------------------------
# SOL 101 and SOL 103 listings
# --------------------------------------------------------------------------------------

def _body(text: str) -> list[str]:
    return [ln for ln in text.splitlines() if _STAMP not in ln]


def _with_residuals(vector: np.ndarray, clean: np.ndarray) -> np.ndarray:
    """``vector`` with a residual, 1e-3 of the floor, wherever ``clean`` is zero.

    Translations and rotations are measured against their own peak, as the rule does.
    """
    out = vector.astype(float, copy=True).reshape(-1, 6)
    zero = clean.reshape(-1, 6) == 0.0
    for kind in (slice(0, 3), slice(3, 6)):
        out[:, kind][zero[:, kind]] = 1e-3 * NOISE_FLOOR * np.abs(out[:, kind]).max()
    return out.reshape(vector.shape)


def test_sol101_listing_does_not_print_a_residual():
    cc, bulk = parse_bdf(str(sample_path("val_cantilever_static.bdf")))
    sc = cc.subcases[0]
    result = run_sol101(bulk, sc)
    noisy = dataclasses.replace(result, displacements=_with_residuals(
        result.displacements, quiet(result).displacements))
    assert not np.array_equal(noisy.displacements, result.displacements)
    assert _body(build_f06_sol101_text(cc, bulk, noisy, sc.subcase_id)) == \
        _body(build_f06_sol101_text(cc, bulk, result, sc.subcase_id))


def test_sol103_listing_does_not_print_a_residual_in_a_mode_shape():
    cc, bulk = parse_bdf(str(sample_path("val_cantilever_modes.bdf")))
    sc = cc.subcases[0]
    result = run_sol103(bulk, sc)
    clean = quiet(result).mode_shapes
    shapes = np.column_stack([_with_residuals(result.mode_shapes[:, j], clean[:, j])
                              for j in range(clean.shape[1])])
    assert not np.array_equal(shapes, result.mode_shapes)
    noisy = dataclasses.replace(result, mode_shapes=shapes)
    assert _body(build_f06_sol103_text(cc, bulk, noisy, sc.subcase_id)) == \
        _body(build_f06_sol103_text(cc, bulk, result, sc.subcase_id))
