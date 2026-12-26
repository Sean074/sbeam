"""A subcase's mass case is the mass of every solution (#157).

MSC's rule: the case control ``MASSSET`` "can be used in various solutions sequences
SOLs 101, 103, 107-112, 144-146, 200 and 400" (MSC Nastran 2024.1 QRG, MASSSET (Case),
PDF p. 482).  Before #157 only SOL 144 passed the subcase's mass case to the mass
assembly: SOL 101 and 103 read the command and solved at the base mass without a
message, and SOL 145 and 146 refused it.

The gate of each solution is the same deck with the masses written into the base bulk
data and no mass case: every number of the f06, and every exported file, is the same.
Beside it stand two closed forms: the weight a gravity load adds, and Rayleigh's bound
on the first frequency.  Both of sbeam's forms are run: its own ``MASSCASE`` and MSC's
``MASSSET`` with a ``BEGIN MASSID`` section.
"""
from __future__ import annotations

import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from sbeam.assembly import load_vector, mass_matrix
from sbeam.main import main
from sbeam.parser.bdf_reader import parse_bdf
from sbeam.solver.sol101 import run_sol101
from sbeam.solver.sol103 import run_sol103
from sbeam.solver.unused import unused_message, unused_selectors, unused_text

ROOT = Path(__file__).parents[2]
GRAV = ROOT / "tests" / "integration" / "bdf" / "v16_grav_with_conm2.bdf"
MODES = ROOT / "sample" / "goland_wing" / "goland_wing_modes.bdf"
RFA = ROOT / "sample" / "goland_wing" / "goland_wing_rfa.bdf"
FLUTTER = ROOT / "sample" / "goland_wing" / "goland_wing_flutter.bdf"
GUST = ROOT / "tests" / "integration" / "bdf" / "v30_goland_gust.bdf"

#: the added mass of each deck: (grid, mass, the rest of the CONM2 card)
ADDED = {GRAV: (4, 30.0, ""), MODES: (5, 200.0, ", 0.1, 0.0, 0.0"),
         RFA: (5, 200.0, ", 0.1, 0.0, 0.0"), FLUTTER: (5, 200.0, ", 0.1, 0.0, 0.0"),
         GUST: (5, 200.0, ", 0.1, 0.0, 0.0")}


def _deck(source: Path, form: str, select: bool = True) -> str:
    """``source`` with one more CONM2: in the base bulk data (``WRITTEN``), in an sbeam
    ``MASSCASE`` or in an MSC ``MASSSET`` increment, selected in subcase 1 or not."""
    grid, mass, rest = ADDED[source]
    card = f"CONM2, 9001, {grid}, 0, {mass}{rest}\n"
    text = source.read_text()
    assert text.count("ENDDATA") == 1 and text.count("SUBCASE 1\n") == 1
    if form == "WRITTEN":
        return text.replace("ENDDATA", card + "ENDDATA")
    if form == "MASSCASE":
        text = text.replace("ENDDATA", card + "MASSCASE, 5, HEAVY, 1.0\n+, ADD, 9001\nENDDATA")
    else:
        text = text.replace("ENDDATA", "MASSSET, 5, 1.0, 1.0, 0, 1.0, 101\n"
                                       "BEGIN MASSID=101 LABEL='HEAVY'\n" + card + "ENDDATA")
    return text.replace("SUBCASE 1\n", f"SUBCASE 1\n  {form} = 5\n") if select else text


def _cli(path: Path) -> None:
    argv = sys.argv
    sys.argv = ["sbeam", str(path)]
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            main()
    finally:
        sys.argv = argv


_NUMBER = re.compile(r"^[-+]?\d\.\d+E[-+]\d\d$")


def _f06_body(path: Path) -> list[list[str]]:
    """The f06 as tokens, without the date, the mass-case heading and the warning blocks."""
    out = []
    for line in path.read_text().splitlines():
        if "DATE:" in line or re.search(r"(MASSCASE|MASSSET) = 5 ", line) \
                or line.strip().startswith("CG = ("):
            continue
        out.append(line.split())
    return out


def _same_f06(a: Path, b: Path) -> None:
    rows_a, rows_b = _f06_body(a), _f06_body(b)
    assert len(rows_a) == len(rows_b)
    numbers = 0
    for ra, rb in zip(rows_a, rows_b):
        assert len(ra) == len(rb), (ra, rb)
        for ta, tb in zip(ra, rb):
            if _NUMBER.match(ta) and _NUMBER.match(tb):
                numbers += 1
                # seven digits are printed; the masses are summed in another order
                assert float(ta) == pytest.approx(float(tb), rel=2e-6, abs=1e-30), (ra, rb)
            else:
                assert ta == tb, (ra, rb)
    assert numbers > 20


@pytest.mark.parametrize("form", ["MASSCASE", "MASSSET"])
@pytest.mark.parametrize("source", [GRAV, MODES, RFA, FLUTTER, GUST],
                         ids=["sol101", "sol103", "sol103-export", "sol145", "sol146"])
def test_a_mass_case_is_the_deck_with_the_mass_written_in(tmp_path, source, form):
    """The operating-condition gate: each solution through the command line."""
    written = tmp_path / "written.bdf"
    written.write_text(_deck(source, "WRITTEN"))
    case = tmp_path / "case.bdf"
    case.write_text(_deck(source, form))
    _cli(written)
    _cli(case)
    _same_f06(case.with_suffix(".f06"), written.with_suffix(".f06"))
    heading = case.with_suffix(".f06").read_text()
    label = "HEAVY" if form == "MASSCASE" else "MASSSET 5"     # MSC's card has no label
    assert f"{form} = 5     LABEL = {label}     MASS = " in heading
    if source == RFA:
        # the exported modal model, its aerodynamics and the fit: KHH, PHIA, QHHL, ALM
        ours = [ln.split() for ln in case.with_suffix(".op4").read_text().splitlines()]
        ref = [ln.split() for ln in written.with_suffix(".op4").read_text().splitlines()]
        assert len(ours) == len(ref) > 100
        assert sum(a != b for a, b in zip(ours, ref)) < 0.5 * len(ours)   # same layout
        _op4_close(case.with_suffix(".op4"), written.with_suffix(".op4"))


def _op4_close(a: Path, b: Path) -> None:
    from tests.results.test_modal_export import _read_op4_text
    ours, ref = _read_op4_text(str(a)), _read_op4_text(str(b))
    assert set(ours) == set(ref) and {"MHH", "KHH", "ALM"} <= set(ours)
    for name in ref:
        x, y = np.asarray(ours[name][4]), np.asarray(ref[name][4])
        assert x.shape == y.shape, name
        # modes are defined to a sign: compare magnitudes
        assert np.allclose(np.abs(x), np.abs(y), rtol=1e-6,
                           atol=1e-8 * max(float(np.abs(y).max()), 1e-300)), name


@pytest.mark.parametrize("form", ["MASSCASE", "MASSSET"])
def test_gravity_is_the_weight_of_the_mass_case(tmp_path, form):
    """Closed form: 30 kg more under 9.81 in −Y adds 294.3 N to the sum of the support
    reactions, and by moments about grid 1 (the mass at x = 0.3 of a span of 1.0) 88.29 N
    of it to grid 11."""
    def reactions(text):
        path = tmp_path / "g.bdf"
        path.write_text(text)
        cc, bulk = parse_bdf(str(path))
        r = run_sol101(bulk, cc.subcases[0]).reactions
        return r[1][1], r[11][1]

    base = reactions(GRAV.read_text())
    assert sum(base) == pytest.approx(442.5 * 9.81, rel=1e-9)
    assert reactions(_deck(GRAV, form, select=False)) == pytest.approx(base, rel=1e-12)
    heavy = reactions(_deck(GRAV, form))
    assert sum(heavy) - sum(base) == pytest.approx(30.0 * 9.81, rel=1e-9)
    assert heavy[1] - base[1] == pytest.approx(0.3 * 30.0 * 9.81, rel=1e-9)


@pytest.mark.parametrize("form", ["MASSCASE", "MASSSET"])
def test_modes_are_those_of_the_mass_case(tmp_path, form):
    """Two subcases of one deck, the base mass and the mass case.

    Rayleigh's quotient of the base mode on the heavier structure bounds the new first
    frequency from above: f ≤ f0/√(1 + Δm·|φ|²), φ the mass-normalised base mode at the
    added mass (its offset included).  The true mode gives up a little more."""
    text = _deck(MODES, form, select=False)
    text = text.replace("BEGIN BULK", f"SUBCASE 2\n  SPC    = 1\n  METHOD = 1\n  {form} = 5\n"
                                      "BEGIN BULK", 1)
    path = tmp_path / "two.bdf"
    path.write_text(text)
    cc, bulk = parse_bdf(str(path))
    base, heavy = (run_sol103(bulk, sc) for sc in cc.subcases)
    assert (base.massset_sid, heavy.massset_sid) == (None, 5)

    ref_path = tmp_path / "ref.bdf"
    ref_path.write_text(MODES.read_text())
    cc0, bulk0 = parse_bdf(str(ref_path))
    assert np.allclose(base.frequencies_hz, run_sol103(bulk0, cc0.subcases[0]).frequencies_hz,
                       rtol=1e-12)

    from sbeam.assembly.load_vector import build_grid_index
    row = 6 * build_grid_index(bulk)[5]
    phi = np.asarray(base.mode_shapes)[:, 0]
    scale = float(np.sqrt(base.generalized_masses[0]))
    # the mass sits 0.1 ahead of the grid: its z motion is w − 0.1·θy
    z = (phi[row + 2] - 0.1 * phi[row + 4]) / scale
    y = (phi[row + 1] + 0.1 * phi[row + 5]) / scale
    x = phi[row] / scale
    bound = base.frequencies_hz[0] / np.sqrt(1.0 + 200.0 * (x * x + y * y + z * z))
    assert heavy.frequencies_hz[0] < bound < base.frequencies_hz[0]
    assert heavy.frequencies_hz[0] == pytest.approx(bound, rel=0.05)


def test_an_undefined_mass_case_is_refused_in_sol103(tmp_path):
    path = tmp_path / "bad.bdf"
    path.write_text(MODES.read_text().replace("SUBCASE 1\n", "SUBCASE 1\n  MASSCASE = 77\n"))
    with pytest.raises(ValueError, match="77"):
        cc, bulk = parse_bdf(str(path))
        run_sol103(bulk, cc.subcases[0])


# ---------------------------------------------------------------------------
# The structure of the fix: no default mass case; selectors not acted on are listed
# ---------------------------------------------------------------------------

def test_the_mass_assembly_has_no_default_mass_case():
    """Every caller states the mass case of its subcase (rule 3): a call that leaves it
    out is a type error and fails at run time, so no solution can fall back to the base
    mass without saying so."""
    import inspect
    for fn in (mass_matrix.assemble_global_mass, load_vector.assemble_load_vector):
        assert inspect.signature(fn).parameters["massset_sid"].default is inspect.Parameter.empty


@pytest.mark.parametrize("source, command, sol", [
    (GRAV, "METHOD", 101), (GRAV, "TRIM", 101), (GRAV, "GUSTLF", 101), (GRAV, "TRIMWGT", 101),
    (MODES, "LOAD", 103), (MODES, "TRIM", 103), (MODES, "DIVERG", 103), (MODES, "MANVR", 103),
])
def test_a_selector_the_solution_does_not_act_on_is_listed(tmp_path, source, command, sol):
    """Ruling of 2026-12-25 (#153, applied to case control in #157): the job runs, and
    the f06 and a warning name what had no effect."""
    path = tmp_path / "sel.bdf"
    path.write_text(source.read_text().replace("SUBCASE 1\n", f"SUBCASE 1\n  {command} = 77\n"))
    cc, bulk = parse_bdf(str(path))
    assert [(s.subcase_id, s.command, s.value) for s in unused_selectors(cc)] == [(1, command, 77)]
    text = unused_text(cc, bulk)
    assert "C A S E   C O N T R O L   R E A D   A N D   N O T   A C T E D   O N" in text
    assert f"SOL {sol} DOES NOT ACT ON THE COMMANDS BELOW" in text
    assert re.search(rf"\n\s+1\s+{command}\s+77\n", text)
    assert f"case control not acted on in SOL {sol} (listed in the f06): {command}" \
        in unused_message(cc, bulk)
    _cli(path)                                           # the job runs
    assert text in path.with_suffix(".f06").read_text()


@pytest.mark.parametrize("command, owner", [("FREQUENCY", 146), ("SDAMPING", 146),
                                            ("FMETHOD", 145)])
def test_a_selector_of_another_solution_is_refused_by_the_parser(tmp_path, command, owner):
    """The commands of SOL 145 and 146 are refused elsewhere, as before."""
    path = tmp_path / "sel.bdf"
    path.write_text(MODES.read_text().replace("SUBCASE 1\n", f"SUBCASE 1\n  {command} = 77\n"))
    with pytest.raises(ValueError, match=f"{command} = 77 is acted on in SOL {owner} only"):
        parse_bdf(str(path))


@pytest.mark.parametrize("source", [GRAV, MODES, RFA, FLUTTER, GUST])
def test_the_shipped_decks_have_no_such_selector(tmp_path, source):
    path = tmp_path / source.name
    path.write_text(source.read_text())
    cc, _ = parse_bdf(str(path))
    assert unused_selectors(cc) == []
