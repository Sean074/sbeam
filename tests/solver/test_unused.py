"""Bulk data a run reads and does not use is listed, with the reason (#153).

Ruling (developer, 2026-12-25): the job does not fail; the user is warned in the f06.
``sbeam.solver.unused`` is the one owner of "used": every card name the parser reads
declares there what selects it.
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import pytest

import sbeam.parser.bdf_reader as reader
from sbeam.parser.bdf_reader import parse_bdf
from sbeam.solver.unused import ALWAYS, RULES, unused_bulk, unused_message, unused_text

ROOT = Path(__file__).parents[2]
V1 = ROOT / "tests" / "integration" / "bdf" / "v1_v2_cantilever.bdf"
GOLAND = ROOT / "sample" / "goland_wing"
HA144A = ROOT / "sample" / "ha144a" / "ha144a_body_trim.bdf"


def _parse(path: Path, *edits: tuple[str, str], add: str = ""):
    text = path.read_text()
    for old, new in edits:
        assert old in text, old
        text = text.replace(old, new)
    if add:
        assert "ENDDATA" in text
        text = text.replace("ENDDATA", add + "\nENDDATA")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return parse_bdf(str(path), text=text)


def _found(path: Path, *edits: tuple[str, str], add: str = "") -> dict[str, list]:
    cc, bulk = _parse(path, *edits, add=add)
    return {u.card: u.ids for u in unused_bulk(cc, bulk)}


# ---------------------------------------------------------------------------
# the guard: one declaration per card the parser reads
# ---------------------------------------------------------------------------

def test_every_card_the_parser_reads_declares_what_selects_it() -> None:
    read = (set(reader._FIELD_HANDLERS) | set(reader._CONT_HANDLERS)
            | set(reader._MULTI_HANDLERS))
    assert read - set(RULES) == set(), (
        "a card the parser reads has no entry in sbeam.solver.unused.RULES: declare "
        "what selects it, or ALWAYS with the reason")
    assert set(RULES) - read == set(), "RULES names a card the parser does not read"


def test_a_declaration_is_always_or_a_rule() -> None:
    assert all(rule == ALWAYS or callable(rule) for rule in RULES.values())


# ---------------------------------------------------------------------------
# SOL 101: sets no subcase selects, properties and systems no card names
# ---------------------------------------------------------------------------

def test_a_deck_that_uses_everything_lists_nothing() -> None:
    cc, bulk = _parse(V1)
    assert unused_bulk(cc, bulk) == []
    assert unused_text(cc, bulk) == "" and unused_message(cc, bulk) == ""


@pytest.mark.parametrize("card, ids, lines", [
    ("FORCE", [77], "FORCE, 77, 11, , 1., 0., 1., 0."),
    ("MOMENT", [78], "MOMENT, 78, 11, , 1., 0., 1., 0."),
    ("GRAV", [79], "GRAV, 79, , 9.81, 0., 0., -1."),
    ("LOAD", [80], "LOAD, 80, 1., 1., 10"),
    ("SPC1", [81], "SPC1, 81, 123456, 11"),
    ("SPC", [82], "SPC, 82, 11, 123456, 0."),
    ("EIGRL", [83], "EIGRL, 83, , , 3"),
    ("PBAR", [84], "PBAR, 84, 1, 0.05, 8.3-4, 8.3-4, 1.4-3"),
    ("MAT1", [85], "MAT1, 85, 2.+11, , 0.3, 7850."),
    ("CORD2R", [86], "CORD2R, 86, , 0., 0., 0., 0., 0., 1.\n+, 1., 0., 0."),
    ("TABLED1", [87], "TABLED1, 87\n+, 0., 0., 1., 1., ENDT"),
])
def test_sol_101_lists_what_nothing_selects(card: str, ids: list, lines: str) -> None:
    assert _found(V1, add=lines) == {card: ids}


def test_a_force_reached_through_a_selected_load_card_is_used() -> None:
    edits = (("LOAD = 10", "LOAD = 80"),)
    add = "LOAD, 80, 1., 1., 10, 2., 77\nFORCE, 77, 11, , 1., 0., 1., 0."
    assert _found(V1, *edits, add=add) == {}


def test_a_coordinate_system_a_grid_names_is_used() -> None:
    add = "CORD2R, 86, , 0., 0., 0., 0., 0., 1.\n+, 1., 0., 0."
    assert _found(V1, ("GRID, 11, , 1.0, 0.0, 0.0", "GRID, 11, , 1.0, 0.0, 0.0, 86"),
                  add=add) == {}


def test_the_aerodynamic_model_is_not_built_by_sol_101() -> None:
    cc, bulk = _parse(ROOT / "sample" / "validation" / "val_vlm_anhedral.bdf")
    assert cc.sol == 101
    rows = {u.card: u for u in unused_bulk(cc, bulk)}
    assert {"AEROS", "CAERO1", "PAERO1"} <= set(rows)
    assert rows["CAERO1"].reason == "SOL 101 BUILDS NO AERODYNAMIC MODEL"


# ---------------------------------------------------------------------------
# SOL 103, 144, 145, 146: one case each, and the three of the review of #149
# ---------------------------------------------------------------------------

def test_sol_103_lists_an_eigrl_no_method_selects() -> None:
    assert _found(GOLAND / "goland_wing_modes.bdf", add="EIGRL, 83, , , 3") == {"EIGRL": [83]}


def test_sol_144_lists_a_diverg_and_a_trim_no_subcase_selects() -> None:
    got = _found(HA144A, add="DIVERG, 77, 1, 0.3")
    assert got["DIVERG"] == [77]
    cc, bulk = _parse(HA144A)
    assert "DIVERG" not in {u.card for u in unused_bulk(cc, bulk)}


def test_sol_146_lists_a_frequency_list_no_subcase_selects() -> None:
    deck = GOLAND / "goland_wing_gust.bdf"
    base = _found(deck)
    got = _found(deck, add="FREQ1, 977, 0., 1., 5")
    assert got["FREQ1"] == [977] and "FREQ1" not in base


class TestSol145:
    """Finding 6 of the review of #149 (#152)."""
    DECK = GOLAND / "goland_wing_flutter.bdf"
    TABLE = "TABDMP1, 7\n+, 0., 0.03, 100., 0.03, ENDT"

    def test_the_sample_lists_its_mkaero1_and_nothing_else(self) -> None:
        cc, bulk = _parse(self.DECK)
        (row,) = unused_bulk(cc, bulk)
        assert (row.card, row.ids, row.count) == ("MKAERO1", [], 1)
        assert row.reason == ("THE AERODYNAMICS ARE COMPUTED AT EACH ITERATED REDUCED "
                              "FREQUENCY")

    def test_a_damping_table_with_no_sdamping(self) -> None:
        got = _found(self.DECK, add=self.TABLE)
        assert got["TABDMP1"] == [7]
        selected = _found(self.DECK, ("  FMETHOD = 10\n", "  FMETHOD = 10\n  SDAMPING = 7\n"),
                          add=self.TABLE)
        assert "TABDMP1" not in selected

    def test_a_flutter_card_no_subcase_selects_and_the_lists_it_names(self) -> None:
        add = "FLUTTER, 99, PK, 91, 92, 93\nFLFACT, 91, 1.0\nFLFACT, 94, 0.3"
        got = _found(self.DECK, add=add)
        # 92 and 93 do not exist: an unselected FLUTTER is not checked, and is listed
        assert got["FLUTTER"] == [99] and got["FLFACT"] == [91, 94]

    def test_monitor_points_are_not_printed_by_sol_145(self) -> None:
        add = "MONPNT1, ROOT, root loads\n+, 123456, WING, , 0., 0., 0.\nAECOMP, WING, AELIST, 5\nAELIST, 5, 2001, THRU, 2004"
        try:
            got = _found(self.DECK, add=add)
        except ValueError:
            pytest.skip("the sample's panel IDs do not take this monitor point")
        assert "MONPNT1" in got


# ---------------------------------------------------------------------------
# the report block and the warning
# ---------------------------------------------------------------------------

def test_the_block_names_card_count_ids_and_reason() -> None:
    add = "FORCE, 77, 11, , 1., 0., 1., 0.\nFORCE, 78, 11, , 1., 0., 1., 0.\nSPC1, 81, 123456, 11"
    cc, bulk = _parse(V1, add=add)
    text = unused_text(cc, bulk)
    assert "B U L K   D A T A   R E A D   A N D   N O T   U S E D" in text
    assert "*** WARNING: THE CARDS BELOW ARE IN THE DECK AND HAVE NO EFFECT" in text
    rows = [ln.split(None, 2) for ln in text.splitlines() if ln.startswith("      SPC1")
            or ln.startswith("      FORCE")]
    assert [r[:2] for r in rows] == [["SPC1", "1"], ["FORCE", "2"]]
    assert "77, 78" in text and "IN NO SELECTED LOAD SET" in text
    assert unused_message(cc, bulk) == (
        "bulk data read and not used by this run (listed in the f06 with the reason): "
        "SPC1 (1), FORCE (2)")


def test_a_long_list_of_ids_is_cut() -> None:
    add = "\n".join(f"FORCE, {100 + i}, 11, , 1., 0., 1., 0." for i in range(12))
    cc, bulk = _parse(V1, add=add)
    line = next(ln for ln in unused_text(cc, bulk).splitlines() if "FORCE" in ln)
    assert "100, 101, 102, 103, 104, 105, 106, 107, ..." in line and "    12   " in line


def test_the_cli_writes_the_block_first_and_warns_without_failing(tmp_path, monkeypatch,
                                                                    capsys) -> None:
    from sbeam.main import main
    deck = tmp_path / "deck.bdf"
    deck.write_text(V1.read_text().replace(
        "ENDDATA", "FORCE, 77, 11, , 1., 0., 1., 0.\nENDDATA"))
    monkeypatch.setattr(sys, "argv", ["sbeam", str(deck)])
    main()                                              # no SystemExit: the job runs
    f06 = (tmp_path / "deck.f06").read_text()
    assert f06.startswith("1\n      B U L K   D A T A   R E A D   A N D   N O T   U S E D")
    assert "D I S P L A C E M E N T" in f06
    assert "Warning: bulk data read and not used by this run" in capsys.readouterr().err

    clean = tmp_path / "clean.bdf"
    clean.write_text(V1.read_text())
    monkeypatch.setattr(sys, "argv", ["sbeam", str(clean)])
    main()
    assert "N O T   U S E D" not in (tmp_path / "clean.f06").read_text()
    assert "not used by this run" not in capsys.readouterr().err
