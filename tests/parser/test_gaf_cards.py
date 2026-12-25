"""MKAERO1 and AERO in MSC's layout (#12; gates G1 and G2 of ``matrix_gaf_export.md``).

MKAERO1: [MSC-QRG-2024-1] p. 2257.  AERO: p. 1118.
"""
import warnings
from pathlib import Path

import pytest

from sbeam.parser.bdf_reader import parse_bdf, parse_bulk_data
from sbeam.parser.bulk_xref import gaf_pairs

WING = Path(__file__).parents[1] / "integration" / "bdf" / "gaf_table_wing.bdf"


def _deck(tmp_path, swap=None, drop=(), add=(), case=None):
    """The wing deck with whole bulk lines swapped, dropped or added."""
    out = []
    for ln in WING.read_text().splitlines():
        if case is not None and ln.startswith("MODEXP"):
            ln = case
        if any(ln.startswith(d) for d in drop):
            continue
        out.append((swap or {}).get(ln, ln))
        if ln.startswith("BEGIN BULK"):
            out += list(add)
    path = tmp_path / "deck.bdf"
    path.write_text("\n".join(out) + "\n")
    return path


def _parse(path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return parse_bdf(str(path))


def _table(*cards):
    """MKAERO1 cards alone, read without the cross-checks (no model around them)."""
    from sbeam.parser.bdf_reader import _read_cards
    return _read_cards([ln for card in cards for ln in card])


# ---------------------------------------------------------------------------
# G1: the QRG's own example
# ---------------------------------------------------------------------------

def test_g1_qrg_example_gives_every_combination():
    """QRG p. 2257: ``MKAERO1 .1 .7`` / ``.3 .6 1.0``; remark 2: all combinations."""
    bulk = _table(["MKAERO1, .1, .7", "+, .3, .6, 1.0"])
    assert gaf_pairs(bulk) == [(0.1, 0.3), (0.1, 0.6), (0.1, 1.0),
                               (0.7, 0.3), (0.7, 0.6), (0.7, 1.0)]


def test_g1_fixed_field_example_reads_the_same():
    bulk = _table(["MKAERO1       .1      .7", "              .3      .6     1.0"])
    assert bulk.mkaero1s[0].machs == [0.1, 0.7] and bulk.mkaero1s[0].ks == [0.3, 0.6, 1.0]


def test_several_cards_are_kept_in_deck_order():
    _cc, bulk = _parse(WING)
    assert [(c.machs, c.ks) for c in bulk.mkaero1s] == [([0.5], [0.1, 0.3, 1.0]),
                                                       ([0.0, 0.5], [0.05])]
    assert bulk.aero is not None and bulk.aero.refc == 1.0
    assert bulk.aero.velocity == 50.0 and bulk.aero.rhoref == 1.225


def test_mach_zero_is_accepted():
    """Registered deviation: the QRG prints "Real > 0.0" (D2)."""
    assert _table(["MKAERO1, 0.", "+, .2"]).mkaero1s[0].machs == [0.0]


# ---------------------------------------------------------------------------
# G2: refusals, each naming the card and the field
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("card, message", [
    (["MKAERO1, .1, .7"], r"continuation line with the reduced frequencies is required"),
    (["MKAERO1, .1", "+"], r"continuation line with the reduced frequencies is required"),
    (["MKAERO1, .1", "+, 0.0"], r"reduced frequency 0\.0 must be > 0\.0"),
    (["MKAERO1, .1", "+, .2, -.1"], r"reduced frequency -0\.1 must be > 0\.0"),
    (["MKAERO1, 1.0", "+, .2"], r"Mach 1\.0 is not supported"),
    (["MKAERO1, -.1", "+, .2"], r"Mach numbers must be non-negative"),
    (["MKAERO1, .1, , .3", "+, .2"], r"a blank field ends the list.*Mach numbers"),
    (["MKAERO1, .1", "+, .2, , .3"], r"a blank field ends the list.*reduced frequencies"),
    (["MKAERO1", "+, .2"], r"no Mach number given"),
    (["MKAERO1, .1", "+, .2", "+, .3"], r"continuation line 2 is not part of MKAERO1"),
    (["MKAERO1, .1, .1", "+, .2"], r"a Mach number is repeated"),
    (["MKAERO1, .1", "+, .2, .2"], r"a reduced frequency is repeated"),
])
def test_g2_mkaero1_refusals(card, message):
    with pytest.raises(ValueError, match=message):
        _table(card)


def test_g2_a_pair_given_by_two_cards_is_refused(tmp_path):
    path = _deck(tmp_path, swap={"MKAERO1, 0.0, .5": "MKAERO1, 0.0, .5", "+, .05": "+, .3"})
    with pytest.raises(ValueError, match=r"pair \(Mach 0\.5, k 0\.3\) is given by more than "
                                         "one card"):
        _parse(path)


def test_g2_mkaero1_without_modexp_is_refused(tmp_path):
    with pytest.raises(ValueError, match="MKAERO1 card.*no SOL 103 subcase has MODEXP"):
        _parse(_deck(tmp_path, case="$ no MODEXP"))


def test_g2_mkaero1_in_a_sol_144_deck_is_refused(tmp_path):
    text = WING.read_text().replace("SOL 103", "SOL 144")
    path = tmp_path / "d.bdf"
    path.write_text(text)
    with pytest.raises(ValueError, match="MODEXP"):          # MODEXP itself needs SOL 103
        _parse(path)


def test_g2_mkaero1_needs_aero_and_aero_needs_mkaero1(tmp_path):
    with pytest.raises(ValueError, match="MKAERO1 card.*no AERO card"):
        _parse(_deck(tmp_path, drop=("AERO,",)))
    with pytest.raises(ValueError, match="AERO card present but no MKAERO1"):
        _parse(_deck(tmp_path, drop=("MKAERO1", "+, .1, .3, 1.0", "+, .05")))


def test_g2_aero_acsid_is_refused_outside_sol_146(tmp_path):
    """A non-zero ACSID is the gust direction of SOL 146 (#16); here it would not be
    acted on."""
    path = _deck(tmp_path, swap={"AERO, 0, 50.0, 1.0, 1.225, 0, 0":
                                 "AERO, 1, 50.0, 1.0, 1.225, 0, 0"})
    with pytest.raises(ValueError, match=r"ACSID = 1 is not supported in SOL 103"):
        _parse(path)


def test_g2_aero_and_aeros_refc_must_agree(tmp_path):
    path = _deck(tmp_path, swap={"AERO, 0, 50.0, 1.0, 1.225, 0, 0":
                                 "AERO, 0, 50.0, 1.2, 1.225, 0, 0"})
    with pytest.raises(ValueError, match=r"AERO REFC = 1\.2 and AEROS REFC = 1\.0 differ"):
        _parse(path)


@pytest.mark.parametrize("card, message", [
    ("AERO, 0, 50.0, 1.0, 1.225, 1, 0", r"SYMXZ = 1 is not supported"),
    ("AERO, 0, 50.0, 1.0, 1.225, 0, -1", r"SYMXY = -1 is not supported"),
    ("AERO, -1, 50.0, 1.0, 1.225", r"ACSID = -1 must be >= 0"),
    ("AERO, 0, 50.0, , 1.225", r"REFC \(field 4\) is required"),
    ("AERO, 0, 50.0, 0.0, 1.225", r"REFC must be > 0\.0"),
    ("AERO, 0, 50.0, 1.0", r"RHOREF \(field 5\) is required"),
    ("AERO, 0, -5.0, 1.0, 1.225", r"VELOCITY must be > 0\.0 or blank"),
    ("AERO, 0, 50.0, 1.0, 1.225, 0, 0, 7", r"field 8 \('7'\) is not read"),
])
def test_g2_aero_refusals(card, message):
    with pytest.raises(ValueError, match=message):
        parse_bulk_data([card, "MKAERO1, .1", "+, .2"])


def test_a_second_aero_is_refused():
    with pytest.raises(ValueError, match="Duplicate AERO"):
        parse_bulk_data(["AERO, 0, , 1.0, 1.0", "AERO, 0, , 1.0, 1.0"])


def test_aero_velocity_may_be_blank():
    from sbeam.parser.bdf_reader import _read_cards
    assert _read_cards(["AERO, , , 2.0, 1.0"]).aero.velocity is None


def test_machs_the_aero_model_cannot_tell_apart_are_refused(tmp_path):
    path = _deck(tmp_path, swap={"MKAERO1, 0.0, .5": "MKAERO1, 0.0, .5000001"})
    with pytest.raises(ValueError, match="differ by less than 1e-6"):
        _parse(path)


# ---------------------------------------------------------------------------
# Refused before any solve (precheck.require_runnable)
# ---------------------------------------------------------------------------

def test_precheck_passes_the_deck_as_written():
    """k > 0 is computed since #14."""
    from sbeam.solver.precheck import check_case_control
    cc, bulk = _parse(WING)
    assert check_case_control(cc, bulk) == ([], [])


def test_precheck_refuses_a_strip_body_with_mkaero1():
    """A PSTRIP panel has no unsteady aerodynamics; listed before any solve."""
    from sbeam.solver.precheck import check_case_control
    cc, bulk = _parse(WING)
    bulk.pstrips[bulk.caero1s[200].pid] = object()          # type: ignore[assignment]
    errors, _ = check_case_control(cc, bulk)
    assert len(errors) == 1 and errors[0].startswith("CAERO1 200 is a PSTRIP strip body")


def test_precheck_refuses_modexp_without_op4_in_any_subcase(tmp_path):
    from sbeam.solver.precheck import check_case_control
    cc, bulk = _parse(_deck(tmp_path, case="SUBCASE 1\nMODEXP(OP4) = 1\nSUBCASE 2\n"
                                           "MODEXP(UF) = 1"))
    errors, _ = check_case_control(cc, bulk)
    assert any(e.startswith("Subcase 2: the MKAERO1 table is written as QHHL") for e in errors)
    assert not any(e.startswith("Subcase 1:") for e in errors)


def test_precheck_passes_a_deck_without_mkaero1(tmp_path):
    from sbeam.solver.precheck import check_case_control
    cc, bulk = _parse(_deck(tmp_path, drop=("MKAERO1", "+, .1, .3, 1.0", "+, .05", "AERO,")))
    assert check_case_control(cc, bulk) == ([], [])
