"""FLUTTER, FLFACT, FMETHOD, PARAM LMODES and VREF (#149): MSC's layouts, every field
read or refused (SB-1).  Pages: MSC Nastran 2024.1 Quick Reference Guide."""
import warnings
from pathlib import Path

import pytest

from sbeam.parser.bdf_reader import parse_bdf, parse_bulk_data
from sbeam.solver.precheck import check_case_control

GOLAND = Path(__file__).parents[2] / "sample" / "goland_wing" / "goland_wing_flutter.bdf"


def _bulk(*cards: str):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return parse_bulk_data(list(cards))


def _deck(*edits: tuple[str, str]):
    text = GOLAND.read_text()
    for old, new in edits:
        assert old in text, old
        text = text.replace(old, new)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return parse_bdf("deck.bdf", text=text)


def _faults(*edits: tuple[str, str]) -> str:
    cc, bulk = _deck(*edits)
    return " ".join(check_case_control(cc, bulk)[0])


class TestFlfact:
    def test_list_form_keeps_the_order_given(self) -> None:
        b = _bulk("FLFACT, 97, .3, .7, 3.5")              # the QRG's example, p. 1817
        assert b.flfacts[97].factors == [0.3, 0.7, 3.5]

    def test_list_form_runs_over_continuations(self) -> None:
        b = _bulk("FLFACT, 3, 1., 2., 3., 4., 5., 6., 7.", "+, 8., 9.")
        assert b.flfacts[3].factors == [float(i) for i in range(1, 10)]

    def test_thru_form_with_fmid_is_the_qrgs_example(self) -> None:
        """FLFACT 201 .200 THRU .100 11 .133333 (p. 1817): FMID = 2·F1·FNF/(F1 + FNF)
        "gives equal values to increments of the reciprocal of Fi" (remark 4)."""
        f = _bulk("FLFACT, 201, .200, THRU, .100, 11, .133333").flfacts[201].factors
        assert len(f) == 11 and f[0] == pytest.approx(0.2) and f[-1] == pytest.approx(0.1)
        steps = [1 / b - 1 / a for a, b in zip(f, f[1:])]
        assert steps == pytest.approx([0.5] * 10, rel=1e-4)

    def test_thru_form_without_fmid_is_equal_steps(self) -> None:
        f = _bulk("FLFACT, 6, 30., THRU, 450., 30").flfacts[6].factors
        assert f == pytest.approx([30.0 + 420.0 * i / 29 for i in range(30)])

    @pytest.mark.parametrize("card, message", [
        ("FLFACT, 1", "no factor is given"),
        ("FLFACT, 0, 1.", "SID must be > 0"),
        ("FLFACT, 1, 1., , 3.", "embedded blank fields are not allowed"),
        ("FLFACT, 1, 1., THRU, 2.", "the THRU form is F1 THRU FNF NF"),
        ("FLFACT, 1, 1., THRU, 2., 0", "NF = 0 must be > 0"),
        ("FLFACT, 1, 1., THRU, 2., 1", "NF = 1 gives one factor"),
        ("FLFACT, 1, 1., THRU, 2., 5, 3.", "FMID = 3 does not lie between"),
        ("FLFACT, 1, 1., THRU, 2., 5, 1.", "leaves factor 5 undefined"),
        ("FLFACT, 1, 1., 2., THRU, 5.", "THRU is read as the third field only"),
        ("FLFACT, 1, 1., THRU, 2., 5, 1.5, 9.", "the THRU form is F1 THRU FNF NF"),
    ])
    def test_refusals(self, card: str, message: str) -> None:
        with pytest.raises(ValueError, match=message):
            _bulk(card)

    def test_duplicate_sid(self) -> None:
        with pytest.raises(ValueError, match="Duplicate FLFACT SID 1"):
            _bulk("FLFACT, 1, 1.", "FLFACT, 1, 2.")


class TestFlutter:
    def test_fields(self) -> None:
        f = _bulk("FLUTTER, 19, PK, 119, 219, 319, L, 5, 1.-4").flutters[19]
        assert (f.method, f.dens, f.mach, f.vel, f.nvalue, f.eps) == (
            "PK", 119, 219, 319, 5, 1e-4)

    def test_defaults(self) -> None:
        f = _bulk("FLUTTER, 1, PK, 1, 2, 3").flutters[1]
        assert f.nvalue is None and f.eps == 1e-3          # p. 1832: EPS default 10⁻³

    @pytest.mark.parametrize("card, message", [
        ("FLUTTER, 1, K, 1, 2, 3", "METHOD = K is the K method"),
        ("FLUTTER, 1, KE, 1, 2, 3", "the KE method"),
        ("FLUTTER, 1, PKNL, 1, 2, 3", "the PK method with no looping"),
        ("FLUTTER, 1, PKS, 1, 2, 3", "the PK sweep method"),
        ("FLUTTER, 1, PKNLS, 1, 2, 3", "sweep method with no looping"),
        ("FLUTTER, 1, , 1, 2, 3", "METHOD = blank is not a flutter method"),
        ("FLUTTER, 1, XX, 1, 2, 3", "METHOD = XX is not a flutter method"),
        ("FLUTTER, 1, PK, , 2, 3", r"DENS \(field 4\) is required"),
        ("FLUTTER, 1, PK, 1, , 3", r"MACH \(field 5\) is required"),
        ("FLUTTER, 1, PK, 1, 2", r"VEL \(field 6\) is required"),
        ("FLUTTER, 1, PK, 1, 2, 0", "VEL = 0 must be > 0"),
        ("FLUTTER, 1, PK, 1, 2, 3, S", "IMETH = S is not supported"),
        ("FLUTTER, 1, PK, 1, 2, 3, TCUB", "IMETH = TCUB is not supported"),
        ("FLUTTER, 1, PK, 1, 2, 3, , 0", "NVALUE = 0 must be > 0"),
        ("FLUTTER, 1, PK, 1, 2, 3, , 25.0", "OMAX belongs to the PKS and PKNLS"),
        ("FLUTTER, 1, PK, 1, 2, 3, , , 0.", "EPS = 0 must be > 0"),
        ("FLUTTER, 0, PK, 1, 2, 3", "SID must be > 0"),
    ])
    def test_refusals(self, card: str, message: str) -> None:
        with pytest.raises(ValueError, match=message):
            _bulk(card)

    def test_duplicate_sid(self) -> None:
        with pytest.raises(ValueError, match="Duplicate FLUTTER SID 1"):
            _bulk("FLUTTER, 1, PK, 1, 2, 3", "FLUTTER, 1, PK, 1, 2, 3")


class TestDeck:
    def test_sample_deck_parses_and_is_runnable(self) -> None:
        cc, bulk = _deck()
        assert cc.sol == 145 and cc.subcases[0].fmethod_sid == 10
        assert bulk.flutters[10].vel == 13 and len(bulk.flfacts[13].factors) == 11
        assert check_case_control(cc, bulk)[0] == []

    def test_sol_name(self) -> None:
        cc, _ = _deck(("SOL 145", "SOL SEFLUTTR"))          # QRG Table 2
        assert cc.sol == 145

    @pytest.mark.parametrize("edits, message", [
        ((("  FMETHOD = 10\n", ""),), "no FMETHOD selected"),
        ((("  METHOD = 1\n", ""),), "no METHOD selected"),
        ((("  FMETHOD = 10\n", "  FMETHOD = 99\n"),), "FMETHOD = 99 names no FLUTTER card"),
        ((("FLFACT, 12, 0.5\n", ""),), "MACH = 12 names no FLFACT"),
        ((("FLFACT, 11, 1.0", "FLFACT, 11, 0.0"),), "0 is not a valid density ratio"),
        ((("FLFACT, 12, 0.5", "FLFACT, 12, 1.2"),), "Mach 1.2 is not subsonic"),
        ((("FLFACT, 12, 0.5", "FLFACT, 12, -0.1"),), "-0.1 is not a valid mach"),
        ((("100.0, THRU, 200.0, 11", "100.0, -150.0"),),
         "the velocity -150 is negative, which asks MSC for the flutter eigenvector"),
        ((("100.0, THRU, 200.0, 11", "100.0, 0.0"),), "0 is not a valid vel"),
        ((("100.0, THRU, 200.0, 11", "100.0, 120.0, 100.0"),), "a value is given twice"),
        ((("  FMETHOD = 10\n", "  FMETHOD = 10\n  SDAMPING = 7\n"),),
         "SDAMPING = 7 names no TABDMP1"),
        ((("  FMETHOD = 10\n", "  FMETHOD = 10\n  LOAD = 3\n"),),
         "LOAD = 3 is not acted on in SOL 145"),
    ])
    def test_faults_before_any_solve(self, edits, message: str) -> None:
        assert message in _faults(*edits)

    def test_flutter_cards_outside_sol_145_are_refused(self) -> None:
        with pytest.raises(ValueError, match="FLUTTER, FLFACT: these cards are acted on "
                                             "in SOL 145 only"):
            _deck(("SOL 145", "SOL 103"), ("  FMETHOD = 10\n", "  MODEXP(OP4) = 1\n"))

    def test_fmethod_outside_sol_145_is_refused(self) -> None:
        with pytest.raises(ValueError, match="FMETHOD = 10 is acted on in SOL 145 only"):
            _deck(("SOL 145", "SOL 103"),
                  ("  FMETHOD = 10\n", "  FMETHOD = 10\n  MODEXP(OP4) = 1\n"),
                  ("FLUTTER, 10, PK, 11, 12, 13\n", ""),
                  ("FLFACT, 11, 1.0\n", ""), ("FLFACT, 12, 0.5\n", ""),
                  ("FLFACT, 13, 100.0, THRU, 200.0, 11\n", ""))

    def test_sol_146_input_is_refused_in_sol_145(self) -> None:
        with pytest.raises(ValueError, match="PARAM,Q is the flight condition of SOL 146"):
            _deck(("ENDDATA", "PARAM, Q, 1000.\nENDDATA"))
        with pytest.raises(ValueError, match="FREQ1: these cards are acted on in SOL 146"):
            _deck(("ENDDATA", "FREQ1, 5, 0.1, 0.1, 10\nENDDATA"))
        with pytest.raises(ValueError, match="GUST = 3 is acted on in SOL 146 only"):
            _deck(("  FMETHOD = 10\n", "  FMETHOD = 10\n  GUST = 3\n"))

    def test_tabdmp1_and_sdamping_are_read_in_sol_145(self) -> None:
        cc, bulk = _deck(("  FMETHOD = 10\n", "  FMETHOD = 10\n  SDAMPING = 7\n"),
                         ("ENDDATA", "TABDMP1, 7\n+, 0.0, 0.02, 100.0, 0.02, ENDT\nENDDATA"))
        assert cc.subcases[0].sdamp_sid == 7 and 7 in bulk.tabdmp1s
        assert check_case_control(cc, bulk)[0] == []


class TestParams:
    def test_lmodes_and_vref_are_read_in_sol_145(self) -> None:
        _, bulk = _deck(("ENDDATA", "PARAM, LMODES, 8\nPARAM, VREF, 0.5144\nENDDATA"))
        assert (bulk.param_lmodes, bulk.param_vref) == (8, 0.5144)

    def test_lmodes_zero_is_mscs_default_and_asks_for_nothing(self) -> None:
        _, bulk = _deck(("ENDDATA", "PARAM, LMODES, 0\nENDDATA"))
        assert bulk.param_lmodes is None

    @pytest.mark.parametrize("card, message", [
        ("PARAM, LMODES, -1", "the value must be >= 0"),
        ("PARAM, VREF, 0.", "a value > 0 is needed"),
        ("PARAM, VREF", "a value > 0 is needed"),
    ])
    def test_refusals(self, card: str, message: str) -> None:
        with pytest.raises(ValueError, match=message):
            _deck(("ENDDATA", card + "\nENDDATA"))

    def test_given_twice_with_different_values(self) -> None:
        with pytest.raises(ValueError, match="PARAM,VREF is given twice"):
            _deck(("ENDDATA", "PARAM, VREF, 2.\nPARAM, VREF, 3.\nENDDATA"))
        with pytest.raises(ValueError, match="PARAM,LMODES is given twice"):
            _deck(("ENDDATA", "PARAM, LMODES, 4\nPARAM, LMODES, 6\nENDDATA"))

    @pytest.mark.parametrize("name, value", [("LMODES", "8"), ("VREF", "2.")])
    def test_outside_sol_145_they_are_refused(self, name: str, value: str) -> None:
        with pytest.raises(ValueError, match=f"PARAM,{name} is acted on in SOL 145 only"):
            _deck(("SOL 145", "SOL 103"), ("  FMETHOD = 10\n", "  MODEXP(OP4) = 1\n"),
                  ("FLUTTER, 10, PK, 11, 12, 13\n", ""), ("FLFACT, 11, 1.0\n", ""),
                  ("FLFACT, 12, 0.5\n", ""), ("FLFACT, 13, 100.0, THRU, 200.0, 11\n", ""),
                  ("ENDDATA", f"PARAM, {name}, {value}\nENDDATA"))

    def test_vref_in_case_control_is_refused(self) -> None:
        with pytest.raises(ValueError, match="PARAM,VREF in case control is not read"):
            _deck(("SUBCASE 1\n", "PARAM, VREF, 2.\nSUBCASE 1\n"))


def test_suport_is_refused() -> None:
    """Rigid-body modes are those the SPC set leaves free, as in SOL 146 (review of
    #149)."""
    assert "SUPORT is not acted on in SOL 145" in _faults(("ENDDATA", "SUPORT, 1, 3\nENDDATA"))


@pytest.mark.parametrize("first, second", [("0", "2"), ("2", "0")])
def test_lmodes_twice_with_different_values_is_refused_whatever_the_order(first, second):
    with pytest.raises(ValueError, match="PARAM,LMODES is given twice"):
        _deck(("ENDDATA", f"PARAM, LMODES, {first}\nPARAM, LMODES, {second}\nENDDATA"))
