"""RFAFIT, an sbeam extension (#147; design note ``rfa_state_space.md`` D3): fields NLAG,
SLOPE, NGUST, then up to five lag roots.  No vendor defines the name (SB-2)."""
import warnings
from pathlib import Path

import pytest

from sbeam.parser.bdf_reader import parse_bdf
from sbeam.solver.precheck import check_case_control

SAMPLE = Path(__file__).parents[2] / "sample" / "goland_wing" / "goland_wing_rfa.bdf"


def _deck(tmp_path, swaps=(), drop=()):
    text = SAMPLE.read_text()
    for old, new in swaps:
        assert text.count(old) == 1, old
        text = text.replace(old, new)
    lines = [ln for ln in text.splitlines() if not any(ln.startswith(d) for d in drop)]
    path = tmp_path / "deck.bdf"
    path.write_text("\n".join(lines) + "\n")
    return path


def _parse(path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return parse_bdf(str(path))


class TestRead:
    def test_the_sample(self, tmp_path):
        card = _parse(_deck(tmp_path))[1].rfafit
        assert (card.nlag, card.slope, card.ngust, card.roots) == (4, True, 8, [])

    @pytest.mark.parametrize("line, expected", [
        ("RFAFIT", (4, True, [])),
        ("RFAFIT, 6", (6, True, [])),
        ("RFAFIT, , NO", (4, False, [])),
        ("RFAFIT, , no, , 0.1, 0.4", (2, False, [0.1, 0.4])),
        ("RFAFIT, 3, YES, 6, 0.05, 0.2, 0.9", (3, True, [0.05, 0.2, 0.9])),
    ])
    def test_fields_and_defaults(self, tmp_path, line, expected):
        card = _parse(_deck(tmp_path, [("RFAFIT, 4, YES", line)]))[1].rfafit
        assert (card.nlag, card.slope, card.roots) == expected

    def test_ngust(self, tmp_path):
        card = _parse(_deck(tmp_path, [("RFAFIT, 4, YES", "RFAFIT, 3, YES, 6")]))[1].rfafit
        assert (card.nlag, card.ngust) == (3, 6)


@pytest.mark.parametrize("line, text", [
    ("RFAFIT, 0", "NLAG = 0 must be 1 to 12"),
    ("RFAFIT, 13", "NLAG = 13 must be 1 to 12"),
    ("RFAFIT, 4, MAYBE", "SLOPE = 'MAYBE' must be YES or NO"),
    ("RFAFIT, 3, YES, , 0.1, 0.4", "NLAG = 3 but 2 lag roots are listed"),
    ("RFAFIT, , YES, , 0.1, -0.4", "lag root -0.4 must be > 0"),
    ("RFAFIT, , YES, , 0.1, 0.1", "a lag root is repeated"),
    ("RFAFIT, , YES, , 0.1, , 0.4", "a blank field ends"),
    ("RFAFIT, , YES, 0", "NGUST = 0 must be 1 to 12"),
    ("RFAFIT, , YES, 13", "NGUST = 13 must be 1 to 12"),
    ("RFAFIT, 4, YES\n+, 0.3", "a continuation line is not part of the card"),
    ("RFAFIT, 4, YES\nRFAFIT, 5", "Duplicate RFAFIT"),
])
def test_refused(tmp_path, line, text):
    with pytest.raises(ValueError, match=text):
        _parse(_deck(tmp_path, [("RFAFIT, 4, YES", line)]))


class TestRequest:
    """A card that would not be acted on stops the run before the first solve (SB-1)."""

    def _faults(self, path):
        cc, bulk = _parse(path)
        return check_case_control(cc, bulk)[0]

    def test_the_sample_is_runnable(self, tmp_path):
        assert self._faults(_deck(tmp_path)) == []

    def test_no_modexp(self, tmp_path):
        """The reader refuses the MKAERO1 table first: the fit needs the same request."""
        with pytest.raises(ValueError, match="no SOL 103 subcase has MODEXP"):
            _parse(_deck(tmp_path, [("  MODEXP(OP4) = 1\n", "")]))

    def test_too_few_reduced_frequencies(self, tmp_path):
        path = _deck(tmp_path, [("+, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5", "+, 0.1, 0.5"),
                                ("RFAFIT, 4, YES", "RFAFIT, 4, NO")],
                     drop=("+, 0.65",))
        text = path.read_text().replace("MKAERO1, 0.0, 0.5\nRFAFIT", "RFAFIT")
        text = text.replace("MKAERO1, 0.0, 0.5\n$ Roger", "$ Roger")
        path.write_text(text)
        faults = self._faults(path)
        assert any("Mach 0 has 2 reduced frequencies on MKAERO1, 4 equations for 6 "
                   "unknowns of each element (NLAG)" in f for f in faults), faults
        assert any("4 equations for 9 unknowns of each element (NGUST)" in f
                   for f in faults), faults

    def test_another_solution_refuses_the_card(self, tmp_path):
        v30 = Path(__file__).parents[1] / "integration" / "bdf" / "v30_goland_gust.bdf"
        path = tmp_path / "g.bdf"
        path.write_text(v30.read_text().replace("BEGIN BULK", "BEGIN BULK\nRFAFIT"))
        faults = self._faults(path)
        assert any("RFAFIT: the fit is written with the modal model of SOL 103" in f
                   for f in faults)
