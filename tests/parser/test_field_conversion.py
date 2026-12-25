"""A field that does not convert is reported with its card and field (#143 item 3).

The class is every bulk-data card: the handlers convert with ``int()`` and ``float()``,
whose own errors name neither card nor field (process rule 9).  ``bdf_reader`` rewrites
them in the one loop every card passes through.
"""
import pytest

from sbeam.parser.bdf_reader import HANDLED_CARDS, _read_cards


@pytest.mark.parametrize("lines, match", [
    (["AERO, 0., 50.0, 1.0, 1.225, 0, 0"],
     r"AERO field 2: '0\.' is not an integer \(card: AERO, 0\., 50\.0, 1\.0, 1\.225, 0, 0\)"),
    (["AERO, 0, 5x.0, 1.0, 1.225"], r"AERO field 3: '5x\.0' is not a number"),
    (["GRID, 1, , 0., abc, 0."], r"GRID field 5: 'abc' is not a number"),
    (["GRID, 1.5, , 0., 0., 0."], r"GRID field 2: '1\.5' is not an integer"),
    (["MKAERO1, .5", "+, .1, k2"], r"MKAERO1 continuation 1 field 3: 'k2' is not a number"),
    (["CBAR, 1, 1, 1, two, 0., 1., 0."], r"CBAR field 5: 'two' is not an integer"),
    (["CONM2, 1, 2, , 10.", "+, 1., 0., 2q"], r"CONM2 continuation 1 field 4: '2q' is not"),
])
def test_the_error_names_card_and_field(lines, match):
    with pytest.raises(ValueError, match=match):
        _read_cards(lines)


def test_a_handlers_own_error_passes_through_unchanged():
    with pytest.raises(ValueError, match="^MKAERO1") as exc:
        _read_cards(["MKAERO1, 1.5", "+, .1"])
    assert "is not a number" not in str(exc.value)


@pytest.mark.parametrize("card", sorted(HANDLED_CARDS))
def test_no_card_lets_a_bare_conversion_error_out(card):
    """Every card sbeam reads, with text no field can hold in each of fields 2 to 9 and in
    a continuation: whatever is raised names the card."""
    for i in range(1, 9):
        for cont in ([], [",".join(["+"] + ["1"] * 8)]):
            fields = [card] + ["1"] * 8
            rows = [",".join(fields)] + cont
            if cont and i % 2:
                rows[1] = ",".join(["+"] + ["1"] * (i - 1) + ["?x?"] + ["1"] * (8 - i))
            else:
                fields[i] = "?x?"
                rows[0] = ",".join(fields)
            try:
                _read_cards(rows)
            except ValueError as exc:
                text = str(exc)
                assert not text.startswith(("invalid literal", "could not convert")), text
            except NotImplementedError:
                pass
