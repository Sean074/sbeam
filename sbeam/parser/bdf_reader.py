"""BDF reader entry points and bulk-card dispatch.

``parse_bdf`` / ``parse_bulk_file`` / ``parse_bulk_data`` are the public API
(``docs/10_standard/11_python_api.md``).  Card handlers live in family modules
(``bulk_structural``, ``bulk_aero``, ``bulk_trim``); cross-card checks run once every card
is read (``bulk_xref``); field utilities are in ``bulk_fields`` (#48).
"""
import difflib
import os
import re
import warnings
from collections import Counter
from contextlib import contextmanager
from typing import Generator, Optional

from sbeam.model.bulk_data import BulkData
from sbeam.parser import (
    bulk_aero, bulk_dmi, bulk_dynamic, bulk_flutter, bulk_structural, bulk_trim,
)
from sbeam.parser.bulk_fields import ContHandler, FieldHandler, MultiHandler, iter_cards, split_line
from sbeam.parser.bulk_xref import check_frame_orientations, cross_reference
from sbeam.types import StrPath
from sbeam.parser.case_control import CaseControl, case_control_command, parse_case_control


#: INCLUDE nesting limit: "the nested depth level must not be greater than 10" (QRG p.1984).
_MAX_INCLUDE_DEPTH = 10
_INCLUDE = re.compile(r"\s*INCLUDE\b", re.IGNORECASE)

#: NASTRAN bulk cards sbeam recognises but does not implement (issue #45).  A deck
#: carrying any of them is **refused** at parse: solving with the card silently dropped
#: would change the answer (missing loads, elements, constraints or frames).  The value
#: is what the deck would lose.  Since #55 any keyword that is neither handled nor in
#: ``_HARMLESS_CARDS`` is refused too, as an unknown card (a typo such as FROCE is a
#: dropped load).  Field reference: ``docs/10_standard/02_card_reference.md``
#: "Unsupported cards".
_UNSUPPORTED_CARDS: dict[str, str] = {
    # distributed / element loads
    "PLOAD": "pressure load", "PLOAD1": "distributed CBAR load",
    "PLOAD2": "pressure load", "PLOAD4": "pressure load",
    # other static loads
    "RFORCE": "rotational inertia load", "SLOAD": "scalar load",
    "ACCEL": "acceleration load", "ACCEL1": "acceleration load",
    "TEMP": "thermal load", "TEMPD": "thermal load", "DEFORM": "enforced deformation",
    "SPCD": "enforced displacement",
    # dynamic loads
    # dynamic loads: SOL 146 reads TLOAD1, RLOAD1 and DAREA (#16, bulk_dynamic)
    "DLOAD": "combination of dynamic loads; select the TLOAD1 or RLOAD1 itself with the "
             "case control command DLOAD",
    "TLOAD2": "analytic transient load; give the time function as TLOAD1 with a TABLED1",
    "RLOAD2": "frequency-response load in magnitude and phase; give it as RLOAD1",
    "FREQ": "frequency list; SOL 146 reads FREQ1 (equal steps)",
    "FREQ2": "logarithmic frequency list; SOL 146 reads FREQ1 (equal steps)",
    "RANDT1": "autocorrelation time lags; sbeam writes no autocorrelation function",
    "DELAY": "time delay of a dynamic load; the gust delay is GUST X0",
    "DPHASE": "phase lead of a dynamic load",
    # elements / properties / materials
    "CBEAM": "beam element", "PBEAM": "beam property", "PBEAML": "beam property",
    "PBARL": "bar property by shape", "CTUBE": "tube element", "PTUBE": "tube property",
    "CELAS1": "spring element", "CELAS2": "spring element", "PELAS": "spring property",
    "CONM1": "mass element", "CQUAD4": "shell element", "CTRIA3": "shell element",
    "PSHELL": "shell property", "MAT2": "anisotropic material", "MAT8": "orthotropic material",
    # coordinate systems
    "CORD1R": "coordinate system", "CORD1C": "coordinate system", "CORD1S": "coordinate system",
    "CORD2C": "coordinate system", "CORD2S": "coordinate system",
    # constraints
    "MPC": "multipoint constraint", "MPCADD": "constraint set", "SPCADD": "constraint set",
    "RBE1": "rigid element",
    # direct matrix input (#55): MSC decks carry aero corrections this way
    # (#104: DMIJ W2GJ and DMIK WKK are read, bulk_dmi).  DMI's row numbers need the
    # order of the CAERO1 entries in the j/k-set, which the manuals do not state
    "DMI": "direct matrix input (for W2GJ/WKK give the box-ID forms DMIJ W2GJ / DMIK WKK, "
           "or the native W2GJ/WKK cards)",
    "DMIG": "direct matrix input at grid points", "DMIAX": "direct matrix input",
    "DMIJI": "aero direct matrix input on interference bodies (sbeam has no CAERO2)",
    # damping
    "MKAERO2": "Mach-frequency pairs; give the table as MKAERO1 (#12)",
    # ZAERO cards whose names sbeam borrowed with its own layout until v0.4.1 (#87).  ZAERO's
    # meaning is not implemented; sbeam's cards now carry names no vendor defines
    "MLOADS": "ZAERO maneuver loads (ASE state space); sbeam's transient driver is now MANVR (#87)",
    "MLDTRIM": "ZAERO maneuver trim state; sbeam's initial-condition card is now MANTRIM (#87)",
    "MLDTIME": "ZAERO maneuver time window; sbeam's is now MANTIME (#87)",
    "MLDCOMD": "ZAERO pilot command via EXTINP; sbeam's command card is now MANCMD (#87)",
    "MLDPRNT": "ZAERO maneuver output; sbeam's output request is now MANPRNT (#87)",
    "CHORDCP": "ZAERO thickness Cp for ZTAIC; sbeam's pressure injection is now CPINJ (#87)",
    "SPLINE0": "ZAERO zero-displacement spline on a PANLST; sbeam's card is now LOADINJ (#87)",
    "ATTACH": "ZAERO panel attachment on a PANLST; sbeam's rigid attachment is now BODYATT (#87)",
    "TRIMOBJ": "ZAERO objective on TRIMFNC functions; sbeam's variable weights are now TRIMWGT (#87)",
    "TRIMCON": "ZAERO constraint on TRIMFNC functions; sbeam's variable bound is now TRIMINEQ (#87)",
}

#: Bulk keywords that only control listing or output and never change an answer: these
#: are ignored with a ``UserWarning``.  Anything else unknown is refused (#55).  Add a
#: keyword here only with that justification.
_HARMLESS_CARDS: dict[str, str] = {
    "ECHOON": "bulk-data echo control", "ECHOOFF": "bulk-data echo control",
}

_FAMILIES = (bulk_structural, bulk_aero, bulk_trim, bulk_dmi, bulk_dynamic, bulk_flutter)
_FIELD_HANDLERS: dict[str, FieldHandler] = {}
_CONT_HANDLERS: dict[str, ContHandler] = {}
_MULTI_HANDLERS: dict[str, MultiHandler] = {}
for _family in _FAMILIES:
    _FIELD_HANDLERS.update(_family.FIELD_HANDLERS)
    _CONT_HANDLERS.update(_family.CONT_HANDLERS)
    _MULTI_HANDLERS.update(_family.MULTI_HANDLERS)

#: Every bulk keyword sbeam implements.  A keyword in two tables would be dispatched by
#: whichever is checked first, so registration must be unique across all three.
HANDLED_CARDS: frozenset[str] = frozenset(_FIELD_HANDLERS) | frozenset(_CONT_HANDLERS) | frozenset(_MULTI_HANDLERS)
assert len(HANDLED_CARDS) == len(_FIELD_HANDLERS) + len(_CONT_HANDLERS) + len(_MULTI_HANDLERS), \
    "a bulk keyword is registered by more than one handler table"


#: What Python says when ``int()`` or ``float()`` is given text it cannot read, and what
#: the field should have held.  Every card handler converts its fields with these two.
_CONVERSION_FAULTS = (
    (re.compile(r"invalid literal for int\(\) with base 10: '(.*)'$"), "an integer"),
    (re.compile(r"could not convert string to float: '(.*)'$"), "a number"),
)


@contextmanager
def _naming_the_field(keyword: str, fields: list[str],
                      conts: list[list[str]]) -> Generator[None, None, None]:
    """Turn a field that does not convert into an error naming the card and the field.

    A handler's own ``ValueError`` already names its card and passes through.  The bare
    conversion error of ``int()`` or ``float()`` names neither (process rule 9), so it is
    rewritten here, once for every card: the field is found by its text in the card.
    """
    try:
        yield
    except ValueError as exc:
        for pattern, kind in _CONVERSION_FAULTS:
            match = pattern.match(str(exc))
            if match is None:
                continue
            text = match.group(1).strip()
            where = [f"field {i + 1}" for i, f in enumerate(fields) if i and f.strip() == text]
            where += [f"continuation {c + 1} field {i + 1}" for c, row in enumerate(conts)
                      for i, f in enumerate(row) if i and f.strip() == text]
            card = ", ".join(f.strip() for f in fields).rstrip(", ")
            raise ValueError(
                f"{keyword} {' and '.join(where) or 'card'}: '{text}' is not {kind} "
                f"(card: {card})") from None
        raise


def _read_cards(lines: list[str]) -> BulkData:
    """Read every card into a BulkData, checking each card on its own (phase 1 of 2).

    No reference between cards is checked here: that is ``cross_reference``, once every
    card is read, which is what makes the deck order-independent (#51).  Called on its
    own only by tests that read a card fragment with no model around it.
    """
    bulk = BulkData()
    unsupported: Counter[str] = Counter()
    unknown: Counter[str] = Counter()

    # Handlers are called directly from this frame, which parse_bulk_data calls: their
    # warnings' stacklevel counts both frames, so it points at parse_bulk_data's caller.
    for keyword, fields, conts in iter_cards(lines):
        if keyword in _UNSUPPORTED_CARDS:
            # Counted, not raised: the deck is refused once with the full list below.
            unsupported[keyword] += 1
        elif keyword in _FIELD_HANDLERS:
            _refuse_unread(keyword, fields, conts, 0)
            with _naming_the_field(keyword, fields, conts):
                _FIELD_HANDLERS[keyword](fields, bulk)
        elif keyword in _CONT_HANDLERS:
            _refuse_unread(keyword, fields, conts, 1)
            with _naming_the_field(keyword, fields, conts):
                _CONT_HANDLERS[keyword](fields, conts[0] if conts else None, bulk)
        elif keyword in _MULTI_HANDLERS:
            with _naming_the_field(keyword, fields, conts):
                _MULTI_HANDLERS[keyword](fields, conts, bulk)
        elif keyword in _HARMLESS_CARDS:
            warnings.warn(f"BDF card '{keyword}' ignored ({_HARMLESS_CARDS[keyword]})",
                          UserWarning, stacklevel=3)
        else:
            # Unknown: a typo or a card sbeam has never heard of.  Skipping it used to be a
            # warning, which a dropped load or matrix hid behind (#55).
            unknown[keyword] += 1

    parts = []
    if unsupported:
        parts.append("Unsupported bulk data card(s): " + ", ".join(
            f"{kw} x{n} ({_UNSUPPORTED_CARDS[kw]})" for kw, n in sorted(unsupported.items())))
    if unknown:
        parts.append("Unknown bulk data card(s): " + ", ".join(
            f"{kw} x{n}{_did_you_mean(kw)}" for kw, n in sorted(unknown.items())))
    if parts:
        raise ValueError(
            ". ".join(parts) + ". sbeam would solve with these cards dropped; remove them, "
            "correct a misspelt keyword, or model the content with supported cards "
            "(02_card_reference.md, 'Unsupported cards').")
    return bulk


def _refuse_unread(keyword: str, fields: list[str], conts: list[list[str]], reads: int) -> None:
    """Refuse a card with data on a continuation line its handler does not read (#63).

    A FIELD handler reads the first line only and a CONT handler one continuation; before
    #63 any further line was dropped without a message (LOAD components past the second
    line, AESURF limits, EIGRL options, MSC's second MONPNT1 line).  Blank rows are fine.
    """
    for n, cont in enumerate(conts[reads:], start=reads + 1):
        if any(f.strip() for f in cont[1:]):
            ident = fields[1].strip() if len(fields) > 1 else ""
            raise ValueError(
                f"{keyword} {ident}: continuation line {n} "
                f"({', '.join(f.strip() for f in cont[1:]).rstrip(', ')}) is not read by sbeam "
                f"and would be dropped; {keyword} takes "
                f"{'no continuation' if reads == 0 else 'one continuation line'} here "
                "(02_card_reference.md)")


def _did_you_mean(keyword: str) -> str:
    close = difflib.get_close_matches(keyword, sorted(HANDLED_CARDS | set(_HARMLESS_CARDS)),
                                      n=1, cutoff=0.7)
    return f" (did you mean {close[0]}?)" if close else ""


def parse_bulk_data(lines: list[str]) -> BulkData:
    """Parse BDF bulk data lines into a BulkData object.

    Supports free-field (comma-separated) and fixed-field (8-character column) formats,
    with cards in any order.  A BEGIN BULK line is skipped and reading stops at ENDDATA
    (#81).
    Issues UserWarning for the listing-only cards in ``_HARMLESS_CARDS`` and for PARAMs
    sbeam does not read.
    Raises ValueError for cards in ``_UNSUPPORTED_CARDS`` (known NASTRAN cards sbeam does
    not implement, #45), any other unknown keyword (#55), duplicate IDs, invalid DOF
    strings, any reference to a card the deck does not define (#51), a card after
    ENDDATA and a BEGIN line that opens any section but the main bulk data (#81).
    """
    main, increments = _split_mass_increments(_bulk_section(lines))
    bulk = _read_cards(main)
    _read_mass_increments(bulk, increments)
    cross_reference(bulk)
    # DMIJ W2GJ / DMIK WKK onto the native per-CAERO1 data: needs every CAERO1 and AEFACT
    bulk_dmi.map_aero_matrices(bulk)

    # Resolve all grid positions from their CP system into global CID 0; frame checks
    # that need a resolved CORD2R chain run here too (the parser's one assembly import)
    from sbeam.assembly.coord_transform import get_transform, resolve_grid_positions
    resolve_grid_positions(bulk)
    check_frame_orientations(bulk, get_transform)

    return bulk


def parse_bulk_file(filepath: StrPath, text: Optional[str] = None) -> BulkData:
    """Parse a bulk-data-only file and return a BulkData object.

    Handles files with or without a BEGIN BULK header line; INCLUDEs are expanded as in
    ``parse_bdf``.  Does not require or parse any case control section — useful for
    loading model geometry into the viewer before case control has been defined.

    ``text`` is as in ``parse_bdf``.

    Raises FileNotFoundError if the file or an INCLUDE file does not exist.
    """
    lines, origins, _ = _read_input(filepath, text)
    begin = _begin_bulk_index(lines)
    start = 0 if begin is None else begin + 1
    return parse_bulk_data(_bulk_section(lines[start:], origins[start:]))


def parse_bdf(filepath: StrPath, text: Optional[str] = None) -> tuple[CaseControl, BulkData]:
    """Read a BDF file and return (CaseControl, BulkData).

    The file is read as NASTRAN reads it (#81): every INCLUDE is replaced by the text of
    its file wherever it stands, nested up to 10 deep (QRG p.1984); the case control is
    everything above BEGIN BULK and the bulk data everything below it, up to ENDDATA.  A
    driver deck composes a shared bulk with an overlay by INCLUDEing both after BEGIN
    BULK (e.g. the Cessna 210 flagship bulk plus its body-panel overlay); the files
    those INCLUDEs name are ``CaseControl.includes``.

    ``text``, when given, is read in place of the file at ``filepath``, which then need not
    exist: it only names the deck in messages and gives the folder that the deck's own
    relative INCLUDEs are resolved against.  A tool that has edited a deck in memory parses
    the result this way without writing it beside the original (#113).

    Raises FileNotFoundError if the main file or an INCLUDE file does not exist.
    Raises ValueError for bulk data INCLUDEd above BEGIN BULK, a BEGIN line other than
    BEGIN BULK, data after ENDDATA, and everything ``parse_case_control`` and
    ``parse_bulk_data`` refuse.
    """
    lines, origins, includes = _read_input(filepath, text)
    begin = _begin_bulk_index(lines)
    if begin is None:
        begin = len(lines)
    _refuse_included_bulk_in_case_control(lines[:begin], origins[:begin], filepath)
    cc = parse_case_control(lines[:begin])
    cc.includes = [name for at, name in includes if at > begin]
    cc.include = cc.includes[0] if cc.includes else None
    bulk = parse_bulk_data(_bulk_section(lines[begin + 1:], origins[begin + 1:]))
    _check_mass_case_selectors(cc, bulk)
    _check_gaf_request(cc, bulk)
    _check_sol146_only(cc, bulk)
    _check_sol145_only(cc, bulk)
    _merge_grdpnt(cc, bulk)
    return cc, bulk


def _merge_grdpnt(cc: CaseControl, bulk: BulkData) -> None:
    """One PARAM,GRDPNT for the run: the case-control one, the bulk one, or both if equal (#90).

    The QRG states no precedence between a case-control and a bulk PARAM (p.570), so two
    different values are refused rather than one chosen.
    """
    if cc.grdpnt is None:
        return
    if bulk.grdpnt != -1 and bulk.grdpnt != cc.grdpnt:
        raise ValueError(f"PARAM,GRDPNT is {cc.grdpnt} in case control and {bulk.grdpnt} in "
                         "the bulk data; give it once (the QRG states no precedence, p.570)")
    bulk.grdpnt = cc.grdpnt


def _check_sol145_only(cc: CaseControl, bulk: BulkData) -> None:
    """Input that only SOL 145 acts on is refused in any other solution (SB-1, #149)."""
    if cc.sol == 145:
        return
    cards = [name for name, held in (("FLUTTER", bulk.flutters), ("FLFACT", bulk.flfacts))
             if held]
    if cards:
        raise ValueError(f"{', '.join(cards)}: these cards are acted on in SOL 145 only "
                         f"(the deck is SOL {cc.sol}); remove them")
    for name, value in (("LMODES", bulk.param_lmodes), ("VREF", bulk.param_vref)):
        if value is not None:
            raise ValueError(f"PARAM,{name} is acted on in SOL 145 only (the deck is SOL "
                             f"{cc.sol}); remove it")
    for sc in cc.subcases:
        if sc.fmethod_sid is not None:
            raise ValueError(f"Subcase {sc.subcase_id}: case control FMETHOD = "
                             f"{sc.fmethod_sid} is acted on in SOL 145 only (the deck is "
                             f"SOL {cc.sol})")


def _check_sol146_only(cc: CaseControl, bulk: BulkData) -> None:
    """Input that only SOL 146 acts on is refused in any other solution (SB-1, #16).

    SDAMPING and TABDMP1 are read by SOL 145 as well (#149).
    """
    if cc.sol == 146:
        return
    if bulk.aero is not None and bulk.aero.acsid != 0:
        raise ValueError(f"AERO: ACSID = {bulk.aero.acsid} is not supported in SOL "
                         f"{cc.sol}; sbeam takes the flow along basic +x, so ACSID must be "
                         "blank or 0 (in SOL 146 it gives the gust direction)")
    for name, value in (("Q", bulk.param_q), ("MACH", bulk.param_mach)):
        if value is not None:
            raise ValueError(f"PARAM,{name} is the flight condition of SOL 146 and is not "
                             f"acted on in SOL {cc.sol}; remove it")
    cards = [name for name, held in (
        ("GUST", bulk.gusts), ("TLOAD1", bulk.tload1s), ("RLOAD1", bulk.rload1s),
        ("DAREA", bulk.dareas), ("FREQ1", bulk.freq1s), ("TSTEP", bulk.tsteps),
        ("TABDMP1", {} if cc.sol == 145 else bulk.tabdmp1s), ("RANDPS", bulk.randps),
        ("TABRNDG", bulk.tabrndgs), ("TABRND1", bulk.tabrnd1s)) if held]
    if cards:
        raise ValueError(f"{', '.join(cards)}: these cards are acted on in SOL 146 only "
                         f"(the deck is SOL {cc.sol}); remove them")
    for sc in cc.subcases:
        for name, value in (("GUST", sc.gust_sid), ("DLOAD", sc.dload_sid),
                            ("FREQUENCY", sc.freq_sid), ("TSTEP", sc.tstep_sid),
                            ("SDAMPING", None if cc.sol == 145 else sc.sdamp_sid),
                            ("RANDOM", sc.random_sid)):
            if value is not None:
                raise ValueError(f"Subcase {sc.subcase_id}: case control {name} = {value} "
                                 f"is acted on in SOL 146 only (the deck is SOL {cc.sol})")


def _check_gaf_request(cc: CaseControl, bulk: BulkData) -> None:
    """MKAERO1 is acted on only by a SOL 103 subcase with MODEXP (#12, D4)."""
    if not bulk.mkaero1s:
        return
    if cc.sol in (145, 146):
        # MSC needs the table in SOL 145 and 146; sbeam computes the aerodynamics at each
        # reduced frequency it needs and reports that the table was not used (design
        # notes #16 D3 and #149 D2)
        return
    if cc.sol != 103 or not any(sc.modexp_set is not None for sc in cc.subcases):
        raise ValueError(
            "MKAERO1 card(s) present but no SOL 103 subcase has MODEXP: the generalized "
            "aerodynamic forces are written with the modal model that MODEXP exports, so "
            "the table would not be acted on. Add MODEXP(OP4) = n to a SOL 103 subcase, or "
            "remove MKAERO1 and AERO")


def _check_mass_case_selectors(cc: CaseControl, bulk: BulkData) -> None:
    """A ``MASSCASE = n`` must select a MASSCASE card and ``MASSSET = n`` an MSC MASSSET (#102)."""
    for sc in cc.subcases:
        if sc.massset_sid is None:
            continue
        ms = bulk.masssets.get(sc.massset_sid)
        if ms is None:
            continue                  # refused when the case is resolved (mass_overlay)
        if ms.msc != (sc.mass_card == "MASSSET"):
            card = "an MSC MASSSET" if ms.msc else "a MASSCASE"
            raise ValueError(f"Subcase {sc.subcase_id}: {sc.mass_card} = {sc.massset_sid} "
                             f"selects {card}; select it with "
                             f"{'MASSSET' if ms.msc else 'MASSCASE'} = {sc.massset_sid}")


# ---------------------------------------------------------------------------
# File structure: INCLUDE, BEGIN BULK, ENDDATA (#81)
# ---------------------------------------------------------------------------

def _strip_comment(line: str) -> str:
    idx = line.find("$")
    return (line[:idx] if idx >= 0 else line).strip()


def _begin_bulk_index(lines: list[str]) -> Optional[int]:
    """Index of the BEGIN BULK line, or None; a BEGIN that opens another section is refused."""
    for i, line in enumerate(lines):
        if _strip_comment(line).upper().startswith("BEGIN"):
            _refuse_partitioned_bulk(line)
            return i
    return None


#: ``BEGIN [BULK] MASSID = massid [LABEL = masslabel]`` opens an incremental mass case
#: Bulk Data Section (MSC Nastran 2024.1 QRG PDF p.286–287; #102)
_MASSID = re.compile(r"^BEGIN\s+(?:BULK\s+)?MASSID\s*=\s*(\S+?)"
                     r"(?:\s+LABEL\s*=\s*(.*))?$", re.IGNORECASE)


def _split_mass_increments(lines: list[str]) -> tuple[list[str], list[tuple[int, str, list[str]]]]:
    """Split the main bulk data from its ``BEGIN MASSID`` sections (#102).

    A section runs to the next BEGIN MASSID or the end of the bulk data.  Returns the main
    lines and ``(massid, label, lines)`` per section.
    """
    main: list[str] = []
    sections: list[tuple[int, str, list[str]]] = []
    current: Optional[list[str]] = None
    for line in lines:
        m = _MASSID.match(_strip_comment(line))
        if m:
            try:
                massid = int(m.group(1))
            except ValueError:
                massid = 0
            if massid <= 0:
                raise ValueError(f"{line.strip()!r}: massid must be an integer > 0 "
                                 "(QRG p.287)")
            label = (m.group(2) or "").strip().strip("'\"")
            current = []
            sections.append((massid, label, current))
            continue
        (main if current is None else current).append(line)
    return main, sections


def _read_mass_increments(bulk: BulkData,
                          sections: list[tuple[int, str, list[str]]]) -> None:
    """Read each BEGIN MASSID section's CONM2s into ``bulk`` as an increment (#102).

    MSC uses "element connections and element mass properties including materials" from
    a section and ignores its parameters and grid data (QRG 2024.1 PDF p.482, MASSSET
    remark 2).  sbeam reads CONM2 there and refuses every other card, ignored ones
    included, rather than drop it.
    """
    for massid, label, lines in sections:
        if massid in bulk.mass_increments:
            raise ValueError(f"BEGIN MASSID={massid}: a second section with this massid")
        for keyword, _fields, _conts in iter_cards(lines):
            if keyword != "CONM2":
                raise ValueError(
                    f"BEGIN MASSID={massid}: {keyword} in an incremental mass section. "
                    "sbeam reads CONM2 there; MSC ignores grid data and parameters in the "
                    "section and also takes element mass properties and materials (QRG "
                    "p.482 remark 2), which sbeam does not. Put the card in the main bulk "
                    "data or remove it")
        increment = _read_cards(lines)
        for eid, conm2 in increment.conm2s.items():
            if eid in bulk.conm2s:
                raise ValueError(
                    f"BEGIN MASSID={massid}: CONM2 {eid} is already defined "
                    "(in the main bulk data or another mass section)")
            bulk.conm2s[eid] = conm2
        bulk.mass_increments[massid] = list(increment.conm2s)
        bulk.mass_increment_labels[massid] = label


def _refuse_partitioned_bulk(line: str) -> None:
    """Refuse a BEGIN line that opens any section but the main bulk data.

    ``BEGIN SUPER=seid``, ``BEGIN BULK TRMC=id``, ``BEGIN AUXMODEL=id`` and the other
    describers open a separate Bulk Data Section (QRG p.286–287).  sbeam reads one bulk
    data section and used to merge such a section into it.
    """
    if " ".join(_strip_comment(line).upper().split()) != "BEGIN BULK":
        raise ValueError(
            f"{line.strip()!r}: sbeam reads one bulk data section, opened by a plain "
            "BEGIN BULK; partitioned Bulk Data Sections (SUPER, TRMC, AUXMODEL, MASSID, "
            "MODULE, ...; QRG p.286–287) are not supported")


def _read_input(filepath: StrPath, text: Optional[str] = None,
                ) -> tuple[list[str], list[str], list[tuple[int, str]]]:
    """Return a file's lines with every INCLUDE expanded, as NASTRAN reads it.

    Returns ``(lines, origins, includes)``: the expanded lines, the file each came from,
    and ``(position, filename)`` for each INCLUDE in the main file, where ``position`` is
    the index its file's text starts at.  An INCLUDE may appear anywhere and may nest up
    to 10 deep (QRG p.465, p.1984).  A relative filename is resolved against the directory
    of the file holding the INCLUDE — sbeam's rule: the QRG leaves filenames to the
    installation (p.1984).  ``text`` replaces the content of the main file (``parse_bdf``).
    """
    lines: list[str] = []
    origins: list[str] = []
    includes: list[tuple[int, str]] = []
    _expand(os.fspath(filepath), (), lines, origins, includes, text)
    return lines, origins, includes


def _expand(path: str, chain: tuple[str, ...], lines: list[str], origins: list[str],
            includes: Optional[list[tuple[int, str]]], text: Optional[str] = None) -> None:
    if text is not None:
        raw = text.splitlines()
    else:
        with open(path, "r") as fh:
            raw = [line.rstrip("\n") for line in fh]
    chain = (*chain, os.path.abspath(path))
    i = 0
    while i < len(raw):
        if not _INCLUDE.match(_strip_comment(raw[i])):
            lines.append(raw[i])
            origins.append(path)
            i += 1
            continue
        name, i = _include_filename(raw, i, path)
        target = name if os.path.isabs(name) else os.path.join(os.path.dirname(chain[-1]), name)
        if not os.path.exists(target):
            raise FileNotFoundError(f"INCLUDE file not found: {name!r} (INCLUDEd by {path})")
        if os.path.abspath(target) in chain:
            raise ValueError(f"INCLUDE {name!r} in {path} includes itself (via "
                             + " -> ".join(os.path.basename(c) for c in chain) + ")")
        if len(chain) > _MAX_INCLUDE_DEPTH:
            raise ValueError(f"INCLUDE {name!r} in {path}: INCLUDEs nest more than "
                             f"{_MAX_INCLUDE_DEPTH} deep (QRG p.1984)")
        if includes is not None:
            includes.append((len(lines), name))
        _expand(target, chain, lines, origins, None)


def _include_filename(raw: list[str], i: int, path: str) -> tuple[str, int]:
    """Read the filename of the INCLUDE on line ``i``; return it and the next line index.

    A quoted name may run over several lines, which join with no separator (QRG p.1984
    remark 2: ``INCLUDE '/dir123`` / ``/dir456`` / ``/dir789/filename.dat'``).
    """
    rest = _strip_comment(raw[i])[len("INCLUDE"):].strip()
    i += 1
    if rest[:1] not in ("'", '"'):
        if len(rest.split()) != 1:
            raise ValueError(f"{path}: INCLUDE needs one filename, got {rest!r}")
        return rest, i
    quote, name = rest[0], rest[1:]
    while quote not in name:
        if i == len(raw):
            raise ValueError(f"{path}: INCLUDE {rest!r} has no closing quote")
        name += _strip_comment(raw[i])
        i += 1
    name, after = name.split(quote, 1)
    if after.strip():
        raise ValueError(f"{path}: text after the INCLUDE filename: {after.strip()!r}")
    return name, i


def _refuse_included_bulk_in_case_control(lines: list[str], origins: list[str],
                                         main: StrPath) -> None:
    """Refuse bulk cards that an INCLUDE above BEGIN BULK put into the case control.

    INCLUDE inserts its file where it stands (QRG p.465), so a bulk file INCLUDEd above
    BEGIN BULK is case control to NASTRAN.  sbeam once read it as bulk data, and its
    sample decks relied on that (#81).  The case-control parser would refuse the first
    card as an unknown command; this names the INCLUDE instead.
    """
    known = HANDLED_CARDS | set(_UNSUPPORTED_CARDS) | set(_HARMLESS_CARDS)
    for line, origin in zip(lines, origins):
        clean = _strip_comment(line)
        if origin == os.fspath(main) or not clean:
            continue
        keyword = split_line(clean)[0].rstrip("*").upper()
        if keyword in known and case_control_command(keyword) is None:
            raise ValueError(
                f"{origin} holds bulk data ({keyword}) but is INCLUDEd above BEGIN BULK, "
                "where its text is case control (INCLUDE inserts the file where it stands, "
                "QRG p.465); move the INCLUDE below BEGIN BULK")


def _bulk_section(lines: list[str], origins: Optional[list[str]] = None) -> list[str]:
    """Return the bulk data lines up to ENDDATA, without BEGIN BULK; refuse any card after.

    ENDDATA "designates the end of the Bulk Data Section" (QRG p.1808), so NASTRAN reads
    nothing after it.  sbeam read on, and applied a FORCE placed there (#81); a card
    after ENDDATA is now refused rather than read or dropped.  ENDDATA is optional.  A
    repeated plain BEGIN BULK is skipped; any other BEGIN is refused.
    """
    lines = list(lines)
    for i, line in enumerate(lines):
        clean = _strip_comment(line)
        if clean.upper().startswith("BEGIN"):
            if _MASSID.match(clean):
                continue                      # an incremental mass section (#102)
            _refuse_partitioned_bulk(line)
            lines[i] = ""
            continue
        if not clean or split_line(clean)[0].upper() != "ENDDATA":
            continue
        for j in range(i + 1, len(lines)):
            if _strip_comment(lines[j]):
                where = (f" (ENDDATA in {origins[i]}, this line in {origins[j]})"
                         if origins else "")
                raise ValueError(
                    f"Bulk data after ENDDATA: {lines[j].strip()!r}{where}.  NASTRAN reads "
                    "nothing after ENDDATA (QRG p.1808); remove ENDDATA from a file that "
                    "is INCLUDEd ahead of more bulk data")
        return lines[:i]
    return lines
