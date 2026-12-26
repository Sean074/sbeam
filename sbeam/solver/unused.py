"""Bulk data a run reads and does not use (#153), and case control it does not act on
(#157).

A supported card is acted on only when something selects it: a case control command, a
field of another card that is itself used, or the solution.  Bulk data shared between
runs legitimately carries cards a run does not select, so they are not refused (SB-1
refuses what sbeam *cannot* act on); they are listed, in the f06 and in a warning, so
that a forgotten selector (``SDAMPING``, ``LOAD``, ``SPC``) is seen.

This module is the one owner of "used".  ``RULES`` declares, for every card name the
parser reads, what selects it; ``tests/solver/test_unused.py`` fails when a card the
parser reads has no declaration.  A rule claims a card is unused only where that is
certain: where a card may be used in a way this module does not follow, it is declared
``ALWAYS`` with the reason.
"""
from __future__ import annotations

import dataclasses
from dataclasses import dataclass
from typing import Any, Callable, Iterable, Optional, Union

from sbeam.model.bulk_data import BulkData
from sbeam.model.coordinate_system import Cord2r
from sbeam.parser.case_control import CaseControl

Ident = Union[int, str]
IdSet = set[Any]

#: Declared for a card that is used whenever it is in the deck, or whose use this module
#: does not follow.
ALWAYS = "ALWAYS"


@dataclass
class Unused:
    card: str
    ids: list[Ident]            # empty for a card with no ID (MKAERO1)
    count: int
    reason: str


class _Run:
    """What the case control of one run selects, followed through the cards."""

    def __init__(self, cc: CaseControl, bulk: BulkData) -> None:
        self.cc, self.bulk, self.sol = cc, bulk, cc.sol
        b, sel = bulk, self._selected
        #: generalized aerodynamic forces are exported (SOL 103, MODEXP, MKAERO1)
        self.gaf = (cc.sol == 103 and bool(b.mkaero1s)
                    and any(sc.modexp_set is not None for sc in cc.subcases))
        self.aero = cc.sol in (144, 145, 146) or self.gaf

        self.spc = sel("spc_sid")
        self.load = sel("load_sid")
        self.load_parts = set(self.load)
        for sid in self.load:
            if sid in b.loads:
                self.load_parts |= {part for _scale, part in b.loads[sid].components}
        self.method = sel("method_sid")
        self.diverg = sel("diverg_sid")
        self.gustlf = sel("gustlf_sid")
        self.mass = sel("massset_sid")
        self.manvr = sel("mloads_sid")
        manvrs = [b.mloads[s] for s in self.manvr if s in b.mloads]
        self.mantrim = {m.mldtrim for m in manvrs}
        self.mantime = {m.mldtime for m in manvrs}
        self.mancmd = {m.mldcomd for m in manvrs}
        self.manprnt = {m.mldprnt for m in manvrs}
        self.trim = (sel("trim_sid")
                     | {b.gustlfs[s].trimid for s in self.gustlf if s in b.gustlfs}
                     | {b.mldtrims[s].trim_sid for s in self.mantrim if s in b.mldtrims})
        self.trimobj = sel("trimobj_sid")
        self.gust = sel("gust_sid")
        self.dload = sel("dload_sid") | {b.gusts[s].dload for s in self.gust
                                         if s in b.gusts}
        dyn = ([b.tload1s[s] for s in self.dload if s in b.tload1s]
               + [b.rload1s[s] for s in self.dload if s in b.rload1s])
        self.darea = {d.exciteid for d in dyn}
        self.freq = sel("freq_sid")
        self.tstep = sel("tstep_sid")
        self.sdamp = sel("sdamp_sid")
        self.random = sel("random_sid")
        self.tabrnd = {r.tid for s in self.random for r in b.randps.get(s, [])}
        self.tabled = {tid for s in self.mancmd if s in b.mldcomds
                       for _label, tid in b.mldcomds[s].commands}
        for d in dyn:
            self.tabled |= {v for v in (getattr(d, "tid", None), getattr(d, "tc", None),
                                        getattr(d, "td", None)) if isinstance(v, int)}
        self.flutter = sel("fmethod_sid")
        self.flfact = {sid for s in self.flutter if s in b.flutters
                       for sid in (b.flutters[s].dens, b.flutters[s].mach,
                                   b.flutters[s].vel)}

    def _selected(self, attr: str) -> set[int]:
        return {v for sc in self.cc.subcases
                if (v := getattr(sc, attr)) is not None}

    def coordinate_systems(self) -> set[int]:
        """Every CORD2R a card of the deck names, in any field that holds one."""
        names = ("cid", "cp", "cd", "rid", "acsid", "rcsid", "cid1", "cid2")
        used: set[int] = set()
        for f in dataclasses.fields(self.bulk):
            value = getattr(self.bulk, f.name)
            items: Iterable[object]
            if isinstance(value, dict):
                items = [x for v in value.values()
                         for x in (v if isinstance(v, list) else [v])]
            elif isinstance(value, list):
                items = value
            else:
                items = [value]
            for obj in items:
                if dataclasses.is_dataclass(obj):
                    # a CORD2R's own CID is its name, not a reference
                    own = ("cid",) if isinstance(obj, Cord2r) else ()
                    used |= {v for n in names if n not in own
                             and isinstance(v := getattr(obj, n, None), int)}
        return used


#: (the IDs of the card in the deck, the IDs the run uses or None for all, the reason
#: printed for the rest)
_Rule = Callable[[_Run], "tuple[Iterable[Ident], Optional[IdSet], str]"]


def _family(get: Callable[[BulkData], Iterable[Ident]]) -> _Rule:
    """A card of the aerodynamic model: used by a solution that builds it."""
    def rule(r: _Run) -> tuple[Iterable[Ident], Optional[IdSet], str]:
        return get(r.bulk), (None if r.aero else set()), _NO_AERO.format(sol=r.sol)
    return rule


_NO_AERO = "SOL {sol} BUILDS NO AERODYNAMIC MODEL"


def _selected(get: Callable[[BulkData], Iterable[Ident]],
              used: Callable[[_Run], IdSet], reason: str) -> _Rule:
    return lambda r: (get(r.bulk), used(r), reason)


def _in_aero(get: Callable[[BulkData], Iterable[Ident]],
             used: Callable[[_Run], IdSet], reason: str) -> _Rule:
    """A card another aerodynamic card names: unused with the family, or unreferenced."""
    def rule(r: _Run) -> tuple[Iterable[Ident], Optional[IdSet], str]:
        if not r.aero:
            return get(r.bulk), set(), _NO_AERO.format(sol=r.sol)
        return get(r.bulk), used(r), reason
    return rule


def _mkaero1(r: _Run) -> tuple[Iterable[Ident], Optional[IdSet], str]:
    # no ID: one entry stands for the table
    present: list[Ident] = ["-"] if r.bulk.mkaero1s else []
    return present, (None if r.gaf else set()), mkaero1_reason(r.sol)


def mkaero1_reason(sol: int) -> str:
    """Why a SOL 145 or 146 run does not use the MKAERO1 table (also the note of their
    report blocks)."""
    if sol == 145:
        return "THE AERODYNAMICS ARE COMPUTED AT EACH ITERATED REDUCED FREQUENCY"
    if sol == 146:
        return "THE AERODYNAMICS ARE COMPUTED AT EACH ANALYSIS FREQUENCY"
    return "READ BY A SOL 103 SUBCASE WITH MODEXP ONLY"


def _monitor(get: Callable[[BulkData], Iterable[Ident]]) -> _Rule:
    def rule(r: _Run) -> tuple[Iterable[Ident], Optional[IdSet], str]:
        return (get(r.bulk), (set() if r.sol == 145 else None),
                "SOL 145 PRINTS NO MONITOR LOADS")
    return rule


def _eigrl(r: _Run) -> tuple[Iterable[Ident], Optional[IdSet], str]:
    # SOL 144 may take its modes from an EIGRL without METHOD (modal trim, MANVR)
    used = None if r.sol == 144 else r.method
    return r.bulk.eigrls, used, "SELECTED BY NO METHOD COMMAND"


def _trimwgt(r: _Run) -> tuple[Iterable[Ident], Optional[IdSet], str]:
    # a single TRIMWGT is the objective of an over-determined trim without being selected
    used = None if len(r.bulk.trimobjs) == 1 and r.sol == 144 else r.trimobj
    return r.bulk.trimobjs, used, "SELECTED BY NO TRIMWGT COMMAND"


def _mass(msc: bool) -> _Rule:
    def rule(r: _Run) -> tuple[Iterable[Ident], Optional[IdSet], str]:
        present = [sid for sid, m in r.bulk.masssets.items() if bool(m.msc) == msc]
        return present, r.mass, ("SELECTED BY NO MASSSET COMMAND" if msc
                                 else "SELECTED BY NO MASSCASE COMMAND")
    return rule


def _props(elements: str, attr: str = "pid") -> Callable[[_Run], IdSet]:
    return lambda r: {getattr(e, attr) for e in getattr(r.bulk, elements).values()}


def _aelists(r: _Run) -> IdSet:
    b = r.bulk
    used = {s for a in b.aesurfs.values() for s in (a.alid1, a.alid2) if s}
    return used | {s for c in b.aecomps.values() if c.listtype == "AELIST"
                   for s in c.list_ids}


def _set1s(r: _Run) -> IdSet:
    b = r.bulk
    used = {s.setg for s in list(b.spline1s.values()) + list(b.spline2s.values())}
    return used | {s for c in b.aecomps.values() if c.listtype == "SET1"
                   for s in c.list_ids}


def _aecomps(r: _Run) -> IdSet:
    b = r.bulk
    return {m.comp for group in (b.monpnt1s, b.monpnt3s, b.monsects)
            for m in group.values()}


_NO_SUBCASE = "SELECTED BY NO SUBCASE"

#: Every card name the parser reads, and what selects it.
RULES: dict[str, Union[str, _Rule]] = {
    # --- the structure: every card is part of the model --------------------------------
    "GRID": ALWAYS, "CBAR": ALWAYS, "CROD": ALWAYS, "CONROD": ALWAYS, "CBUSH": ALWAYS,
    "RBAR": ALWAYS, "RBE2": ALWAYS, "RBE3": ALWAYS, "CONM2": ALWAYS,
    "PLOTEL": ALWAYS,          # display only; the card reference says it is not solved
    "PARAM": ALWAYS,           # each PARAM has its own rule (bulk_structural.check_param)
    "SUPORT": ALWAYS,          # used by SOL 144, refused by SOL 145 and 146
    "AERO": ALWAYS,            # refused in a deck that does not use it (bulk_xref)
    "RFAFIT": ALWAYS,          # refused without MKAERO1 and MODEXP
    "PBAR": _selected(lambda b: b.pbars, _props("cbars"), "NAMED BY NO CBAR"),
    "PROD": _selected(lambda b: b.prods, _props("crods"), "NAMED BY NO CROD"),
    "PBUSH": _selected(lambda b: b.pbushs, _props("cbushs"), "NAMED BY NO CBUSH"),
    "MAT1": _selected(
        lambda b: b.mat1s,
        lambda r: _props("pbars", "mid")(r) | _props("prods", "mid")(r)
        | _props("conrods", "mid")(r), "NAMED BY NO PBAR, PROD OR CONROD"),
    "CORD2R": _selected(lambda b: b.cord2rs, _Run.coordinate_systems, "NAMED BY NO CARD"),
    # --- selected by case control ------------------------------------------------------
    "SPC": _selected(lambda b: b.spcs, lambda r: r.spc, "SELECTED BY NO SPC COMMAND"),
    "SPC1": _selected(lambda b: b.spc1s, lambda r: r.spc, "SELECTED BY NO SPC COMMAND"),
    "LOAD": _selected(lambda b: b.loads, lambda r: r.load, "SELECTED BY NO LOAD COMMAND"),
    "FORCE": _selected(lambda b: b.forces, lambda r: r.load_parts,
                       "IN NO SELECTED LOAD SET"),
    "MOMENT": _selected(lambda b: b.moments, lambda r: r.load_parts,
                        "IN NO SELECTED LOAD SET"),
    "GRAV": _selected(lambda b: b.gravs, lambda r: r.load_parts,
                      "IN NO SELECTED LOAD SET"),
    "EIGRL": _eigrl,
    "MASSCASE": _mass(False), "MASSSET": _mass(True),
    "TRIM": _selected(lambda b: b.trims, lambda r: r.trim,
                      "SELECTED BY NO TRIM COMMAND, GUSTLF OR MANTRIM"),
    "TRIMWGT": _trimwgt,
    "TRIMINEQ": ALWAYS,        # every TRIMINEQ applies to every trim (sol144)
    "DIVERG": _selected(lambda b: b.divergs, lambda r: r.diverg,
                        "SELECTED BY NO DIVERG COMMAND"),
    "GUSTLF": _selected(lambda b: b.gustlfs, lambda r: r.gustlf,
                        "SELECTED BY NO GUSTLF COMMAND"),
    "MANVR": _selected(lambda b: b.mloads, lambda r: r.manvr,
                       "SELECTED BY NO MANVR COMMAND"),
    "MANTRIM": _selected(lambda b: b.mldtrims, lambda r: r.mantrim,
                         "NAMED BY NO SELECTED MANVR"),
    "MANTIME": _selected(lambda b: b.mldtimes, lambda r: r.mantime,
                         "NAMED BY NO SELECTED MANVR"),
    "MANCMD": _selected(lambda b: b.mldcomds, lambda r: r.mancmd,
                        "NAMED BY NO SELECTED MANVR"),
    "MANPRNT": _selected(lambda b: b.mldprnts, lambda r: r.manprnt,
                         "NAMED BY NO SELECTED MANVR"),
    "TABLED1": _selected(lambda b: b.tabled1s, lambda r: r.tabled,
                         "NAMED BY NO SELECTED MANCMD, TLOAD1 OR RLOAD1"),
    # --- SOL 146 -----------------------------------------------------------------------
    "GUST": _selected(lambda b: b.gusts, lambda r: r.gust, "SELECTED BY NO GUST COMMAND"),
    "TLOAD1": _selected(lambda b: b.tload1s, lambda r: r.dload,
                        "SELECTED BY NO DLOAD COMMAND OR GUST"),
    "RLOAD1": _selected(lambda b: b.rload1s, lambda r: r.dload,
                        "SELECTED BY NO DLOAD COMMAND OR GUST"),
    "DAREA": _selected(lambda b: b.dareas, lambda r: r.darea,
                       "NAMED BY NO SELECTED TLOAD1 OR RLOAD1"),
    "FREQ1": _selected(lambda b: b.freq1s, lambda r: r.freq,
                       "SELECTED BY NO FREQUENCY COMMAND"),
    "TSTEP": _selected(lambda b: b.tsteps, lambda r: r.tstep,
                       "SELECTED BY NO TSTEP COMMAND"),
    "TABDMP1": _selected(lambda b: b.tabdmp1s, lambda r: r.sdamp,
                         "SELECTED BY NO SDAMPING COMMAND: THE RUN HAS NO MODAL DAMPING "
                         "FROM IT"),
    "RANDPS": _selected(lambda b: b.randps, lambda r: r.random,
                        "SELECTED BY NO RANDOM COMMAND"),
    "TABRNDG": _selected(lambda b: b.tabrndgs, lambda r: r.tabrnd,
                         "NAMED BY NO SELECTED RANDPS"),
    "TABRND1": _selected(lambda b: b.tabrnd1s, lambda r: r.tabrnd,
                         "NAMED BY NO SELECTED RANDPS"),
    # --- SOL 145 -----------------------------------------------------------------------
    "FLUTTER": _selected(lambda b: b.flutters, lambda r: r.flutter,
                         "SELECTED BY NO FMETHOD COMMAND"),
    "FLFACT": _selected(lambda b: b.flfacts, lambda r: r.flfact,
                        "NAMED BY NO SELECTED FLUTTER"),
    # --- the aerodynamic model ---------------------------------------------------------
    "MKAERO1": _mkaero1,
    "AEROS": _family(lambda b: ["-"] if b.aeros is not None else []),
    "CAERO1": _family(lambda b: b.caero1s),
    "PAERO1": _in_aero(lambda b: b.paero1s, _props("caero1s"), "NAMED BY NO CAERO1"),
    "PSTRIP": _in_aero(lambda b: b.pstrips, _props("caero1s"), "NAMED BY NO CAERO1"),
    "AEFACT": _in_aero(
        lambda b: b.aefacts,
        lambda r: {s for c in r.bulk.caero1s.values() for s in (c.lspan, c.lchord) if s},
        "NAMED BY NO CAERO1"),
    "SET1": _in_aero(lambda b: b.set1s, _set1s, "NAMED BY NO SPLINE OR AECOMP"),
    "AELIST": _in_aero(lambda b: b.aelists, _aelists, "NAMED BY NO AESURF OR AECOMP"),
    "SPLINE1": _family(lambda b: b.spline1s), "SPLINE2": _family(lambda b: b.spline2s),
    "BODYATT": _family(lambda b: b.attaches), "LOADINJ": _family(lambda b: b.spline0s),
    "AESTAT": _family(lambda b: b.aestats), "AESURF": _family(lambda b: b.aesurfs),
    "TRIMVAR": _family(lambda b: b.trimvars),
    "STRIPK": _family(lambda b: b.stripks), "W2GJ": _family(lambda b: b.w2gjs),
    "WKK": _family(lambda b: b.wkks), "AECORR": _family(lambda b: b.aecorrs),
    "CPINJ": _family(lambda b: b.chordcps),
    "DMIJ": _family(lambda b: [n for n, m in b.aero_matrices.items() if m.card == "DMIJ"]),
    "DMIK": _family(lambda b: [n for n, m in b.aero_matrices.items() if m.card == "DMIK"]),
    # --- monitor points ----------------------------------------------------------------
    "MONPNT1": _monitor(lambda b: b.monpnt1s), "MONPNT3": _monitor(lambda b: b.monpnt3s),
    "MONSECT": _monitor(lambda b: b.monsects),
    "AECOMP": _selected(lambda b: b.aecomps, _aecomps,
                        "NAMED BY NO MONPNT1, MONPNT3 OR MONSECT"),
}


def unused_bulk(cc: CaseControl, bulk: BulkData) -> list[Unused]:
    """The cards of ``bulk`` that the run ``cc`` asks for does not use, in card order."""
    run = _Run(cc, bulk)
    out: list[Unused] = []
    for card, rule in RULES.items():
        if isinstance(rule, str):
            continue
        present, used, reason = rule(run)
        present = list(present)
        rest = present if used is not None and not used else (
            [] if used is None else [i for i in present if i not in used])
        if rest:
            ids = [i for i in sorted(rest, key=lambda i: (isinstance(i, str), i))
                   if i != "-"]
            out.append(Unused(card=card, ids=ids, count=len(rest), reason=reason))
    return out


#: The case control selectors each solution acts on (``SubcaseControl`` attributes).
#: SOL 145 and 146 are not here: they refuse a selector they do not act on
#: (``sol145.subcase_faults``, ``sol146.subcase_faults``).  A mass case is acted on in
#: every solution, as MSC's ``MASSSET`` is (QRG 2024.1, MASSSET (Case), PDF p. 482).
SELECTORS_USED: dict[int, frozenset[str]] = {
    101: frozenset({"load_sid", "spc_sid", "massset_sid"}),
    103: frozenset({"spc_sid", "method_sid", "massset_sid"}),
    144: frozenset({"load_sid", "spc_sid", "method_sid", "trim_sid", "trimobj_sid",
                    "diverg_sid", "mloads_sid", "gustlf_sid", "massset_sid"}),
}


@dataclass
class UnusedSelector:
    subcase_id: int
    command: str
    value: int


def unused_selectors(cc: CaseControl) -> list[UnusedSelector]:
    """The selectors of each subcase that the solution does not act on (#157)."""
    from sbeam.parser.case_control import SELECTOR_ATTRIBUTES
    used = SELECTORS_USED.get(cc.sol)
    if used is None:
        return []
    out: list[UnusedSelector] = []
    for sc in cc.subcases:
        seen: set[str] = set()
        for command, attr in SELECTOR_ATTRIBUTES.items():
            value = getattr(sc, attr)
            if value is None or attr in used or attr in seen:
                continue
            seen.add(attr)
            command = sc.mass_card if attr == "massset_sid" else command
            out.append(UnusedSelector(sc.subcase_id, command, int(value)))
    return out


def unused_text(cc: CaseControl, bulk: BulkData, max_ids: int = 8) -> str:
    """The f06 block: "" when every card and every selector is used."""
    rows = unused_bulk(cc, bulk)
    selectors = unused_selectors(cc)
    lines: list[str] = []
    if rows:
        lines += ["1", "      B U L K   D A T A   R E A D   A N D   N O T   U S E D   "
                  "B Y   T H I S   R U N", "",
                  "      *** WARNING: THE CARDS BELOW ARE IN THE DECK AND HAVE NO EFFECT ON "
                  "THE RESULTS OF THIS RUN.", "",
                  f"      {'CARD':<10}{'COUNT':>6}   {'ID':<44}REASON"]
        for row in rows:
            ids = ", ".join(str(i) for i in row.ids[:max_ids])
            if len(row.ids) > max_ids:
                ids += ", ..."
            lines.append(f"      {row.card:<10}{row.count:>6}   {ids:<44}{row.reason}")
        lines.append("")
    if selectors:
        lines += ["1", "      C A S E   C O N T R O L   R E A D   A N D   N O T   A C T E D   "
                  "O N", "",
                  f"      *** WARNING: SOL {cc.sol} DOES NOT ACT ON THE COMMANDS BELOW; THEY "
                  "HAVE NO EFFECT ON THE RESULTS.", "",
                  f"      {'SUBCASE':>8}   {'COMMAND':<12}{'SET':>8}"]
        lines += [f"      {s.subcase_id:>8}   {s.command:<12}{s.value:>8}" for s in selectors]
        lines.append("")
    return "\n".join(lines) + "\n" if lines else ""


def unused_message(cc: CaseControl, bulk: BulkData) -> str:
    """One line for a warning: "" when every card and every selector is used."""
    parts: list[str] = []
    rows = unused_bulk(cc, bulk)
    if rows:
        parts.append("bulk data read and not used by this run (listed in the f06 with the "
                     "reason): " + ", ".join(f"{r.card} ({r.count})" for r in rows))
    selectors = unused_selectors(cc)
    if selectors:
        names = sorted({s.command for s in selectors})
        parts.append(f"case control not acted on in SOL {cc.sol} (listed in the f06): "
                     + ", ".join(names))
    return "; ".join(parts)
