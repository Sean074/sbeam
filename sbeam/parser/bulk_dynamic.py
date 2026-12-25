"""Bulk-data handlers of the SOL 146 cards (#16): MSC layouts, every field read or refused.

Printed pages are those of the MSC Nastran 2024.1 Quick Reference Guide.
"""
from __future__ import annotations

from typing import Callable

from sbeam.model.bulk_data import BulkData
from sbeam.model.dynamic import (
    Darea, Freq1, Gust, Randps, Rload1, Tabdmp1, Tabrnd1, Tabrndg, Tload1, Tstep,
)
from sbeam.parser.bulk_fields import to_float, to_float_or_none, to_int, to_int_or_none

FieldHandler = Callable[[list[str], BulkData], None]
ContHandler = Callable[[list[str], "list[str] | None", BulkData], None]
MultiHandler = Callable[[list[str], "list[list[str]]", BulkData], None]


def _f(fields: list[str], i: int) -> str:
    return fields[i].strip() if len(fields) > i else ""


def _refuse_extra(card: str, sid: int, fields: list[str], first: int) -> None:
    extra = [f.strip() for f in fields[first:9] if f.strip()]
    if extra:
        raise ValueError(f"{card} {sid}: field(s) {extra} beyond the card's layout are "
                         "not read")


def _is_int(s: str) -> bool:
    try:
        int(s)
    except ValueError:
        return False
    return True


def _handle_gust(fields: list[str], bulk: BulkData) -> None:
    """GUST  SID  DLOAD  WG  X0  V   (QRG p. 1917)."""
    sid = to_int(fields[1])
    if sid < 1:
        raise ValueError(f"GUST {sid}: SID must be > 0")
    if sid in bulk.gusts:
        raise ValueError(f"Duplicate GUST SID {sid}")
    dload = to_int_or_none(_f(fields, 2))
    wg = to_float_or_none(_f(fields, 3))
    x0 = to_float_or_none(_f(fields, 4))
    v = to_float_or_none(_f(fields, 5))
    if dload is None or dload < 1:
        raise ValueError(f"GUST {sid}: DLOAD must name a TLOAD1 or RLOAD1 (integer > 0)")
    if wg is None or wg == 0.0:
        raise ValueError(f"GUST {sid}: WG (gust velocity over flight speed) must be "
                         "non-zero")
    if v is None or not v > 0.0:
        raise ValueError(f"GUST {sid}: V must be > 0")
    _refuse_extra("GUST", sid, fields, 6)
    bulk.gusts[sid] = Gust(sid=sid, dload=dload, wg=wg, x0=x0 or 0.0, v=v)


def _load_type(card: str, sid: int, value: str) -> None:
    """TYPE of TLOAD1/RLOAD1: an applied load only (QRG p. 2943, remark 2)."""
    if value and value.upper() not in ("0", "L", "LO", "LOA", "LOAD"):
        raise ValueError(f"{card} {sid}: TYPE = {value} is enforced motion, which sbeam "
                         "does not have; leave TYPE blank")


def _zero_or_blank(card: str, sid: int, name: str, value: str) -> None:
    if not value:
        return
    try:
        zero = float(value.replace("D", "E").replace("d", "e")) == 0.0
    except ValueError:
        zero = False
    if not zero:
        raise ValueError(f"{card} {sid}: {name} = {value} is not supported; the gust "
                         "delay is set by GUST X0. Leave it blank")


def _handle_tload1(fields: list[str], bulk: BulkData) -> None:
    """TLOAD1  SID  EXCITEID  DELAY  TYPE  TID  US0  VS0   (QRG p. 2942)."""
    sid = to_int(fields[1])
    if sid in bulk.tload1s or sid in bulk.rload1s:
        raise ValueError(f"Duplicate dynamic load SID {sid} (TLOAD1): MSC adds loads of "
                         "one SID together; sbeam reads one TLOAD1 or RLOAD1 per SID")
    exciteid = to_int_or_none(_f(fields, 2))
    if exciteid is None or exciteid < 1:
        raise ValueError(f"TLOAD1 {sid}: EXCITEID must name a DAREA set (integer > 0)")
    _zero_or_blank("TLOAD1", sid, "DELAY", _f(fields, 3))
    _load_type("TLOAD1", sid, _f(fields, 4))
    tid_s = _f(fields, 5)
    if not _is_int(tid_s) or int(tid_s) < 1:
        raise ValueError(f"TLOAD1 {sid}: TID = {tid_s or 'blank'} must be the ID of a "
                         "TABLED1 (a constant F for all time has no Fourier transform)")
    for name, i in (("US0", 6), ("VS0", 7)):
        v = to_float_or_none(_f(fields, i))
        if v:
            raise ValueError(f"TLOAD1 {sid}: {name} = {v:g} belongs to enforced motion, "
                             "which sbeam does not have")
    _refuse_extra("TLOAD1", sid, fields, 8)
    bulk.tload1s[sid] = Tload1(sid=sid, exciteid=exciteid, tid=int(tid_s))


def _handle_rload1(fields: list[str], bulk: BulkData) -> None:
    """RLOAD1  SID  EXCITEID  DELAY  DPHASE  TC/RC  TD/RD  TYPE   (QRG p. 2698)."""
    sid = to_int(fields[1])
    if sid in bulk.tload1s or sid in bulk.rload1s:
        raise ValueError(f"Duplicate dynamic load SID {sid} (RLOAD1): MSC adds loads of "
                         "one SID together; sbeam reads one TLOAD1 or RLOAD1 per SID")
    exciteid = to_int_or_none(_f(fields, 2))
    if exciteid is None or exciteid < 1:
        raise ValueError(f"RLOAD1 {sid}: EXCITEID must name a DAREA set (integer > 0)")
    _zero_or_blank("RLOAD1", sid, "DELAY", _f(fields, 3))
    _zero_or_blank("RLOAD1", sid, "DPHASE", _f(fields, 4))
    load = Rload1(sid=sid, exciteid=exciteid)
    for name, i in (("C", 5), ("D", 6)):
        s = _f(fields, i)
        if not s:
            continue
        if _is_int(s):
            if int(s) < 0:
                raise ValueError(f"RLOAD1 {sid}: T{name} = {s} must be > 0")
            setattr(load, "t" + name.lower(), int(s) or None)
        else:
            setattr(load, "r" + name.lower(), to_float(s))
    if load.tc is None and load.td is None and load.rc == 0.0 and load.rd == 0.0:
        raise ValueError(f"RLOAD1 {sid}: TC/RC and TD/RD are both blank or zero (QRG "
                         "p. 2699, remark 2)")
    _load_type("RLOAD1", sid, _f(fields, 7))
    _refuse_extra("RLOAD1", sid, fields, 8)
    bulk.rload1s[sid] = load


def _handle_darea(fields: list[str], bulk: BulkData) -> None:
    """DAREA  SID  P1  C1  A1  P2  C2  A2   (QRG p. 1554)."""
    sid = to_int(fields[1])
    card = bulk.dareas.setdefault(sid, Darea(sid=sid))
    for i in (2, 5):
        if not any(_f(fields, i + n) for n in range(3)):
            continue
        p = to_int_or_none(_f(fields, i))
        c = to_int_or_none(_f(fields, i + 1))
        a = to_float_or_none(_f(fields, i + 2))
        if p is None or p < 1:
            raise ValueError(f"DAREA {sid}: P = {_f(fields, i) or 'blank'} must be a "
                             "grid ID")
        if c is None or not 1 <= c <= 6:
            raise ValueError(f"DAREA {sid}: grid {p}: C = {_f(fields, i + 1) or 'blank'} "
                             "must be a component 1 to 6 (sbeam has no scalar points)")
        if a:
            raise ValueError(
                f"DAREA {sid}: grid {p} component {c}: A = {a:g}. sbeam applies no dynamic "
                "load but the gust, which the GUST card scales; MSC selects a load 'with "
                "zero load' with a gust (QRG, case control DLOAD, remark 3). Set A = 0.")
        card.points.append((p, c))
    _refuse_extra("DAREA", sid, fields, 8)
    if not card.points:
        raise ValueError(f"DAREA {sid}: no point given")


def _handle_freq1(fields: list[str], bulk: BulkData) -> None:
    """FREQ1  SID  F1  DF  NDF   (QRG p. 1843)."""
    sid = to_int(fields[1])
    if sid in bulk.freq1s:
        raise ValueError(f"Duplicate FREQ1 SID {sid}: MSC merges the lists of one SID; "
                         "sbeam reads one list of equal steps")
    f1 = to_float_or_none(_f(fields, 2))
    df = to_float_or_none(_f(fields, 3))
    ndf = to_int_or_none(_f(fields, 4))
    if f1 is None or f1 < 0.0:
        raise ValueError(f"FREQ1 {sid}: F1 must be >= 0")
    if df is None or not df > 0.0:
        raise ValueError(f"FREQ1 {sid}: DF must be > 0")
    if ndf is not None and ndf < 1:
        raise ValueError(f"FREQ1 {sid}: NDF = {ndf} must be > 0")
    _refuse_extra("FREQ1", sid, fields, 5)
    bulk.freq1s[sid] = Freq1(sid=sid, f1=f1, df=df, ndf=1 if ndf is None else ndf)


def _handle_tstep(fields: list[str], conts: list[list[str]], bulk: BulkData) -> None:
    """TSTEP  SID  N1  DT1  NO1 / N2  DT2  NO2 …   (QRG p. 2965)."""
    sid = to_int(fields[1])
    if sid in bulk.tsteps:
        raise ValueError(f"Duplicate TSTEP SID {sid}")
    rows: list[tuple[int, float, int]] = []
    for n_row, row in enumerate([fields] + conts):
        n = to_int_or_none(_f(row, 2))
        dt = to_float_or_none(_f(row, 3))
        no = to_int_or_none(_f(row, 4))
        if n is None or n < 1:
            raise ValueError(f"TSTEP {sid}: row {n_row + 1}: N must be >= 1")
        if dt is None or not dt > 0.0:
            raise ValueError(f"TSTEP {sid}: row {n_row + 1}: DT must be > 0")
        if no is not None and no < 1:
            raise ValueError(f"TSTEP {sid}: row {n_row + 1}: NO = {no} must be > 0")
        _refuse_extra("TSTEP", sid, row, 5)
        rows.append((n, dt, 1 if no is None else no))
    bulk.tsteps[sid] = Tstep(sid=sid, rows=rows)


def _table_pairs(card: str, tid: int, fields: list[str], conts: list[list[str]],
                 first: int) -> tuple[list[float], list[float]]:
    """(x, y) pairs up to ENDT; a pair with SKIP in either field is dropped."""
    extra = [f.strip() for f in fields[first:9] if f.strip()]
    if extra:
        raise ValueError(f"{card} {tid}: field(s) {extra} on the first line are not read; "
                         "the table starts on the continuation")
    tokens = [t.strip() for cont in conts for t in cont[1:9]]
    while tokens and not tokens[-1]:
        tokens.pop()
    xs: list[float] = []
    ys: list[float] = []
    ended = False
    for k in range(0, len(tokens), 2):
        pair = tokens[k:k + 2]
        if any(t.upper() == "ENDT" for t in pair):
            ended = True
            if any(t for t in tokens[k + 2:]) or (pair[0].upper() != "ENDT" and pair[0]):
                raise ValueError(f"{card} {tid}: data after or beside ENDT")
            break
        if any(t.upper() == "SKIP" for t in pair):
            continue
        if len(pair) < 2 or not pair[0] or not pair[1]:
            raise ValueError(f"{card} {tid}: a frequency with no value (or a blank field "
                             "inside the table)")
        xs.append(to_float(pair[0]))
        ys.append(to_float(pair[1]))
    if not ended:
        raise ValueError(f"{card} {tid}: the table has no ENDT")
    if not xs:
        raise ValueError(f"{card} {tid}: the table is empty")
    if any(x < 0.0 for x in xs):
        raise ValueError(f"{card} {tid}: a frequency is negative")
    steps = [b - a for a, b in zip(xs, xs[1:])]
    if any(s == 0.0 for s in steps):
        raise ValueError(f"{card} {tid}: a repeated frequency (a discontinuity) is not "
                         "supported")
    if steps and not (all(s > 0.0 for s in steps) or all(s < 0.0 for s in steps)):
        raise ValueError(f"{card} {tid}: frequencies must be ascending or descending, "
                         "not both")
    if steps and steps[0] < 0.0:
        xs.reverse()
        ys.reverse()
    return xs, ys


def _handle_tabdmp1(fields: list[str], conts: list[list[str]], bulk: BulkData) -> None:
    """TABDMP1  TID  TYPE / f1 g1 f2 g2 … ENDT   (QRG p. 2855)."""
    tid = to_int(fields[1])
    if tid in bulk.tabdmp1s:
        raise ValueError(f"Duplicate TABDMP1 TID {tid}")
    dtype = _f(fields, 2).upper() or "G"
    if dtype not in ("G", "CRIT", "Q"):
        raise ValueError(f"TABDMP1 {tid}: TYPE = {dtype} must be G, CRIT or Q")
    fs, gs = _table_pairs("TABDMP1", tid, fields, conts, 3)
    bulk.tabdmp1s[tid] = Tabdmp1(tid=tid, dtype=dtype, fs=fs, gs=gs)


def _handle_tabrnd1(fields: list[str], conts: list[list[str]], bulk: BulkData) -> None:
    """TABRND1  TID  XAXIS  YAXIS / f1 g1 f2 g2 … ENDT   (QRG p. 2891)."""
    tid = to_int(fields[1])
    if tid in bulk.tabrnd1s or tid in bulk.tabrndgs:
        raise ValueError(f"Duplicate TABRND1/TABRNDG TID {tid}")
    axes = []
    for name, i in (("XAXIS", 2), ("YAXIS", 3)):
        a = _f(fields, i).upper() or "LINEAR"
        if a not in ("LINEAR", "LOG"):
            raise ValueError(f"TABRND1 {tid}: {name} = {a} must be LINEAR or LOG")
        axes.append(a)
    fs, gs = _table_pairs("TABRND1", tid, fields, conts, 4)
    if len(fs) < 2:
        raise ValueError(f"TABRND1 {tid}: at least two entries are needed (QRG p. 2891, "
                         "remark 3)")
    if axes[0] == "LOG" and min(fs) <= 0.0 or axes[1] == "LOG" and min(gs) <= 0.0:
        raise ValueError(f"TABRND1 {tid}: a value on a LOG axis is not positive (QRG "
                         "p. 2892, remark 8)")
    bulk.tabrnd1s[tid] = Tabrnd1(tid=tid, xaxis=axes[0], yaxis=axes[1], fs=fs, gs=gs)


def _handle_tabrndg(fields: list[str], bulk: BulkData) -> None:
    """TABRNDG  TID  TYPE  L/U  WG   (QRG p. 2894)."""
    tid = to_int(fields[1])
    if tid in bulk.tabrnd1s or tid in bulk.tabrndgs:
        raise ValueError(f"Duplicate TABRND1/TABRNDG TID {tid}")
    ptype = to_int_or_none(_f(fields, 2))
    lu = to_float_or_none(_f(fields, 3))
    wg = to_float_or_none(_f(fields, 4))
    if ptype not in (1, 2):
        raise ValueError(f"TABRNDG {tid}: TYPE = {_f(fields, 2) or 'blank'} must be 1 (von "
                         "Karman) or 2 (Dryden)")
    if lu is None or not lu > 0.0:
        raise ValueError(f"TABRNDG {tid}: L/U must be > 0")
    if wg is None or not wg > 0.0:
        raise ValueError(f"TABRNDG {tid}: WG (the RMS gust velocity) must be > 0")
    _refuse_extra("TABRNDG", tid, fields, 5)
    bulk.tabrndgs[tid] = Tabrndg(tid=tid, ptype=int(ptype or 0), l_over_u=lu, wg=wg)


def _handle_randps(fields: list[str], bulk: BulkData) -> None:
    """RANDPS  SID  J  K  X  Y  TID   (QRG p. 2655)."""
    sid = to_int(fields[1])
    j = to_int_or_none(_f(fields, 2))
    k = to_int_or_none(_f(fields, 3))
    x = to_float_or_none(_f(fields, 4))
    y = to_float_or_none(_f(fields, 5))
    tid = to_int_or_none(_f(fields, 6))
    if j is None or k is None or j < 1 or k < 1:
        raise ValueError(f"RANDPS {sid}: J and K must be subcase IDs (integer > 0)")
    if j != k:
        raise ValueError(f"RANDPS {sid}: J = {j}, K = {k} is a cross spectrum between two "
                         "subcases, which sbeam does not have; give J = K")
    if x is None or not x > 0.0 or y:
        raise ValueError(f"RANDPS {sid}: an auto spectrum needs X > 0 and Y = 0 (QRG "
                         "p. 2655, remark 2)")
    if tid is not None and tid < 1:
        raise ValueError(f"RANDPS {sid}: TID = {tid} must be > 0 or blank")
    if any(r.j == j for r in bulk.randps.get(sid, [])):
        raise ValueError(f"Duplicate RANDPS {sid} entry for subcase {j} (QRG p. 2655, "
                         "remark 8)")
    _refuse_extra("RANDPS", sid, fields, 7)
    bulk.randps.setdefault(sid, []).append(Randps(sid=sid, j=j, k=k, x=x, tid=tid))


FIELD_HANDLERS: dict[str, FieldHandler] = {
    "GUST": _handle_gust,
    "TLOAD1": _handle_tload1,
    "RLOAD1": _handle_rload1,
    "DAREA": _handle_darea,
    "FREQ1": _handle_freq1,
    "TABRNDG": _handle_tabrndg,
    "RANDPS": _handle_randps,
}
CONT_HANDLERS: dict[str, ContHandler] = {}
MULTI_HANDLERS: dict[str, MultiHandler] = {
    "TSTEP": _handle_tstep,
    "TABDMP1": _handle_tabdmp1,
    "TABRND1": _handle_tabrnd1,
}
