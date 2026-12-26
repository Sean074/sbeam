"""Bulk-data handlers of the SOL 145 cards (#149): MSC layouts, every field read or refused.

Printed pages are those of the MSC Nastran 2024.1 Quick Reference Guide.
"""
from __future__ import annotations

from typing import Callable

from sbeam.model.bulk_data import BulkData
from sbeam.model.flutter import Flfact, Flutter
from sbeam.parser.bulk_fields import list_fields, to_float, to_int

FieldHandler = Callable[[list[str], BulkData], None]
ContHandler = Callable[[list[str], "list[str] | None", BulkData], None]
MultiHandler = Callable[[list[str], "list[list[str]]", BulkData], None]

#: FLUTTER METHOD values MSC defines and sbeam does not solve (QRG p. 1832)
_OTHER_METHODS = {
    "K": "the K method", "KE": "the KE method",
    "PKNL": "the PK method with no looping", "PKS": "the PK sweep method",
    "PKNLS": "the PK sweep method with no looping",
}


def _f(fields: list[str], i: int) -> str:
    return fields[i].strip() if len(fields) > i else ""


def _handle_flfact(fields: list[str], conts: list[list[str]], bulk: BulkData) -> None:
    """FLFACT  SID  F1  F2 …   or   FLFACT  SID  F1  THRU  FNF  NF  FMID   (QRG p. 1817)."""
    sid = to_int(fields[1])
    if sid < 1:
        raise ValueError(f"FLFACT {sid}: SID must be > 0")
    if sid in bulk.flfacts:
        raise ValueError(f"Duplicate FLFACT SID {sid} (QRG p. 1817: SID is unique)")
    values = list_fields(fields[2:], conts, f"FLFACT {sid}",
                         "embedded blank fields are not allowed (QRG p. 1817, remark 2)")
    if not values:
        raise ValueError(f"FLFACT {sid}: no factor is given")
    if len(values) > 1 and values[1].upper() == "THRU":
        if conts:
            raise ValueError(f"FLFACT {sid}: the THRU form has no continuation")
        if len(values) < 4 or len(values) > 5:
            raise ValueError(f"FLFACT {sid}: the THRU form is F1 THRU FNF NF [FMID]")
        f1, fnf, nf = to_float(values[0]), to_float(values[2]), to_int(values[3])
        if nf < 1:
            raise ValueError(f"FLFACT {sid}: NF = {nf} must be > 0")
        if nf == 1 and f1 != fnf:
            raise ValueError(f"FLFACT {sid}: NF = 1 gives one factor, but F1 = {f1:g} and "
                             f"FNF = {fnf:g} differ")
        fmid = to_float(values[4]) if len(values) == 5 else 0.5 * (f1 + fnf)
        if not min(f1, fnf) <= fmid <= max(f1, fnf):
            # remark 4: "FMID must lie between F1 and FNF; otherwise, FMID will be set to
            # (F1 + FNF)/2".  sbeam refuses a value it would replace (rule 9)
            raise ValueError(f"FLFACT {sid}: FMID = {fmid:g} does not lie between F1 = "
                             f"{f1:g} and FNF = {fnf:g} (QRG p. 1817, remark 4)")
        if f1 == fnf:
            factors = [f1] * nf
        else:
            # remark 4, as printed
            factors = []
            for i in range(1, nf + 1):
                a, b = (fnf - fmid) * (nf - i), (fmid - f1) * (i - 1)
                if a + b == 0.0:
                    raise ValueError(f"FLFACT {sid}: FMID equal to F1 or FNF leaves factor "
                                     f"{i} undefined (QRG p. 1817, remark 4)")
                factors.append((f1 * a + fnf * b) / (a + b))
    else:
        if any(v.upper() == "THRU" for v in values):
            raise ValueError(f"FLFACT {sid}: THRU is read as the third field only "
                             "(F1 THRU FNF NF FMID)")
        factors = [to_float(v) for v in values]
    bulk.flfacts[sid] = Flfact(sid=sid, factors=factors)


def _handle_flutter(fields: list[str], bulk: BulkData) -> None:
    """FLUTTER  SID  METHOD  DENS  MACH  RFREQ/VEL  IMETH  NVALUE/OMAX  EPS   (QRG p. 1832)."""
    sid = to_int(fields[1])
    if sid < 1:
        raise ValueError(f"FLUTTER {sid}: SID must be > 0")
    if sid in bulk.flutters:
        raise ValueError(f"Duplicate FLUTTER SID {sid}")
    method = _f(fields, 2).upper()
    if method in _OTHER_METHODS:
        raise ValueError(f"FLUTTER {sid}: METHOD = {method} is {_OTHER_METHODS[method]}, "
                         "which sbeam does not have; sbeam solves METHOD = PK only")
    if method != "PK":
        raise ValueError(f"FLUTTER {sid}: METHOD = {method or 'blank'} is not a flutter "
                         "method (QRG p. 1832); sbeam solves METHOD = PK")
    ids = []
    for name, i in (("DENS", 3), ("MACH", 4), ("VEL", 5)):
        if not _f(fields, i):
            raise ValueError(f"FLUTTER {sid}: {name} (field {i + 1}) is required: the "
                             "FLFACT it names")
        value = to_int(fields[i])
        if value < 1:
            raise ValueError(f"FLUTTER {sid}: {name} = {value} must be > 0")
        ids.append(value)
    imeth = _f(fields, 6).upper()
    if imeth not in ("", "L"):
        # S is for the K and KE methods; TCUB is the termwise cubic of the PK methods
        # (QRG p. 1833, remark 6)
        raise ValueError(f"FLUTTER {sid}: IMETH = {imeth} is not supported; sbeam computes "
                         "the aerodynamics at each iterated reduced frequency and "
                         "interpolates nothing, so IMETH must be blank or L")
    nvalue = None
    if _f(fields, 7):
        try:
            nvalue = int(_f(fields, 7))
        except ValueError:
            raise ValueError(f"FLUTTER {sid}: field 8 = {_f(fields, 7)} is not an integer; "
                             "for METHOD = PK it is NVALUE, the number of roots printed "
                             "(OMAX belongs to the PKS and PKNLS methods)") from None
        if nvalue < 1:
            raise ValueError(f"FLUTTER {sid}: NVALUE = {nvalue} must be > 0")
    eps = 1.0e-3
    if _f(fields, 8):
        eps = to_float(fields[8])
        if not eps > 0.0:
            raise ValueError(f"FLUTTER {sid}: EPS = {eps:g} must be > 0")
    bulk.flutters[sid] = Flutter(sid=sid, method=method, dens=ids[0], mach=ids[1],
                                 vel=ids[2], nvalue=nvalue, eps=eps)


FIELD_HANDLERS: dict[str, FieldHandler] = {
    "FLUTTER": _handle_flutter,
}
CONT_HANDLERS: dict[str, ContHandler] = {}
MULTI_HANDLERS: dict[str, MultiHandler] = {
    "FLFACT": _handle_flfact,
}
