"""The .f06 block and the CSV of a SOL 145 subcase (#149).

The flutter summary is MSC's, line for line ([MSC-AAUG-2021-3] example HA145B; gated
against an MSC.NASTRAN f06 in ``tests/results/test_f06_sol145.py``).  The table of
crossings that follows it is sbeam's.
"""
from __future__ import annotations

import csv
from datetime import datetime

from sbeam.model.bulk_data import BulkData
from sbeam.parser.case_control import CaseControl
from sbeam.results.f06_writer import (
    fmt as _fmt, hdr as _hdr, headings as _headings, mass_case_heading,
)
from sbeam.solver.sol145 import FlutterCurve, FlutterRoot, Sol145Result
from sbeam.types import StrPath

#: MSC's column heading of the flutter summary
SUMMARY_HEADING = ("       KFREQ            1./KFREQ         VELOCITY            DAMPING"
                   "         FREQUENCY            COMPLEX   EIGENVALUE")
#: what MSC prints for 1/k of a real root (k = 0)
_INV_K_ZERO = "9.9999996E+24"

CSV_COLUMNS = ("subcase", "density_ratio", "mach", "point", "branch", "kfreq", "velocity",
               "damping", "frequency_hz", "eig_real", "eig_imag")


def summary_row(root: FlutterRoot, vref: float = 1.0) -> str:
    """One row of the summary, in MSC's format (F14.4, 1PE20.7, 5(1PE18.7))."""
    inv = f"{_INV_K_ZERO:>20}" if root.kfreq == 0.0 else f"{1.0 / root.kfreq:20.7E}"
    p = root.eigenvalue
    return (f"{root.kfreq:14.4f}{inv}{root.velocity / vref:18.7E}{root.damping:18.7E}"
            f"{root.frequency:18.7E}{p.real:18.7E}{p.imag:18.7E}")


def point_heading(n: int, mach: float, density_ratio: float, method: str) -> str:
    return (f"       POINT = {n:4d}     MACH NUMBER = {mach:7.4f}     DENSITY RATIO = "
            f"{density_ratio:11.4E}     METHOD = {method}  ")


def _summary(curve: FlutterCurve, r: Sol145Result) -> list[str]:
    lines: list[str] = []
    n_points = curve.n_points if r.nvalue is None else min(r.nvalue, curve.n_points)
    for n in range(1, n_points + 1):
        lines.append("0                                                       "
                     "FLUTTER  SUMMARY")
        lines.append("                         CONFIGURATION = AEROSG2D     XY-SYMMETRY = "
                     "ASYMMETRIC     XZ-SYMMETRY = ASYMMETRIC")
        lines.append(point_heading(n, curve.mach, curve.density_ratio, r.method))
        lines += ["", "", SUMMARY_HEADING]
        lines += [summary_row(root, r.vref) for root in curve.point(n)]
        lines.append("")
    return lines


def _crossings(curve: FlutterCurve, r: Sol145Result) -> list[str]:
    lines = ["      C R O S S I N G S   O F   Z E R O   D A M P I N G"
             f"      MACH = {curve.mach:.4f}   DENSITY RATIO = {curve.density_ratio:.4E}",
             ""]
    if curve.crossings:
        lines.append(_hdr(f"      {'KIND':<14}{'SENSE':<6}", "VELOCITY", "FREQUENCY",
                          "BETWEEN", "AND"))
        for c in curve.crossings:
            lines.append(f"      {c.kind:<14}{c.direction:<6}{_fmt(c.velocity / r.vref)}"
                         f"{_fmt(c.frequency)}{_fmt(c.v_below / r.vref)}"
                         f"{_fmt(c.v_above / r.vref)}")
    else:
        lines.append("      NO ROOT CHANGES THE SIGN OF ITS DAMPING BETWEEN THE LISTED "
                     "VELOCITIES.")
    for b, v in curve.born_unstable:
        first = curve.branch(b)[0]
        what = ("REAL ROOT" if first.is_real
                else f"ROOT AT {first.frequency:.5g} HZ")
        where = ("THE FIRST VELOCITY" if v == curve.velocities[0]
                 else f"VELOCITY {_fmt(v / r.vref).strip()}, WHERE IT IS FIRST LISTED")
        lines.append(f"      UNSTABLE WITHOUT A CROSSING: {what} AT {where}.")
    zeros = sorted(set(curve.n_zero))
    if zeros != [0]:
        count = str(zeros[0]) if len(zeros) == 1 else f"{zeros[0]} TO {zeros[-1]}"
        lines.append(f"      ROOTS AT ZERO (RIGID-BODY MOTION THE AIR DOES NOT RESTORE), "
                     f"NOT LISTED: {count}")
    for v, n in curve.miscount:
        lines.append(f"      AT VELOCITY {_fmt(v / r.vref).strip()} THE ROOTS FOUND ARE "
                     f"{abs(n)} {'MORE' if n > 0 else 'FEWER'} THAN TWICE THE MODES: A "
                     "ROOT IS REAL AT k = 0 AND OSCILLATORY AT ITS OWN k, OR THE REVERSE.")
    lines.append("")
    return lines


def build_f06_sol145_text(case_control: CaseControl, bulk: BulkData, result: Sol145Result,
                          subcase_id: int = 1) -> str:
    """Return the SOL 145 .f06 block of one subcase."""
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    title, heading_lines = _headings(case_control, subcase_id, "sbeam SOL 145")
    r = result
    lines: list[str] = []
    lines.append(f"1                                                                           {'sbeam':>20}")
    lines.append("                                          SOL 145 FLUTTER BY THE PK METHOD")
    lines.append(f"                                          {title}")
    lines += [f"                                          {h}" for h in heading_lines]
    lines += [f"                                          {h}"
              for h in mass_case_heading(case_control, bulk, subcase_id)]
    lines.append(f"                                          DATE: {now}")
    lines.append("")
    lines.append(f"                           SUBCASE {subcase_id}        FLUTTER {r.flutter_sid}")
    lines.append("")
    lines.append(f"      REFC = {_fmt(r.refc).strip():<16} RHOREF = "
                 f"{_fmt(r.rhoref).strip():<16} VREF = {_fmt(r.vref).strip():<16} "
                 f"EPS = {r.eps:g}")
    lines.append("      AERODYNAMIC MATRICES ARE COMPUTED AT EACH ITERATED REDUCED FREQUENCY "
                 "(NO INTERPOLATION IN k).")
    lines.append("      ROOTS ARE LISTED REAL ROOTS FIRST, THEN IN ORDER OF FREQUENCY; A POINT "
                 "IS A PLACE IN THAT ORDER.")
    lines.append("      DAMPING, POSITIVE WHEN UNSTABLE. OSCILLATORY ROOT: g = 2 RE(p)/IM(p)."
                 " REAL ROOT (KFREQ = 0): p*REFC/(LN 2 * V), THE")
    lines.append("      RECIPROCAL OF THE DISTANCE IN CHORDS TO HALF OR DOUBLE AMPLITUDE, AS "
                 "MSC PRINTS IT: HALF THE g OF EQ. 2-176 OF MSC'S GUIDE.")
    lines.append("")
    lines.append("      M O D E S")
    lines.append("")
    lines.append(_hdr(f"      {'MODE':>10}", "FREQ (HZ)", "DAMPING g"))
    for i, (fn, g) in enumerate(zip(r.mode_freqs, r.damping_g), start=1):
        rigid = "     RIGID BODY" if i <= r.n_rigid else ""
        lines.append(f"      {i:>10}{_fmt(float(fn))}{_fmt(float(g))}{rigid}")
    lines.append("")
    for note in r.notes:
        lines.append(f"      NOTE: {note}")
    if r.notes:
        lines.append("")
    for curve in r.curves:
        lines += _summary(curve, r)
        lines += _crossings(curve, r)
    lines.append("                                       * * * END OF JOB * * *")
    lines.append("")
    return "\n".join(lines) + "\n"


def write_flutter_csv(path: StrPath, results: dict[int, Sol145Result]) -> None:
    """Every root of every subcase, one row each: the curves of the V-g and V-f plots.

    ``velocity`` is in the deck's units (not divided by VREF); ``point`` is the place in
    the summary; ``branch`` numbers the curve a root continues over speed.
    """
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(CSV_COLUMNS)
        for sc_id, r in sorted(results.items()):
            for curve in r.curves:
                for roots in curve.roots:
                    for n, root in enumerate(roots, start=1):
                        w.writerow([sc_id, repr(curve.density_ratio), repr(curve.mach), n,
                                    root.branch, repr(root.kfreq), repr(root.velocity),
                                    repr(root.damping), repr(root.frequency),
                                    repr(root.eigenvalue.real),
                                    repr(root.eigenvalue.imag)])
