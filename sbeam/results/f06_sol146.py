"""The .f06 block of a SOL 146 subcase (#16).

MSC prints nothing by default in SOL 146 ([MSC-AAUG-2021-3] p. 646); sbeam prints the
loads of every monitor point and section cut of the deck, as it does in SOL 144.
"""
from __future__ import annotations

import math
from datetime import datetime

import numpy as np

from sbeam.solver.unused import mkaero1_reason
from sbeam.model.bulk_data import BulkData
from sbeam.parser.case_control import CaseControl
from sbeam.results.f06_writer import (
    fmt as _fmt, hdr as _hdr, headings as _headings, mass_case_heading,
)
from sbeam.solver.sol146 import LoadChannel, Sol146Result

_KIND = {"TRANSIENT": "DISCRETE GUST BY THE FOURIER METHOD",
         "FREQUENCY": "HARMONIC GUST: FREQUENCY RESPONSE",
         "RANDOM": "CONTINUOUS TURBULENCE: RANDOM RESPONSE"}


#: the heading over ``_channel_label``, cell for cell
_LEAD = f"      {'TYPE':<8}{'NAME':<10}{'STATION':<12}{'COMP':>6}"


def _channel_label(ch: LoadChannel) -> str:
    at = "" if ch.station is None else f"{ch.station:>12.5g}"
    return f"      {ch.source:<8}{ch.name:<10}{at:<12}{ch.component:>6}"


def build_f06_sol146_text(case_control: CaseControl, bulk: BulkData, result: Sol146Result,
                          subcase_id: int = 1) -> str:
    """Return the SOL 146 .f06 block of one subcase."""
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    title, heading_lines = _headings(case_control, subcase_id, "sbeam SOL 146")
    r = result
    f = r.frequencies_hz
    lines: list[str] = []
    lines.append(f"1                                                                           {'sbeam':>20}")
    lines.append("                                          SOL 146 DYNAMIC AEROELASTIC RESPONSE")
    lines.append(f"                                          {title}")
    lines += [f"                                          {h}" for h in heading_lines]
    lines += [f"                                          {h}"
              for h in mass_case_heading(case_control, bulk, subcase_id)]
    lines.append(f"                                          DATE: {now}")
    lines.append("")
    lines.append(f"                           SUBCASE {subcase_id}        {_KIND[r.kind]}")
    lines.append("")
    d = r.gust_direction
    lines.append("      F L I G H T   C O N D I T I O N   A N D   G U S T")
    lines.append("")
    lines.append(f"      MACH = {r.mach:<12.5g} Q = {_fmt(r.q).strip():<16} "
                 f"VELOCITY = {_fmt(r.velocity).strip():<16} REFC = {_fmt(r.refc).strip()}")
    lines.append(f"      GUST DIRECTION (BASIC) = ({d[0]:.4f}, {d[1]:.4f}, {d[2]:.4f})"
                 f"      REFERENCE POINT X (BASIC) = {_fmt(r.x0_basic).strip()}")
    lines.append(f"      ANALYSIS FREQUENCIES: {len(f)} FROM {f[0]:.5g} TO {f[-1]:.5g} HZ"
                 f"      REDUCED FREQUENCY k: {r.reduced_frequencies[0]:.5g} TO "
                 f"{r.reduced_frequencies[-1]:.5g}")
    lines.append("      AERODYNAMIC MATRICES ARE COMPUTED AT EVERY ANALYSIS FREQUENCY (NO "
                 "INTERPOLATION IN k).")
    if bulk.mkaero1s:
        lines.append(f"      THE MKAERO1 TABLE OF THE DECK IS NOT USED: {mkaero1_reason(146)}.")
    lines.append("")
    lines.append("      M O D E S")
    lines.append("")
    lines.append(_hdr(f"      {'MODE':>10}", "FREQ (HZ)", "DAMPING g"))
    for i, (fn, g) in enumerate(zip(r.mode_frequencies_hz, r.modal_damping_g), start=1):
        rigid = "     RIGID BODY" if i <= r.n_rigid else ""
        lines.append(f"      {i:>10}{_fmt(fn)}{_fmt(g)}{rigid}")
    lines.append("")
    for note in r.notes:
        lines.append(f"      NOTE: {note}")
    if r.notes:
        lines.append("")

    if r.kind == "TRANSIENT":
        assert r.times is not None and r.load_history is not None and r.period is not None
        assert r.gust_history is not None
        lines.append(f"      FOURIER SERIES: PERIOD 1/DF = {r.period:.6g}      OUTPUT TIMES: "
                     f"{len(r.times)} FROM 0 TO {r.times[-1]:.6g}")
        lines.append("      THE TERM AT F = 0 IS NOT SOLVED: EVERY RESPONSE IS ZERO AT T = 0, "
                     "BEFORE THE GUST ARRIVES.")
        lines.append(f"      MOTION OVER THE LAST TENTH OF THE PERIOD: "
                     f"{100.0 * (r.decay or 0.0):.3f} % OF THE RANGE (WORST LOAD; A WARNING "
                     "ABOVE 1 %)")
        lines.append(f"      GUST HARMONICS IN THE TOP TENTH OF THE FREQUENCY RANGE: "
                     f"{100.0 * (r.spectrum_tail or 0.0):.3f} % OF THE LARGEST")
        lines.append(f"      PEAK GUST ANGLE AT THE REFERENCE POINT = "
                     f"{_fmt(float(np.max(np.abs(r.gust_history)))).strip()} RAD")
        lines.append("")
        lines.append("                          L O A D   E N V E L O P E   O V E R   T H E   "
                     "O U T P U T   T I M E S")
        lines.append("")
        lines.append(_hdr(_LEAD, "MAX", "T-MAX", "MIN", "T-MIN"))
        # round-off on a channel that carries no load is written as zero (as #126)
        hist = np.where(np.abs(r.load_history) < 1.0e-9 * float(np.max(np.abs(
            r.load_history), initial=0.0)), 0.0, r.load_history)
        for n, ch in enumerate(r.channels):
            i_max, i_min = int(np.argmax(hist[:, n])), int(np.argmin(hist[:, n]))
            lines.append(_channel_label(ch) + _fmt(hist[i_max, n]) + _fmt(r.times[i_max])
                         + _fmt(hist[i_min, n]) + _fmt(r.times[i_min]))
        lines.append("")
        names = sorted({ch.name for ch in r.channels if ch.source != "MONSECT"})
        for name in names:
            cols = [n for n, ch in enumerate(r.channels) if ch.name == name]
            kind = r.channels[cols[0]].source
            lines.append(f"      MONITOR {name:<8}  {kind}      T I M E   H I S T O R Y")
            lines.append(_hdr("", "TIME", "GUST ANGLE",
                              *(r.channels[c].component for c in cols)))
            for m, t in enumerate(r.times):
                lines.append(_fmt(t) + _fmt(r.gust_history[m])
                             + "".join(_fmt(hist[m, c]) for c in cols))
            lines.append("")
    elif r.kind == "FREQUENCY":
        assert r.input_spectrum is not None
        lines.append("                          P E A K   F R E Q U E N C Y   R E S P O N S E")
        lines.append("")
        lines.append(_hdr(_LEAD, "MAGNITUDE", "PHASE (DEG)", "FREQUENCY"))
        h = r.h_load * r.input_spectrum[:, None]
        h = np.where(np.abs(h) < 1.0e-9 * float(np.max(np.abs(h), initial=0.0)), 0.0, h)
        for n, ch in enumerate(r.channels):
            i = int(np.argmax(np.abs(h[:, n])))
            lines.append(_channel_label(ch) + _fmt(abs(h[i, n]))
                         + _fmt(math.degrees(float(np.angle(h[i, n])))) + _fmt(f[i]))
        lines.append("")
    else:
        assert r.load_rms is not None and r.load_n0 is not None and r.correlation is not None
        lines.append(f"      INPUT SPECTRUM: {r.psd_table}      RMS = "
                     f"{_fmt(r.input_rms or 0.0).strip()}      N0 = "
                     f"{_fmt(r.input_n0 or 0.0).strip()} HZ")
        lines.append("      RMS AND N0 BY THE TRAPEZOID OVER THE ANALYSIS FREQUENCIES; THE "
                     "SPECTRUM IS ZERO OUTSIDE THEM.")
        lines.append("")
        lines.append("                          R A N D O M   R E S P O N S E")
        lines.append("")
        lines.append(_hdr(_LEAD, "RMS", "N0 (HZ)"))
        # round-off is written as zero (#126): a load 1e-9 of the largest is not a load
        floor = 1.0e-9 * float(np.max(r.load_rms, initial=0.0))
        for n, ch in enumerate(r.channels):
            quiet = r.load_rms[n] <= floor
            lines.append(_channel_label(ch) + _fmt(0.0 if quiet else r.load_rms[n])
                         + _fmt(0.0 if quiet else r.load_n0[n]))
        lines.append("")
        live = [n for n, ch in enumerate(r.channels)
                if ch.source != "MONSECT" and r.load_rms[n] > 1.0e-9 * float(r.load_rms.max())]
        if len(live) > 1:
            lines.append("                          C O R R E L A T I O N   C O E F F I C I E N "
                         "T S   (MONITOR POINTS)")
            lines.append("")
            tags = [f"{r.channels[n].name}.{r.channels[n].component}" for n in live]
            for start in range(0, len(live), 8):
                block = live[start:start + 8]
                lines.append(" " * 22 + "".join(f"{t:>14}" for t in tags[start:start + 8]))
                for row, tag in zip(live, tags):
                    lines.append(f"      {tag:<16}"
                                 + "".join(f"{r.correlation[row, c]:>14.6f}" for c in block))
                lines.append("")
    lines.append("                                       * * * END OF JOB * * *")
    lines.append("")
    return "\n".join(lines) + "\n"
