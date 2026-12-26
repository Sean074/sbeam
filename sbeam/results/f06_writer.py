"""NASTRAN-style .f06 output writer for SOL 101 and SOL 103 results."""

import math
from datetime import datetime
from typing import Optional

import numpy as np

from sbeam.model.bulk_data import BulkData
from sbeam.results.results import (
    BarForce, BarStress, ManeuverResult, MonitorEnvelope, MonitorLoad,
    RodForce, RodStress,
    SectionCutEnvelope, SectionCutResult,
    GafSet, RfaSet, Sol101Result, Sol103Result, Sol144TrimResult, Sol144DivergResult,
    peak_grid_force,
)
from sbeam.results.section_cuts import component_legend, component_names, labelled
from sbeam.assembly.load_vector import build_grid_index
from sbeam.assembly.coord_transform import build_transform, get_transform
from sbeam.types import FloatArray
from sbeam.parser.case_control import CaseControl
from sbeam.model.load import Grav
from sbeam.results.noise import quiet, quiet6


# Width of one numeric column in the f06 listing.  Column headers must be laid
# out on this same width or they drift off their data (DEF-M7).
#: One numeric cell: 13 characters of ``1PE13.6`` behind a blank, so that a negative
#: value never abuts the cell before it and a row splits on blanks (#148).
_FIELD_W = 14


def _fmt(val: float) -> str:
    """Format a float as ``1PE13.6`` in a cell of ``_FIELD_W``: a blank always leads."""
    return f"{val:{_FIELD_W}.6E}"


def applied_load_resultant(
    bulk: BulkData, applied: FloatArray, grid_index: dict[int, int],
) -> tuple[FloatArray, FloatArray]:
    """The applied structural load of a trim subcase as one resultant (#6).

    Returns ``(ref, res6)``: the trim reference point in basic axes (the RCSID origin,
    the point the moment coefficients and the maneuver closure use) and the six
    components ``[FX, FY, FZ, MX, MY, MZ]`` of the subcase's LOAD set about it, in
    basic axes.  Not scaled by q.  The f06 block and the viewer both print this.
    """
    from sbeam.assembly.coord_transform import get_transform
    from sbeam.results.monitor_points import grid_resultant

    rcsid = bulk.aeros.rcsid if bulk.aeros is not None else 0
    ref = (np.asarray(get_transform(rcsid, bulk.cord2rs)[0], dtype=float)
           if rcsid else np.zeros(3))
    res6 = grid_resultant(applied, sorted(bulk.grids.keys()), bulk, grid_index, ref)
    return ref, np.asarray(res6, dtype=float)


def _applied_load_block(
    lines: list[str], bulk: BulkData, result: Sol144TrimResult,
    applied: FloatArray, grid_index: dict[int, int],
) -> None:
    """Append the APPLIED STRUCTURAL LOAD block of a trim subcase (#6).

    The resultant of ``applied_load_resultant``, so a reader sees at once what the
    trim balanced beside the aerodynamic and inertial loads.
    """
    ref, res6 = applied_load_resultant(bulk, applied, grid_index)
    res6 = quiet6(res6)                    # computed here, so treated here (#126)
    lines.append("                               A P P L I E D   S T R U C T U R A L   L O A D")
    lines.append("")
    lines.append(
        f"      LOAD = {result.load_sid}   RESULTANT ABOUT THE REFERENCE POINT (BASIC):"
        f"  X ={_fmt(ref[0])}  Y ={_fmt(ref[1])}  Z ={_fmt(ref[2])}"
    )
    lines.append(_hdr(" " * 8, "FX", "FY", "FZ", "MX", "MY", "MZ"))
    lines.append("        " + "".join(_fmt(v) for v in res6))
    lines.append("      ENTERS THE TRIM BALANCE BESIDE THE AERODYNAMIC AND INERTIAL LOADS "
                 "(NOT SCALED BY Q); INCLUDED IN THE NET LOADS AND THE APPLIED COLUMN.")
    lines.append("")


def _hdr(lead: str, *labels: str) -> str:
    """Lay column labels out on ``_FIELD_W`` so they cannot drift off their data.

    ``lead`` is the literal prefix that spans whatever non-numeric columns come
    first (grid/element ID, TYPE, …); it must be exactly as wide as the data
    row's own prefix.  Every remaining label is then right-justified in one
    ``_FIELD_W`` cell, matching ``_fmt``.  Labels longer than a cell are
    truncated so adjacent cells never abut (DEF-M7 / DEF-M13).
    """
    return lead + "".join(f"{h[:_FIELD_W]:>{_FIELD_W}}" for h in labels)


# Grid-row blocks (DISPLACEMENT, SPCFORCE, EIGENVECTOR, divergence mode shape)
# all share this data prefix: f"{gid:>14}     G  " — 22 characters.
_GRID_LEAD = f"{'POINT ID.':>15}   TYPE"
_DISP_HDR = _hdr(_GRID_LEAD, "T1", "T2", "T3", "R1", "R2", "R3")


def _transform_to_cd(t: FloatArray, r: FloatArray, gid: int, bulk: BulkData):
    """Rotate translation/rotation vectors into the grid's output (CD) coordinate frame."""
    cd = bulk.grids[gid].cd
    if cd != 0 and cd in bulk.cord2rs:
        R = build_transform(cd, bulk.cord2rs)
        t = R.T @ t
        r = R.T @ r
    return t, r


def coefficient_frame(bulk: BulkData) -> tuple[int, FloatArray, FloatArray]:
    """The transformation from basic to the AEROS reference frame (#82).

    Returns ``(rcsid, T, offset)`` with ``{x}ref = [T]{x}bas + offset``.  sbeam prints
    force and moment coefficients in basic axes; MSC prints them in the reference
    frame, so a coefficient triple there is ``[T]`` times sbeam's.  ``T`` is the
    identity when RCSID is 0.  The f06 block and the viewer both print this.
    """
    aeros = bulk.aeros
    rcsid = aeros.rcsid if aeros is not None else 0
    origin, rot = (np.zeros(3), np.eye(3))
    if rcsid:
        origin, rot = get_transform(rcsid, bulk.cord2rs)
    t_mat = np.asarray(rot, dtype=float).T        # basic -> reference
    offset = -t_mat @ np.asarray(origin, dtype=float)
    return rcsid, t_mat, offset


def _coefficient_frame_block(lines: list[str], bulk: BulkData) -> None:
    """State the frame of every force and moment coefficient in the trim block (#82).

    sbeam prints coefficients in basic axes (conventions charter §1-2).  MSC prints them
    in the AEROS RCSID reference frame after "TRANSFORMATION FROM BASIC TO REFERENCE
    COORDINATES" (MSC Nastran 2023.1 Aeroelastic Analysis User's Guide PDF p.233), so on
    a deck whose RCSID has z down (HA144A) sbeam's CZ and MSC's CZ have opposite signs.
    The header used to say just "CZ".  This prints MSC's transformation so a comparison
    can convert: a coefficient triple in the reference frame is [T] times the basic one.
    """
    rcsid, t_mat, offset = coefficient_frame(bulk)
    lines.append("      FORCE AND MOMENT COEFFICIENTS IN THIS BLOCK ARE IN BASIC AXES (CX, CY, CZ ALONG BASIC +X, +Y, +Z).")
    lines.append(f"      MSC NASTRAN PRINTS THEM IN THE AEROS REFERENCE FRAME (RCSID = {rcsid}): "
                 "{C}REF = [T] {C}BAS, WITH [T] BELOW.")
    lines.append("      URDD ROWS ARE PER UNIT OF THE URDD TRIM VARIABLE, WHICH IS A REFERENCE-FRAME COMPONENT.")
    lines.append("")
    lines.append("      TRANSFORMATION FROM BASIC TO REFERENCE COORDINATES:")
    for name, row, off, eq in zip("XYZ", t_mat, offset, ("   ", " = ", "   ")):
        cells = "  ".join(f"{v + 0.0:8.4f}" for v in row)
        suffix = "REF" if name == "Z" else "   "
        lines.append(f"      {{ {name} }}{suffix} {eq} [ {cells} ]  {{ {name} }}{'BAS' if name == 'Z' else '   '}"
                     f"  +  {{ {_fmt(off + 0.0).strip():>13} }}")
    lines.append("")


def _collect_grav_loads(bulk: BulkData, load_sid: int) -> list[Grav]:
    """Return list of Grav objects referenced by load_sid (direct or via LOAD card)."""
    gravs = []
    if load_sid in bulk.gravs:
        gravs.append(bulk.gravs[load_sid])
    elif load_sid in bulk.loads:
        for _, sid_i in bulk.loads[load_sid].components:
            if sid_i in bulk.gravs:
                gravs.append(bulk.gravs[sid_i])
    return gravs


def _displacement_block(
    lines: list[str], displacements: FloatArray, bulk: BulkData,
    grid_index: dict[int, int], gids_sorted: list[int],
) -> None:
    """Append a NASTRAN DISPLACEMENT VECTOR block (shared by SOL 101 / 144)."""
    lines.append("                                         D I S P L A C E M E N T   V E C T O R")
    lines.append("")
    lines.append(_DISP_HDR)
    for gid in gids_sorted:
        i = grid_index[gid]
        base = 6 * i
        t = displacements[base:base+3]
        r = displacements[base+3:base+6]
        t, r = _transform_to_cd(t, r, gid, bulk)
        lines.append(
            f"{gid:>14}     G  {_fmt(t[0])}{_fmt(t[1])}{_fmt(t[2])}{_fmt(r[0])}{_fmt(r[1])}{_fmt(r[2])}"
        )
    lines.append("")


def _bar_forces_block(
    lines: list[str], bulk: BulkData, bar_forces: dict[int, BarForce]
) -> None:
    """Append the NASTRAN ``FORCES IN BAR ELEMENTS (CBAR)`` block (shared by SOL 101 / 144).

    Two-line header and column order as NASTRAN-95 / MSC (DEF-M18, #21): plane
    moments at end A and end B, plane shears, axial force, torque. Values are
    +x-face internal resultants with ``M1 = +Mz``, ``M2 = −My`` (see
    :class:`BarForce`). The group labels on line 1 are centred over their two
    cells; every per-column label on line 2 is laid out on ``_hdr`` (DEF-M13).
    """
    lead = f"{'ELEMENT':>14}  "
    lines.append("                                  F O R C E S   I N   B A R   E L E M E N T S         ( C B A R )")
    lines.append("")
    lines.append(
        lead
        + f"{'BEND-MOMENT END-A':^{2 * _FIELD_W}}"
        + f"{'BEND-MOMENT END-B':^{2 * _FIELD_W}}"
        + f"{'- SHEAR -':^{2 * _FIELD_W}}"
        + f"{'AXIAL':>{_FIELD_W}}"
    )
    lines.append(_hdr(
        f"{'ID.':>14}  ",
        "PLANE 1", "PLANE 2", "PLANE 1", "PLANE 2", "PLANE 1", "PLANE 2",
        "FORCE", "TORQUE",
    ))
    for eid in sorted(bulk.cbars.keys()):
        if eid in bar_forces:
            bf = bar_forces[eid]
            lines.append(
                f"{eid:>14}"
                f"  {_fmt(bf.m1_a)}{_fmt(bf.m2_a)}{_fmt(bf.m1_b)}{_fmt(bf.m2_b)}"
                f"{_fmt(bf.v1)}{_fmt(bf.v2)}{_fmt(bf.axial)}{_fmt(bf.torque)}"
            )
    lines.append("")


def _rod_forces_block(
    lines: list[str], bulk: BulkData, rod_forces: dict[int, RodForce]
) -> None:
    """Append the NASTRAN ``FORCES IN ROD ELEMENTS`` blocks, CROD then CONROD (#38).

    Nothing is written for a deck without rods, so rodless listings are
    unchanged. One element per row on ``_hdr`` (DEF-M13); values are +x-face
    resultants, tension / right-hand torque positive (:class:`RodForce`).
    """
    for title, coll in (("( C R O D )", bulk.crods),
                        ("( C O N R O D )", bulk.conrods)):
        eids = [e for e in sorted(coll.keys()) if e in rod_forces]
        if not eids:
            continue
        lines.append(f"                                     F O R C E S   I N   R O D   E L E M E N T S      {title}")
        lines.append("")
        lines.append(_hdr(f"{'ELEMENT':>14}  ", "AXIAL"))
        lines.append(_hdr(f"{'ID.':>14}  ", "FORCE", "TORQUE"))
        for eid in eids:
            rf = rod_forces[eid]
            lines.append(f"{eid:>14}  {_fmt(rf.axial)}{_fmt(rf.torque)}")
        lines.append("")


def _rod_stresses_block(
    lines: list[str], bulk: BulkData, rod_stresses: dict[int, RodStress]
) -> None:
    """Append the NASTRAN ``STRESSES IN ROD ELEMENTS`` blocks, CROD then CONROD (#38).

    ``AXIAL STRESS = P/A`` and ``TORSIONAL STRESS = T·C/J``; the two ``SAFETY
    MARGIN`` columns are header-only blank (no allowables are parsed), as the
    CBAR ``M.S.`` columns are.
    """
    blank = " " * _FIELD_W
    for title, coll in (("( C R O D )", bulk.crods),
                        ("( C O N R O D )", bulk.conrods)):
        eids = [e for e in sorted(coll.keys()) if e in rod_stresses]
        if not eids:
            continue
        lines.append(f"                                   S T R E S S E S   I N   R O D   E L E M E N T S      {title}")
        lines.append("")
        lines.append(_hdr(f"{'ELEMENT':>14}  ", "AXIAL", "SAFETY", "TORSIONAL", "SAFETY"))
        lines.append(_hdr(f"{'ID.':>14}  ", "STRESS", "MARGIN", "STRESS", "MARGIN"))
        for eid in eids:
            rs = rod_stresses[eid]
            lines.append(f"{eid:>14}  {_fmt(rs.axial)}{blank}{_fmt(rs.torsional)}{blank}")
        lines.append("")


def _monitor_block(
    lines: list[str], monitor_loads: dict[str, MonitorLoad],
    title_suffix: str = "", contributions: bool = False,
) -> None:
    """Append a MONITOR POINT INTEGRATED LOADS block (MON4).

    One header row of metadata per monitor (LABEL, TYPE, AXES, CID, reference
    point) followed by the six integrated force/moment components in the
    monitor's cp frame.  Annotated *WHOLE-AIRPLANE* when a symmetry parity factor
    has been applied so downstream consumers do not double-count.

    ``title_suffix`` stamps a transient block with the sample it was taken at,
    and ``contributions`` prints the per-source rows under the total (#2) —
    named in full, as the section-cut SOURCE: line is, so the elastic
    d'Alembert term is visible in the f06 rather than silently inside the sum.
    The static block is unchanged (byte-identical) with both at their defaults.
    """
    lines.append("                          M O N I T O R   P O I N T   I N T E G R A T E D   L O A D S"
                 + title_suffix)
    lines.append("")
    for name in sorted(monitor_loads.keys()):
        ml = monitor_loads[name]
        tag = "   *WHOLE-AIRPLANE*" if ml.whole_airplane else ""
        lines.append(
            f"      MONITOR {name:<8}  LABEL: {ml.label:<24}  {ml.mtype}"
            f"   AXES = {ml.axes}   CID = {ml.cid}{tag}"
        )
        lines.append(
            f"        REF POINT (BASIC):  X ={_fmt(ml.ref[0])}  Y ={_fmt(ml.ref[1])}"
            f"  Z ={_fmt(ml.ref[2])}"
        )
        if not contributions:
            lines.append(_hdr(" " * 8, "FX", "FY", "FZ", "MX", "MY", "MZ"))
            lines.append("        " + "".join(_fmt(v) for v in ml.totals))
            lines.append("")
            continue
        rows: list[tuple[str, Optional[FloatArray]]]
        if ml.mtype == "MONPNT1":
            src = "AERO ONLY"
            rows = [("TOTAL", ml.totals)]
        else:
            src = "AERO + INERTIA + REACTION"
            rows = [("TOTAL", ml.totals), ("AERO", ml.aero),
                    ("INERTIA (RIGID)", ml.inertia)]
            if ml.elastic_inertia is not None:
                src += " + ELASTIC INERTIA"
                rows.append(("ELASTIC INERTIA", ml.elastic_inertia))
                if ml.damping is not None and np.any(ml.damping):
                    src += " + DAMPING"
                    rows.append(("DAMPING", ml.damping))
            # #6: the applied structural LOAD is its own column, printed only
            # when the subcase carries one so every other f06 is byte-identical.
            if getattr(ml, "applied", None) is not None:
                src += " + APPLIED"
                rows.append(("APPLIED", ml.applied))
            rows.append(("REACTION", ml.reaction))
        lines.append(f"        SOURCE: {src}")
        lines.append(_hdr(" " * 24, "FX", "FY", "FZ", "MX", "MY", "MZ"))
        for label, v6 in rows:
            vals = v6 if v6 is not None else np.zeros(6)
            lines.append(f"        {label:<16}" + "".join(_fmt(v) for v in vals))
        lines.append("")
    lines.append("")


def _monitor_envelope_block(
    lines: list[str], envelope: dict[str, "MonitorEnvelope"], crit_sample: int
) -> None:
    """Append a MONITOR POINT ENVELOPE block (#2).

    One row per monitor per cp-frame component: the max and min over the run's
    samples and the sample that drove each.  As for the section-cut envelope,
    the driving sample is generally NOT the critical sample, and the header
    says so.
    """
    lines.append("                          M O N I T O R   P O I N T   E N V E L O P E")
    lines.append("")
    lines.append(
        "      MAX/MIN OVER THE OUTPUT SAMPLES.  THE DRIVING SAMPLE IS PER "
        "MONITOR AND COMPONENT AND NEED NOT BE THE"
    )
    lines.append(
        f"      CRITICAL SAMPLE ({crit_sample}), WHICH IS SELECTED BY PEAK "
        f"|NET GRID FORCE| OVER THE WHOLE MODEL."
    )
    lines.append("")
    comp_names = ("FX", "FY", "FZ", "MX", "MY", "MZ")
    for name in sorted(envelope.keys()):
        env = envelope[name]
        tag = "   *WHOLE-AIRPLANE*" if env.whole_airplane else ""
        lines.append(
            f"      MONITOR {name:<8}  LABEL: {env.label:<24}  {env.mtype}"
            f"   AXES = {env.axes}   CID = {env.cid}   SAMPLES = {env.n_samples}{tag}"
        )
        lines.append(
            "           COMP            MAX     SAMPLE          T-MAX"
            "            MIN     SAMPLE          T-MIN         ABS-MAX"
        )
        for e in env.entries:
            lines.append(
                f"        {comp_names[e.comp]:>7}"
                + _fmt(e.max_value) + f"{e.max_sample:>11}" + _fmt(e.max_time)
                + _fmt(e.min_value) + f"{e.min_sample:>11}" + _fmt(e.min_time)
                + _fmt(e.absmax)
            )
        lines.append("")
    lines.append("")


def _section_cut_block(
    lines: list[str], section_loads: dict[str, SectionCutResult],
    title_suffix: str = "",
) -> None:
    """Append a SECTION CUT RUNNING LOADS block (MONSECT, Monitor Phase 2).

    One header per cut giving the collection, frame, station axis and side, then
    the labelled component legend — printed explicitly because only ``N`` and
    ``Mt`` are role names; the rest name the CID axis they act along or about,
    and a reader must not have to infer that.  One row per station follows.

    Never annotated *WHOLE-AIRPLANE*: a section cut is not parity-scaled.  A
    half model is flagged HALF-MODEL instead, meaning the table is the per-side
    load it physically is.

    ``title_suffix`` stamps the transient block with the sample it was taken at
    (Step 68), so a table lifted out of an f06 always says which instant it is.
    """
    lines.append("                          S E C T I O N   C U T   R U N N I N G   L O A D S"
                 + title_suffix)
    lines.append("")
    for name in sorted(section_loads.keys()):
        sc = section_loads[name]
        axis_tag = f"{'+XYZ'[sc.axis]}" if sc.axis in (1, 2, 3) else "?"
        tag = "   HALF-MODEL (LOADS PER SIDE)" if sc.half_model else ""
        lines.append(
            f"      MONSECT {name:<8}  LABEL: {sc.label:<24}  COMP {sc.comp}"
            f" ({sc.listtype})   CID = {sc.cid}   AXIS = {sc.axis} (+{axis_tag})"
            f"   SIDE = {sc.side}{tag}"
        )
        if sc.listtype == "AELIST":
            src = "AERO ONLY"
        else:
            src = "AERO + INERTIA + REACTION"
            # Step 68: name the transient columns when they exist, so a reader
            # never has to guess whether the elastic d'Alembert load is in the
            # sum.  An AELIST cut has no such columns by construction.
            if any(s.elastic_inertia is not None for s in sc.stations):
                src += " + ELASTIC INERTIA"
                if any(s.damping is not None and np.any(s.damping)
                       for s in sc.stations):
                    src += " + DAMPING"
            if any(getattr(s, "applied", None) is not None for s in sc.stations):
                src += " + APPLIED"        # (#6) the trim subcase's LOAD set
        lines.append(f"        SOURCE: {src}      COMPONENTS: {component_legend(sc.axis)}")
        if sc.normal is not None:
            lines.append(
                "        CUT NORMAL (BASIC): " +
                "".join(_fmt(v) for v in sc.normal)
            )
        names = component_names(sc.axis)
        lines.append(
            "         STATION          X-REF          Y-REF          Z-REF"
            + "".join(f"{n:>15}" for n in names)
        )
        for st in sc.stations:
            lines.append(
                "     " + _fmt(st.station)
                + "".join(_fmt(v) for v in st.ref)
                + "".join(_fmt(v) for v in labelled(st.totals, sc.comp_map))
            )
        lines.append("")
    lines.append("")


def _section_envelope_block(
    lines: list[str], envelope: dict[str, "SectionCutEnvelope"], crit_sample: int
) -> None:
    """Append a SECTION CUT ENVELOPE block (Step 68).

    One row per station per labelled component, giving the max and min over the
    run's samples and the sample that drove each.  The driving sample is printed
    because it is generally NOT the critical sample — the header says so
    explicitly rather than leaving a reader to assume the two columns agree.

    The full per-sample table is not written to the f06 (samples × stations ×
    cuts would swamp it); it goes to the maneuver section-loads CSV.
    """
    lines.append("                          S E C T I O N   C U T   E N V E L O P E")
    lines.append("")
    lines.append(
        "      MAX/MIN OVER THE OUTPUT SAMPLES.  THE DRIVING SAMPLE IS PER "
        "STATION AND COMPONENT AND NEED NOT BE THE"
    )
    lines.append(
        f"      CRITICAL SAMPLE ({crit_sample}), WHICH IS SELECTED BY PEAK "
        f"|NET GRID FORCE| OVER THE WHOLE MODEL."
    )
    lines.append("")
    for name in sorted(envelope.keys()):
        env = envelope[name]
        tag = "   HALF-MODEL (LOADS PER SIDE)" if env.half_model else ""
        lines.append(
            f"      MONSECT {name:<8}  LABEL: {env.label:<24}  COMP {env.comp}"
            f" ({env.listtype})   CID = {env.cid}   AXIS = {env.axis}"
            f"   SIDE = {env.side}   SAMPLES = {env.n_samples}{tag}"
        )
        lines.append(f"        COMPONENTS: {component_legend(env.axis)}")
        lines.append(
            "         STATION   COMP            MAX     SAMPLE          T-MAX"
            "            MIN     SAMPLE          T-MIN         ABS-MAX"
        )
        names = component_names(env.axis)
        for e in env.entries:
            lines.append(
                "     " + _fmt(e.station)
                + f"{names[e.comp]:>7}"
                + _fmt(e.max_value) + f"{e.max_sample:>11}" + _fmt(e.max_time)
                + _fmt(e.min_value) + f"{e.min_sample:>11}" + _fmt(e.min_time)
                + _fmt(e.absmax)
            )
        lines.append("")
    lines.append("")


def _bar_stresses_block(
    lines: list[str], bulk: BulkData, bar_stresses: dict[int, BarStress]
) -> None:
    """Append the NASTRAN ``STRESSES IN BAR ELEMENTS (CBAR)`` block (shared by SOL 101 / 144).

    Two rows per element as NASTRAN-95 / MSC (DEF-M18, #21): row 1 carries the
    end-A bending stresses ``SA1–SA4`` at C, D, E, F, the axial stress and
    ``SA-MAX/SA-MIN``; row 2 the end-B values. All four points print, a point
    left at (0, 0) as ``0.0`` bending. The ``M.S.-T``/``M.S.-C`` columns are
    reserved and left blank (no allowables are parsed).
    """
    lines.append("                                 S T R E S S E S   I N   B A R   E L E M E N T S        ( C B A R )")
    lines.append("")
    lines.append(_hdr(f"{'ELEMENT':>14}  ", "SA1", "SA2", "SA3", "SA4",
                      "AXIAL", "SA-MAX", "SA-MIN") + "    M.S.-T")
    lines.append(_hdr(f"{'ID.':>14}  ", "SB1", "SB2", "SB3", "SB4",
                      "STRESS", "SB-MAX", "SB-MIN") + "    M.S.-C")
    blank = " " * _FIELD_W
    for eid in sorted(bulk.cbars.keys()):
        if eid not in bar_stresses:
            continue
        bs = bar_stresses[eid]
        lines.append(
            f"{eid:>14}  {_fmt(bs.sa1)}{_fmt(bs.sa2)}{_fmt(bs.sa3)}{_fmt(bs.sa4)}"
            f"{_fmt(bs.axial)}{_fmt(bs.sa_max)}{_fmt(bs.sa_min)}"
        )
        lines.append(
            f"{'':>14}  {_fmt(bs.sb1)}{_fmt(bs.sb2)}{_fmt(bs.sb3)}{_fmt(bs.sb4)}"
            f"{blank}{_fmt(bs.sb_max)}{_fmt(bs.sb_min)}"
        )
    lines.append("")



def _headings(case_control: CaseControl, subcase_id: int, default: str) -> tuple[str, list[str]]:
    """The subcase's page title and its SUBTITLE / LABEL lines (#90).

    TITLE and SUBTITLE under a SUBCASE are that subcase's; above every SUBCASE they apply
    to each subcase that gives none (QRG 2024.1 PDF p.679, p.658).  A LABEL above every
    SUBCASE labels only output that is not subcase-dependent (p.471), so a subcase prints
    its own LABEL only.  An absent subtitle or label prints no line, as before.
    """
    sc = next((c for c in getattr(case_control, "subcases", []) if c.subcase_id == subcase_id),
              None)
    title = (getattr(sc, "title", "") or getattr(case_control, "title", "") or default)
    subtitle = getattr(sc, "subtitle", "") or getattr(case_control, "subtitle", "")
    label = getattr(sc, "label", "")
    return title, [t for t in (subtitle, label) if t]


def mass_case_heading(case_control: CaseControl, bulk: BulkData, subcase_id: int) -> list[str]:
    """The mass case of a subcase, for the head of its f06 block: [] at the base mass.

    The mass and C.G. are those of the case (``gpwg.compute_gpwg``), so a reader sees
    which mass the modes, the gravity load or the response are of (#157)."""
    sc = next((c for c in getattr(case_control, "subcases", []) if c.subcase_id == subcase_id),
              None)
    sid = getattr(sc, "massset_sid", None)
    if sid is None:
        return []
    from sbeam.gpwg import compute_gpwg
    from sbeam.model.mass_overlay import resolve_mass_case
    g = compute_gpwg(bulk, sid)
    return [f"{getattr(sc, 'mass_card', 'MASSCASE')} = {sid}     LABEL = "
            f"{resolve_mass_case(bulk, sid).label}     MASS = {_fmt(g.total_mass).strip()}",
            f"CG = ({_fmt(g.cg_x).strip()}, {_fmt(g.cg_y).strip()}, {_fmt(g.cg_z).strip()})"]


def _trim_units(label: str) -> str:
    """The units column of MSC's trim table (AAUG 2023.1 PDF p.235).

    MSC prints URDD in g ("LOAD FACTOR", "RAD/S/S PER G") because its decks set AUNITS;
    sbeam refuses AUNITS (charter §7), so URDD values are in the deck's own units and are
    labelled so (sbeam's wording).
    """
    if label in ("ROLL", "PITCH", "YAW"):
        return "NONDIMEN. RATE"
    if label in ("URDD1", "URDD2", "URDD3"):
        return "LENGTH/TIME**2"
    if label in ("URDD4", "URDD5", "URDD6"):
        return "RADIANS/TIME**2"
    return "RADIANS"                        # ANGLEA, SIDES and every control surface

def _build_f06_sol101_text(
    case_control: CaseControl,
    bulk: BulkData,
    result: Sol101Result,
    subcase_id: int = 1,
) -> str:
    """Return a complete SOL 101 .f06 block as a string."""
    result = quiet(result)                 # round-off residuals are written as zero (#126)
    grid_index = build_grid_index(bulk)
    gids_sorted = sorted(bulk.grids.keys())

    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    title, heading_lines = _headings(case_control, subcase_id, "sbeam SOL 101")

    lines = []

    # ---- Header ----
    lines.append(f"1                                                                           {'sbeam':>20}")
    lines.append("                                          SOL 101 STATIC ANALYSIS")
    lines.append(f"                                          {title}")
    lines += [f"                                          {h}" for h in heading_lines]
    lines += [f"                                          {h}"
              for h in mass_case_heading(case_control, bulk, subcase_id)]
    lines.append(f"                                          DATE: {now}")
    lines.append("")

    lines.append(f"                           SUBCASE {subcase_id}")
    lines.append("")

    # ---- GRAV applied loads echo (when oload requested and GRAV present) ----
    _subcase_obj = None
    if hasattr(case_control, "subcases"):
        for sc in case_control.subcases:
            if sc.subcase_id == subcase_id:
                _subcase_obj = sc
                break
    if _subcase_obj is not None and _subcase_obj.oload and _subcase_obj.load_sid is not None:
        grav_loads = _collect_grav_loads(bulk, _subcase_obj.load_sid)
        if grav_loads:
            lines.append("                               A P P L I E D   G R A V I T Y   L O A D S")
            lines.append("")
            lines.append("      SID        CID              G              N1             N2             N3")
            for grav in grav_loads:
                lines.append(
                    f"{grav.sid:>10}{grav.cid:>10}"
                    f"  {_fmt(grav.g)}{_fmt(grav.n1)}{_fmt(grav.n2)}{_fmt(grav.n3)}"
                )
            lines.append("")

    # ---- DISPLACEMENT section ----
    _displacement_block(lines, result.displacements, bulk, grid_index, gids_sorted)

    # ---- SPCFORCE section ----
    lines.append("                                    F O R C E S   O F   S I N G L E - P O I N T   C O N S T R A I N T")
    lines.append("")
    lines.append(_DISP_HDR)

    for gid in gids_sorted:
        if gid in result.reactions:
            # Reactions are recovered in basic CID 0 (that is the frame the SPC
            # itself acts in) but are reported, like the displacements above, in
            # the grid's CD output frame — NASTRAN's "global" system (Q1).
            rf, rm = _transform_to_cd(result.reactions[gid][:3],
                                      result.reactions[gid][3:], gid, bulk)
            lines.append(
                f"{gid:>14}     G  {_fmt(rf[0])}{_fmt(rf[1])}{_fmt(rf[2])}{_fmt(rm[0])}{_fmt(rm[1])}{_fmt(rm[2])}"
            )

    lines.append("")

    # ---- BAR FORCES section ----
    _bar_forces_block(lines, bulk, result.bar_forces)

    # ---- BAR STRESSES section ----
    _bar_stresses_block(lines, bulk, result.bar_stresses)

    # ---- ROD FORCES / STRESSES (CROD, CONROD; only when the deck has rods) ----
    _rod_forces_block(lines, bulk, result.rod_forces)
    _rod_stresses_block(lines, bulk, result.rod_stresses)

    # ---- CBUSH FORCES section ----
    if result.cbush_forces:
        lines.append("                                F O R C E S   I N   C B U S H   E L E M E N T S        ( C B U S H )")
        lines.append("")
        lines.append(_hdr(
            f"{'ELEMENT ID.':>14}  ", "F1", "F2", "F3", "M1", "M2", "M3"
        ))
        for eid in sorted(bulk.cbushs.keys()):
            if eid in result.cbush_forces:
                f = result.cbush_forces[eid]
                lines.append(
                    f"{eid:>14}"
                    f"  {_fmt(f[0])}{_fmt(f[1])}{_fmt(f[2])}{_fmt(f[3])}{_fmt(f[4])}{_fmt(f[5])}"
                )
        lines.append("")

    lines.append("                                       * * * END OF JOB * * *")
    lines.append("")

    return "\n".join(lines) + "\n"


# SOL 103 eigenvalue-table prefix: f"{mode:>10}{order:>12}" — 22 characters.
_EIG_LEAD_1 = f"{'MODE':>10}{'EXTRACTION':>12}"
_EIG_LEAD_2 = f"{'NO.':>10}{'ORDER':>12}"


def _generalized_stiffness(result: Sol103Result) -> FloatArray:
    """φᵢᵀ K φᵢ per mode, from the retained a-set matrices (equal to λᵢ·mᵢ to round-off)."""
    if result.phi_free is not None and result.K_free is not None:
        phi = np.asarray(result.phi_free)
        return np.einsum("ij,ij->j", phi, np.asarray(result.K_free @ phi))
    return np.asarray(result.eigenvalues) * np.asarray(result.generalized_masses)


def _gaf_block_lines(gaf: GafSet) -> list[str]:
    """The QHHL blocks written with MODEXP, and the corrections applied at each Mach (#12)."""
    lines = ["                 G E N E R A L I Z E D   A E R O D Y N A M I C   F O R C E S"
             "   ( Q H H L )",
             "",
             f"      REFC = {_fmt(gaf.refc).strip()}     B = REFC/2 = {_fmt(gaf.b).strip()}"
             "     RF = K/B",
             "",
             _hdr("     BLOCK", "MACH", "K", "RF")]
    for j, blk in enumerate(gaf.blocks, start=1):
        lines.append(f"{j:>10}{_fmt(blk.mach)}{_fmt(blk.k)}{_fmt(blk.k / gaf.b)}")
    lines.append("")
    lines.append("      CORRECTIONS APPLIED AT EACH MACH")
    for mach, cards in gaf.corrections.items():
        for text in cards or ["NONE"]:
            lines.append(f"      MACH {_fmt(mach).strip()}: {text}")
    lines.append("")
    return lines


def _rfa_lines(rfa: RfaSet) -> list[str]:
    """The Roger fit written with MODEXP: roots, gust zones and fit errors (#147)."""
    lines = ["                 R A T I O N A L   F U N C T I O N   F I T   ( R F A F I T )",
             "",
             "      Q(P) = A0 + A1*P + A2*P**2 + SUM EN*P/(P + BETAN)     P = S*B/V     "
             f"B = {_fmt(rfa.b).strip()}",
             "      A0 = Q(0) EXACTLY.  DAMPING SLOPE AT K = 0 "
             + ("MATCHED" if rfa.slope else "NOT MATCHED (SLOPE = NO)"),
             ""]
    for fit in rfa.fits:
        lines.append(f"      MACH {_fmt(fit.mach).strip()}     {len(fit.ks) - 1} REDUCED "
                     f"FREQUENCIES TO K = {_fmt(max(fit.ks)).strip()}")
        lines.append(_hdr("      ROOT", "BETA"))
        for j, beta in enumerate(fit.roots, start=1):
            lines.append(f"{j:>10}{_fmt(float(beta))}")
        lines.append(_hdr(" GUST ROOT", "BETA"))
        for j, beta in enumerate(fit.gust_roots, start=1):
            lines.append(f"{j:>10}{_fmt(float(beta))}")
        lines.append(_hdr("      ZONE", "CAERO1", "X-REF"))
        for j, (eid, x) in enumerate(zip(fit.zone_ids, fit.zone_x_ref), start=1):
            lines.append(f"{j:>10}{eid:>{_FIELD_W}}{_fmt(x)}")
        lines.append(_hdr("    MATRIX", "FIT ERROR", "SLOPE ERROR"))
        for name, term in (("Q_HH", fit.hh), ("Q_HG", fit.hg), ("Q_LH", fit.lh),
                           ("Q_LG", fit.lg)):
            if term is not None:
                slope = _fmt(term.slope_error) if name in ("Q_HH", "Q_LH") else ""
                lines.append(f"{name:>10}{_fmt(term.fit_error)}{slope}")
        if rfa.channels and fit.lh is not None and fit.lh.row_error is not None:
            # the error of each load against its own largest value (#151)
            lg_rows = (fit.lg.row_error if fit.lg is not None
                       and fit.lg.row_error is not None else None)
            lines.append(f"{'      LOAD':<34}{'FIT ERROR Q_LH':>16}{'FIT ERROR Q_LG':>16}")
            for j, ch in enumerate(rfa.channels):
                e_h = float(fit.lh.row_error[j])
                e_g = float(lg_rows[j]) if lg_rows is not None else 0.0
                if e_h == 0.0 and e_g == 0.0:
                    continue                  # a component the air does not load
                flag = "   ABOVE 2 %: RAISE NLAG OR NGUST" if max(e_h, e_g) > 0.02 else ""
                lines.append(f"      {ch.tag:<28}{_fmt(e_h):>16}{_fmt(e_g):>16}{flag}")
        lines.append("")
    if rfa.channels:
        lines.append(f"      MONITOR-LOAD ROWS: {len(rfa.channels)} (ORDER IN THE RFA CSV FILE)")
        lines.append("")
    return lines


def _build_f06_sol103_text(
    case_control: CaseControl,
    bulk: BulkData,
    result: Sol103Result,
    subcase_id: int = 1,
) -> str:
    """Return a complete SOL 103 .f06 block as a string."""
    result = quiet(result)                 # round-off residuals are written as zero (#126)
    grid_index = build_grid_index(bulk)
    gids_sorted = sorted(bulk.grids.keys())

    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    title, heading_lines = _headings(case_control, subcase_id, "sbeam SOL 103")

    lines = []

    # Header
    lines.append(f"1                                                                           {'sbeam':>20}")
    lines.append("                                          SOL 103 NORMAL MODES")
    lines.append(f"                                          {title}")
    lines += [f"                                          {h}" for h in heading_lines]
    lines += [f"                                          {h}"
              for h in mass_case_heading(case_control, bulk, subcase_id)]
    lines.append(f"                                          DATE: {now}")
    lines.append("")
    lines.append(f"                           SUBCASE {subcase_id}")
    lines.append("")

    # Real Eigenvalue Table — MSC's columns (AAUG 2023.1 PDF p.437; #90).  EXTRACTION ORDER
    # equals the mode number: sbeam's eigensolvers return the modes in ascending order.
    gen_k = _generalized_stiffness(result)
    lines.append("                                          R E A L   E I G E N V A L U E S")
    lines.append("")
    lines.append(_hdr(_EIG_LEAD_1, "EIGENVALUE", "RADIANS", "CYCLES", "GENERALIZED", "GENERALIZED"))
    lines.append(_hdr(_EIG_LEAD_2, "", "", "", "MASS", "STIFFNESS"))

    for i, (freq, lam, gm, gk) in enumerate(
        zip(result.frequencies_hz, result.eigenvalues, result.generalized_masses, gen_k), start=1
    ):
        omega = 2.0 * math.pi * freq
        lines.append(
            f"{i:>10}{i:>12}{_fmt(lam)}{_fmt(omega)}{_fmt(freq)}{_fmt(gm)}{_fmt(gk)}"
        )

    lines.append("")

    # Mode shape tables — MSC's two-line heading (AAUG 2023.1 PDF p.437)
    for mode_idx in range(result.mode_shapes.shape[1]):
        lines.append(f"      EIGENVALUE = {_fmt(result.eigenvalues[mode_idx]).strip()}")
        lines.append(
            f"          CYCLES = {_fmt(result.frequencies_hz[mode_idx]).strip()}"
            f"         R E A L   E I G E N V E C T O R   N O .   {mode_idx + 1:>8}"
        )
        lines.append("")
        lines.append(_DISP_HDR)
        phi = result.mode_shapes[:, mode_idx]
        for gid in gids_sorted:
            i = grid_index[gid]
            base = 6 * i
            t = phi[base:base+3]
            r = phi[base+3:base+6]
            t, r = _transform_to_cd(t, r, gid, bulk)
            lines.append(
                f"{gid:>14}     G  "
                f"{_fmt(t[0])}{_fmt(t[1])}{_fmt(t[2])}"
                f"{_fmt(r[0])}{_fmt(r[1])}{_fmt(r[2])}"
            )
        lines.append("")

    if result.gaf is not None:
        lines += _gaf_block_lines(result.gaf)
    if result.rfa is not None:
        lines += _rfa_lines(result.rfa)

    lines.append("                                       * * * END OF JOB * * *")
    lines.append("")

    return "\n".join(lines) + "\n"


def _build_f06_sol144_text(
    case_control: CaseControl,
    bulk: BulkData,
    result: Sol144TrimResult,
    subcase_id: int = 1,
) -> str:
    """Return a complete SOL 144 static aeroelastic trim .f06 block as a string.

    Blocks: TRIM VARIABLES, STABILITY DERIVATIVES (rigid + elastic-restrained),
    AERODYNAMIC TOTALS (CL/CMY), AERODYNAMIC DIVERGENCE, the shared DISPLACEMENT
    / BAR FORCE / BAR STRESS blocks, and — when the subcase requests AEROF/APRES —
    an AERODYNAMIC BOX PRESSURES AND FORCES block.
    """
    result = quiet(result)                 # round-off residuals are written as zero (#126)
    grid_index = build_grid_index(bulk)
    gids_sorted = sorted(bulk.grids.keys())

    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    title, heading_lines = _headings(case_control, subcase_id, "sbeam SOL 144")

    # Locate the matching subcase to read AEROF/APRES output requests.
    subcase_obj = None
    if hasattr(case_control, "subcases"):
        for sc in case_control.subcases:
            if sc.subcase_id == subcase_id:
                subcase_obj = sc
                break
    want_aero = bool(subcase_obj and (subcase_obj.aerof or subcase_obj.apres))

    # Prescribed vs free labels (prescribed values are fixed on the TRIM card).
    prescribed = set()
    trim_card = bulk.trims.get(result.trim_sid)
    if trim_card is not None:
        prescribed = {k.upper() for k in trim_card.vars.keys()}
    # A GUSTLF subcase prescribes URDD3 from the gust card rather than the TRIM
    # (issue #1), so the card alone under-reports what was held fixed — without
    # this the listing calls the gust load factor a solved unknown.
    if result.gust_echo:
        prescribed.add("URDD3")

    lines = []

    # ---- Header ----
    lines.append(f"1                                                                           {'sbeam':>20}")
    lines.append("                                  SOL 144 STATIC AEROELASTIC RESPONSE")
    lines.append(f"                                          {title}")
    lines += [f"                                          {h}" for h in heading_lines]
    lines.append(f"                                          DATE: {now}")
    lines.append("")
    lines.append(
        f"                           SUBCASE {subcase_id}     TRIM = {result.trim_sid}"
        f"     MACH = {result.mach:.4f}     Q = {_fmt(result.q).strip()}"
    )
    # Mass case (Step 60) — emitted only when a MASSCASE is selected, so baseline
    # decks produce byte-identical f06 output to pre-Step-60 runs.
    if result.massset_sid is not None:
        cg = result.massset_cg or (0.0, 0.0, 0.0)
        lines.append(
            f"                           MASSCASE = {result.massset_sid}"
            f"     LABEL = {result.massset_label}"
            f"     MASS = {_fmt(result.massset_mass).strip()}"
        )
        lines.append(
            "                           CG = "
            f"({_fmt(cg[0]).strip()}, {_fmt(cg[1]).strip()}, {_fmt(cg[2]).strip()})"
        )
    lines.append("")

    # ---- GUST LOAD CONDITION (GUSTLF, issue #1) ----
    # Emitted only when the subcase names a GUSTLF, so every other deck's f06 is
    # byte-identical.  Placed before TRIM VARIABLES so the reader meets the gust
    # condition first and the URDD3 it produced second.  Prose-formatted
    # `LABEL = value` lines, not columns over data: the DEF-M13 alignment gate
    # therefore does not apply and needs no new _NUMERIC_LABELS entry.
    if result.gust_echo:
        gust = result.gust_echo

        def _rec(key: str) -> str:
            """Recorded provenance, or the explicit absence of it."""
            value = float(gust[key])
            return _fmt(value).strip() if value else "NOT RECORDED"

        lines.append(
            "                        G U S T   L O A D   C O N D I T I O N   "
            "(GUSTLF, FAR/CS 23.341)"
        )
        lines.append("")
        lines.append(
            f"      GUSTLF = {gust['sid']}     TRIM = {gust['trimid']}"
            f"     SENSE = {gust['sense']}"
        )
        alt = gust["alt"]
        alt_str = "NOT RECORDED" if alt is None else _fmt(float(alt)).strip()
        lines.append(
            f"      U-DE = {_rec('ude')}     V-EAS = {_rec('veas')}"
            f"     ALTITUDE = {alt_str}"
        )
        lines.append(
            f"      MASS RATIO MU = {_rec('mu')}     K-G = {_rec('kg')}"
            f"     A = {_rec('a')} ({gust['asrc']})"
        )
        lines.append(
            f"      LOAD FACTOR N = {_fmt(float(gust['n'])).strip()}"
            f"     DELTA-N (N-1) = {_fmt(float(gust['n']) - 1.0).strip()}"
            f"     URDD3 = {_fmt(float(gust['urdd3'])).strip()}"
        )
        lines.append("")
        lines.append(
            "      RECORDED PROVENANCE ONLY — N AND G ENTER THE SOLUTION; "
            "SBEAM DOES NOT COMPUTE THE GUST."
        )
        lines.append("")

    # ---- TRIM VARIABLES — MSC's AEROELASTIC TRIM VARIABLES table (AAUG 2023.1 PDF p.235;
    # #90): card ID, TYPE RIGID BODY / CONTROL SURFACE, TRIM STATUS FIXED / FREE, units.
    # The INTERCEPT row is MSC's unit multiplier of the baseline (W2GJ) loading.
    lines.append("                                          T R I M   V A R I A B L E S")
    lines.append("")
    lines.append(f"      TRIM SOLUTION: {result.trim_mode.upper()}")
    lines.append("")
    lines.append(f"{'ID':>10}   {'LABEL':<12}{'TYPE':<18}{'TRIM STATUS':<14}{'VALUE OF UX':>{_FIELD_W}}")
    lines.append(f"{'':>10}   {'INTERCEPT':<12}{'RIGID BODY':<18}{'FIXED':<14}{_fmt(1.0)}")
    card_ids = {a.label: (a.id, "RIGID BODY") for a in bulk.aestats.values()}
    card_ids.update({a.label: (a.id, "CONTROL SURFACE") for a in bulk.aesurfs.values()})
    for label in sorted(result.trim_vars, key=lambda lb: (card_ids.get(lb, (0, ""))[0], lb)):
        cid, kind = card_ids.get(label, (0, "RIGID BODY"))
        status = "FIXED" if label.upper() in prescribed else "FREE"
        lines.append(f"{cid:>10}   {label:<12}{kind:<18}{status:<14}"
                     f"{_fmt(result.trim_vars[label])}   {_trim_units(label)}")
    lines.append("")
    # Step 67a — the yaw-rate wing term is scaled by the trim loading, so the
    # trim is a fixed point rather than a single linear solve.  Echoed only when
    # the term is active, so every other deck's f06 is unchanged.
    if result.yaw_rate_iters:
        lines.append(
            f"      YAW-RATE WING TERM ACTIVE (LOADING-SCALED): "
            f"{result.yaw_rate_iters} LOADING ITERATION(S)"
        )
        lines.append("")

    # ---- INJECTED OPERATING POINT (CPINJ, Step 54) ----
    if result.chordcp_echo:
        echo = result.chordcp_echo
        a_rad = echo['alpha_ref']
        lines.append("                          I N J E C T E D   O P E R A T I N G   P O I N T   (CPINJ)")
        lines.append("")
        mach_str = (", ".join(f"{m:.4f}" for m in echo['data_machs'])
                    if echo['data_machs'] else "NOT STATED")
        lines.append(
            f"      ALPHREF = {a_rad:.6f} RAD ({math.degrees(a_rad):.4f} DEG)"
            f"     DATA MACH = {mach_str}"
        )
        lines.append("")
        lines.append("      CAERO1          FZ/Q INJECTED    MY/Q INJECTED   FZ/Q VLM FLAT-PLATE")
        tot_fz = tot_my = tot_vlm = 0.0
        for eid in sorted(echo['surfaces']):
            s = echo['surfaces'][eid]
            tot_fz  += s['FZ_Q']
            tot_my  += s['MY_Q']
            tot_vlm += s['FZ_Q_VLM']
            lines.append(
                f"      {eid:<12}  {_fmt(s['FZ_Q'])}  {_fmt(s['MY_Q'])}  {_fmt(s['FZ_Q_VLM'])}"
            )
        lines.append(
            f"      {'TOTAL':<12}  {_fmt(tot_fz)}  {_fmt(tot_my)}  {_fmt(tot_vlm)}"
        )
        lines.append("")

    # ---- INJECTED BODY / UN-SPLINED BOX LOADS (Step 64) ----
    # Boxes with no structural coupling (LOADINJ body panels, un-splined boxes)
    # deliver their force to the structure as a rigid load at a master grid.
    # Emitted only when such boxes exist, so other decks are unaffected.
    if result.load_injection_echo:
        lines.append("                    I N J E C T E D   A E R O   L O A D S   (LOADINJ / UN-SPLINED)")
        lines.append("")
        lines.append(_hdr(
            f"      {'SOURCE':<14}  {'MASTER GRID':>11}  {'BOXES':>6}  ",
            "FX", "FY", "FZ", "MX", "MY", "MZ",
        ))
        for inj in result.load_injection_echo:
            f = inj['force']
            m = inj['moment']
            lines.append(
                f"      {inj['source']:<14}  {inj['master_grid']:>11}  {inj['n_boxes']:>6}  "
                f"{_fmt(f[0])}{_fmt(f[1])}{_fmt(f[2])}"
                f"{_fmt(m[0])}{_fmt(m[1])}{_fmt(m[2])}"
            )
        lines.append("")
        lines.append("      (RESULTANTS ABOUT THE MOMENT REFERENCE; INCLUDED IN THE TRIM BALANCE AND THE LOAD EXPORT)")
        lines.append("")

    # ---- STABILITY & CONTROL DERIVATIVES (rigid + restrained + unrestrained) ----
    unrest = result.unrestrained_derivs or {}
    lines.append("                              S T A B I L I T Y   D E R I V A T I V E S")
    lines.append("")
    _coefficient_frame_block(lines, bulk)
    # MSC's layout (AAUG 2023.1 PDF p.233; #90): six coefficients per trim variable in
    # one table.  sbeam's RIGID column is MSC's RIGID UNSPLINED (box forces of the
    # variable's normalwash); sbeam has no RIGID SPLINED column.  URDD columns have no
    # unrestrained entry (they are the mean-axis accelerations): N/A.  CX/CY/CZ and CMY
    # are /(Q·SREF) and /(Q·SREF·CREF); CMX and CMZ /(Q·SREF·BREF).
    lines.append(f"      {'TRIM VARIABLE':<16}{'COEFFICIENT':<13}{'RIGID':>{_FIELD_W}}"
                 f"{'ELASTIC':>{_FIELD_W}}{'ELASTIC':>{_FIELD_W}}")
    lines.append(f"      {'':<29}{'':>{_FIELD_W}}{'RESTRAINED':>{_FIELD_W}}"
                 f"{'UNRESTRAINED':>{_FIELD_W}}")
    for label in sorted(result.trim_vars.keys()):
        rg = result.rigid_derivs.get(label, {})
        el = result.restrained_derivs.get(label, {})
        un = unrest.get(label)
        for k, coeff in enumerate(("CX", "CY", "CZ", "CMX", "CMY", "CMZ")):
            un_v = _fmt(un.get(coeff, 0.0)) if un else "          N/A"
            lines.append(f"      {label if k == 0 else '':<16}{coeff:<13}"
                         f"{_fmt(rg.get(coeff, 0.0))}{_fmt(el.get(coeff, 0.0))}{un_v}")
    lines.append("")
    if result.unrestrained_intercepts:
        ic = result.unrestrained_intercepts
        lines.append(
            f"      UNRESTRAINED INTERCEPTS (W2GJ BASELINE):   "
            f"CZ0 ={_fmt(ic.get('CZ0', 0.0))}    CMY0 ={_fmt(ic.get('CMY0', 0.0))}"
        )
        lines.append("")

    # ---- HINGE-MOMENT DERIVATIVES (about each AESURF hinge axis, CID1 + CID2 halves) ----
    # Two columns, as MSC prints them (AAUG 2023.1 PDF p.234): RIGID is the box force of
    # the variable's normalwash alone; ELASTIC RESTRAINED adds the structure's response
    # with the SUPORT DOFs held.  The trimmed hinge moment is a separate block (p.235):
    # until #82 it sat under the rigid derivatives as "TOTAL (TRIM)".
    if result.hinge_moments:
        restrained = result.hinge_moments_restrained or {}
        lines.append("                          H I N G E   M O M E N T   D E R I V A T I V E S")
        lines.append("")
        lines.append("      (d(HM)/d(VAR) about each control's hinge axis, CID1 and CID2 halves summed, at the trim dynamic")
        lines.append("       pressure: dimensional, Q x the MSC coefficient for CREFC = CREFS = 1; URDD rows per unit RCSID label)")
        lines.append("")
        for surf in sorted(result.hinge_moments):
            entry = result.hinge_moments[surf]
            lines.append(f"      SURFACE: {surf}")
            lines.append(_hdr(f"{'        TRIM VARIABLE':<22}", "RIGID", "RESTRAINED"))
            for label in sorted(k for k in entry if k != "total"):
                el = restrained.get(surf, {}).get(label)
                el_str = _fmt(result.q * el) if el is not None else f"{'N/A':>{_FIELD_W}}"
                lines.append(f"        {label:<14}{_fmt(result.q * entry[label])}{el_str}")
            lines.append("")

        lines.append("            C O N T R O L   S U R F A C E   P O S I T I O N   A N D   H I N G E   M O M E N T")
        lines.append("")
        lines.append("      (trimmed: the hinge moment of the elastic trim loads, all trim variables at their trim values)")
        lines.append("")
        lines.append(_hdr(f"{'      SURFACE':<22}", "POSITION", "HINGE MOMENT"))
        for surf in sorted(result.hinge_moments):
            position = result.trim_vars.get(surf, 0.0)
            lines.append(f"      {surf:<16}{_fmt(position)}"
                         f"{_fmt(result.q * result.hinge_moments[surf]['total'])}")
        lines.append("")

    # ---- AERODYNAMIC TOTALS ----
    lines.append("                                     A E R O D Y N A M I C   T O T A L S")
    lines.append("")
    # CZ is the body-axis vertical-force coefficient (balances weight at trim);
    # CL is the genuine wind-axis lift (⊥ to U∞) = CZ·cosα − CX·sinα at trim α.
    lines.append(
        f"      TOTAL CZ (BODY) = {_fmt(result.total_cl)}        "
        f"TOTAL CL (WIND) = {_fmt(result.total_cl_wind)}"
    )
    lines.append(
        f"      TOTAL CX (BODY) = {_fmt(result.total_cx)}        "
        f"TOTAL CY (BODY) = {_fmt(getattr(result, 'total_cy', 0.0))}"
    )
    lines.append(
        f"      TOTAL CMX (ROLL) = {_fmt(getattr(result, 'total_cmx', 0.0))}       "
        f"TOTAL CMY = {_fmt(result.total_cm)}       "
        f"TOTAL CMZ (YAW) = {_fmt(getattr(result, 'total_cmz', 0.0))}"
    )
    lines.append("")

    # ---- APPLIED STRUCTURAL LOAD (#6) — only when the subcase selects a LOAD ----
    applied = getattr(result, "applied_loads", None)
    if applied is not None:
        _applied_load_block(lines, bulk, result, applied, grid_index)

    # ---- AERODYNAMIC DIVERGENCE ----
    lines.append("                                  A E R O D Y N A M I C   D I V E R G E N C E")
    lines.append("")
    if result.q_div is None:
        lines.append("      NO DIVERGENCE FOUND (Q-DIV -> INFINITY)")
    else:
        ratio = result.q / result.q_div if result.q_div else 0.0
        lines.append(
            f"      CRITICAL DIVERGENCE DYNAMIC PRESSURE  Q-DIV = {_fmt(result.q_div)}"
            f"        Q / Q-DIV = {_fmt(ratio)}"
        )
    lines.append("")

    # ---- MONITOR POINT INTEGRATED LOADS (MON4) ----
    if result.monitor_loads:
        _monitor_block(lines, result.monitor_loads, contributions=True)   # #90: as transients

    # ---- SECTION CUT RUNNING LOADS (MONSECT, Monitor Phase 2) ----
    if result.section_loads:
        _section_cut_block(lines, result.section_loads)

    # ---- Shared structural-response blocks ----
    _displacement_block(lines, result.displacements, bulk, grid_index, gids_sorted)
    _bar_forces_block(lines, bulk, result.bar_forces)
    _bar_stresses_block(lines, bulk, result.bar_stresses)
    _rod_forces_block(lines, bulk, result.rod_forces)
    _rod_stresses_block(lines, bulk, result.rod_stresses)

    # ---- AERODYNAMIC BOX PRESSURES AND FORCES (AEROF / APRES) ----
    # BOX ID is the NASTRAN box ID (CAERO1 EID + position), as MSC lists the box forces
    # ("GRID ID" 1000, 1001 ...; AAUG 2023.1 PDF p.237).  Until #82 it was a running
    # index 1..N, so sbeam's row 9 was MSC's box 1100.  (MSC's pressure table, p.236,
    # does use a running index: its row n is the n-th row here.)
    if want_aero and result.box_forces is not None and result.box_cp is not None:
        lines.append("                      A E R O D Y N A M I C   B O X   P R E S S U R E S   A N D   F O R C E S")
        lines.append("")
        lines.append(
            _hdr(f"{'BOX ID':>12}  ", "DELTA-CP") + "  "
            + _hdr("", "FX", "FY", "FZ")
        )
        for k in range(len(result.box_forces)):
            # ΔCp along MSC's element normal, as MSC prints it (#84)
            cp = result.box_cp[k] * (result.box_msc_sign[k] if result.box_msc_sign else 1.0)
            fx, fy, fz = result.box_forces[k]
            box_id = result.box_ids[k] if result.box_ids else k + 1
            lines.append(
                f"{box_id:>12}  {_fmt(cp)}  {_fmt(fx)}{_fmt(fy)}{_fmt(fz)}"
            )
        lines.append("")

    lines.append("                                       * * * END OF JOB * * *")
    lines.append("")

    return "\n".join(lines) + "\n"


def write_f06_sol101(
    filepath: str,
    case_control: CaseControl,
    bulk: BulkData,
    result: Sol101Result,
    subcase_id: int = 1,
) -> None:
    """Write NASTRAN-style .f06 file for SOL 101 results."""
    with open(filepath, "w") as fh:
        fh.write(_build_f06_sol101_text(case_control, bulk, result, subcase_id))


def write_f06_sol103(
    filepath: str,
    case_control: CaseControl,
    bulk: BulkData,
    result: Sol103Result,
    subcase_id: int = 1,
) -> None:
    """Write NASTRAN-style .f06 file for SOL 103 normal modes results."""
    with open(filepath, "w") as fh:
        fh.write(_build_f06_sol103_text(case_control, bulk, result, subcase_id))


def write_f06_sol144(
    filepath: str,
    case_control: CaseControl,
    bulk: BulkData,
    result: Sol144TrimResult,
    subcase_id: int = 1,
) -> None:
    """Write NASTRAN-style .f06 file for a SOL 144 static aeroelastic trim subcase."""
    with open(filepath, "w") as fh:
        fh.write(_build_f06_sol144_text(case_control, bulk, result, subcase_id))


def _build_f06_sol144_diverg_text(
    case_control: CaseControl,
    bulk: BulkData,
    result: Sol144DivergResult,
    subcase_id: int = 1,
) -> str:
    """Return a SOL 144 DIVERG-card divergence sweep .f06 block (Step 55).

    One AERODYNAMIC DIVERGENCE table per Mach (root no., Q-DIV) followed by
    the max-abs-normalised divergence mode shape for each root.
    """
    result = quiet(result)                 # round-off residuals are written as zero (#126)
    grid_index = build_grid_index(bulk)
    gids_sorted = sorted(bulk.grids.keys())

    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    title, heading_lines = _headings(case_control, subcase_id, "sbeam SOL 144")

    lines = []
    lines.append(f"1    {title}")
    lines += [f"     {h}" for h in heading_lines]
    lines.append(f"     SOL 144 AEROELASTIC DIVERGENCE   SUBCASE {subcase_id}   {now}")
    lines.append("")

    for mr in result.mach_results:
        lines.append(
            "                                  A E R O D Y N A M I C   D I V E R G E N C E"
        )
        lines.append(f"      MACH = {_fmt(mr.mach)}")
        lines.append("")
        if not mr.roots:
            lines.append("      NO DIVERGENCE FOUND (NO POSITIVE REAL ROOT)")
            lines.append("")
            continue
        lines.append("      ROOT NO.        Q-DIV")
        for i, root in enumerate(mr.roots, start=1):
            lines.append(f"{i:>14}  {_fmt(root.q_div)}")
        lines.append("")

        # Divergence mode shape(s) — max-abs normalised g-set eigenvector.
        for i, root in enumerate(mr.roots, start=1):
            if root.mode_shape is None:
                continue
            lines.append(
                f"                        D I V E R G E N C E   M O D E   S H A P E   "
                f"( ROOT {i}, Q-DIV = {_fmt(root.q_div)} )"
            )
            lines.append("")
            lines.append(_DISP_HDR)
            for gid in gids_sorted:
                base = 6 * grid_index[gid]
                t = root.mode_shape[base:base+3]
                r = root.mode_shape[base+3:base+6]
                t, r = _transform_to_cd(t, r, gid, bulk)
                lines.append(
                    f"{gid:>14}     G  {_fmt(t[0])}{_fmt(t[1])}{_fmt(t[2])}{_fmt(r[0])}{_fmt(r[1])}{_fmt(r[2])}"
                )
            lines.append("")

    return "\n".join(lines) + "\n"


def _build_f06_sol144_maneuver_text(
    case_control: CaseControl,
    bulk: BulkData,
    result: ManeuverResult,
    subcase_id: int = 1,
) -> str:
    """Return a SOL 144 transient maneuver loads .f06 block (Phase G0, AC5).

    Blocks: run summary (MANVR/MANTRIM sids, q, Mach, sample count, critical
    sample), a per-output-time MANEUVER TIME HISTORY table (trim variables,
    aero Fz/My, peak |net| grid force), and the critical-sample detail — net
    load closure resultant plus the shared DISPLACEMENT / BAR FORCE blocks.
    The full per-sample field output stays in the MANPRNT ASCII export.
    """
    result = quiet(result)                 # round-off residuals are written as zero (#126)
    grid_index = build_grid_index(bulk)
    gids_sorted = sorted(bulk.grids.keys())

    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    title, heading_lines = _headings(case_control, subcase_id, "sbeam SOL 144")

    lines = []
    lines.append(f"1    {title}")
    lines += [f"     {h}" for h in heading_lines]
    lines.append(
        f"     SOL 144 TRANSIENT MANEUVER LOADS (QUASI-STEADY)   "
        f"SUBCASE {subcase_id}   {now}"
    )
    lines.append("")
    lines.append(
        f"                           SUBCASE {subcase_id}     MANVR = {result.mloads_sid}"
        f"     TRIM = {result.trim_sid}     MACH = {result.mach:.4f}"
        f"     Q = {_fmt(result.q).strip()}"
    )
    lines.append("")

    # Step 62 modal solver: one basis-summary block; absent for the direct
    # l-set solver so the legacy layout is untouched.
    if result.n_modes_used is not None and result.basis_info:
        bi = result.basis_info
        freqs = bi.get("freqs_hz") or []
        frange = (
            f"{freqs[0]:.4G} - {freqs[-1]:.4G} HZ" if freqs else "N/A"
        )
        lines.append(
            f"      MODAL SOLVER: RIGID MODES = {bi['n_r']}"
            f"     ELASTIC MODES = {bi['n_e']} OF {bi['n_available']}"
            f"     FREQ RANGE = {frange}"
        )
        lines.append(
            f"      ZETA = {bi.get('zeta', 0.0):.4G}"
            f"     ORTHOGONALITY RESIDUAL = {bi.get('orthogonality_residual', 0.0):.3E}"
            f"     MASSLESS DOFS CONDENSED = {bi.get('n_massless', 0)}"
        )
        # Step 63 free-flight solver: rigid states are outputs.
        if bi.get("free_flight"):
            rigid_lbls = "/".join(
                f"DOF{d}" for d in bi.get("rigid_dofs", [])) or "NONE"
            lines.append(
                f"      FREE FLIGHT: V = {bi.get('v_inf', 0.0):.6G}"
                f"     RIGID STATES = {rigid_lbls} (OUTPUTS)"
            )
        lines.append("")

    if not result.steps:
        lines.append("      NO OUTPUT SAMPLES")
        lines.append("")
        lines.append("                                       * * * END OF JOB * * *")
        lines.append("")
        return "\n".join(lines) + "\n"

    crit = result.steps[result.crit_index]
    lines.append(
        f"      OUTPUT SAMPLES = {len(result.steps)}        CRITICAL SAMPLE = "
        f"{result.crit_index + 1} (T = {_fmt(crit.t).strip()}, PEAK |NET GRID FORCE|)"
    )
    lines.append("")

    # ---- MANEUVER TIME HISTORY ----
    # Header cells and data cells share _FIELD_W so the columns cannot drift
    # apart again (DEF-M7: 15-char headers over 13-char data).
    labels = [l for l in result.labels if l in result.steps[0].trim_vars]
    lines.append("                              M A N E U V E R   T I M E   H I S T O R Y")
    lines.append("")
    # Header text is kept under _FIELD_W so adjacent cells never abut.
    heads = labels + ["FZ-AERO", "MY-AERO", "PEAK GRID F"]
    lines.append(_hdr(f"{'SAMPLE':>12}", "T", *heads))
    for i, step in enumerate(result.steps):
        row = f"{i + 1:>12}{_fmt(step.t)}"
        for label in labels:
            row += _fmt(step.trim_vars.get(label, 0.0))
        row += f"{_fmt(step.Fz_aero)}{_fmt(step.My_aero)}{_fmt(peak_grid_force(step))}"
        crit_mark = "  <-- CRITICAL" if i == result.crit_index else ""
        lines.append(row + crit_mark)
    lines.append("")

    # ---- Critical-sample detail ----
    lines.append(
        f"                    C R I T I C A L   S A M P L E   D E T A I L   "
        f"( SAMPLE {result.crit_index + 1}, T = {_fmt(crit.t).strip()} )"
    )
    lines.append("")
    c = crit.closure
    # The transient net load is the full applied load (#3); name every term so
    # the reader never has to guess, as the section-cut SOURCE: line does.
    lines.append("      NET (AERO + INERTIA + ELASTIC INERTIA + DAMPING) LOAD CLOSURE"
                 " RESULTANT ABOUT THE MOMENT REFERENCE")
    lines.append(
        f"      FX ={_fmt(c[0])}   FY ={_fmt(c[1])}   FZ ={_fmt(c[2])}"
        f"   MX ={_fmt(c[3])}   MY ={_fmt(c[4])}   MZ ={_fmt(c[5])}"
    )
    lines.append("")

    _displacement_block(lines, crit.displacements, bulk, grid_index, gids_sorted)
    _bar_forces_block(lines, bulk, crit.bar_forces)
    _rod_forces_block(lines, bulk, crit.rod_forces)

    # MONPNT1/MONPNT3 integrated loads at the critical sample, with the
    # contribution split (#2).  The per-sample history goes to the maneuver
    # monitor CSV, as the section cuts' does.
    sample_suffix = (f"   ( S A M P L E  {result.crit_index + 1},"
                     f"  T = {_fmt(crit.t).strip()} )")
    if crit.monitor_loads:
        _monitor_block(lines, crit.monitor_loads, title_suffix=sample_suffix,
                       contributions=True)
    if result.monitor_envelope:
        _monitor_envelope_block(lines, result.monitor_envelope,
                                result.crit_index + 1)

    # MONSECT running loads at the critical sample (Step 68).  The full
    # per-sample history is deliberately not written here — samples × stations ×
    # cuts would swamp the f06; it goes to the section-loads CSV.
    if crit.section_loads:
        _section_cut_block(lines, crit.section_loads, title_suffix=sample_suffix)
    if result.section_envelope:
        _section_envelope_block(
            lines, result.section_envelope, result.crit_index + 1)

    lines.append("                                       * * * END OF JOB * * *")
    lines.append("")

    return "\n".join(lines) + "\n"


# Public aliases (R22): callers that need the assembled f06 *text* (main.py CLI,
# viewer) should import these, not the underscore-prefixed names — a rename of the
# private builders would otherwise silently break those cross-module imports.
# shared with the SOL 146 block (results/f06_sol146.py)
fmt = _fmt
hdr = _hdr
headings = _headings
build_f06_sol101_text = _build_f06_sol101_text
build_f06_sol103_text = _build_f06_sol103_text
build_f06_sol144_text = _build_f06_sol144_text
build_f06_sol144_diverg_text = _build_f06_sol144_diverg_text
build_f06_sol144_maneuver_text = _build_f06_sol144_maneuver_text


def build_f06_gpwg_text(bulk: BulkData, case_control: Optional[CaseControl] = None) -> str:
    """MSC's grid point weight generator block, or "" when PARAM,GRDPNT is not set (#90).

    Layout after MSC's printout (AAUG 2023.1 PDF p.269); written once per run, ahead of
    the subcase output.  Values are in the deck's mass units (sbeam has no WTMASS).  It is
    not subcase-dependent output, so it carries the run's TITLE, SUBTITLE and LABEL
    (QRG p.471 remark 2).
    """
    from sbeam.gpwg import compute_gpwg_table
    table = compute_gpwg_table(bulk)
    if table is None:
        return ""
    pad = " " * 40

    def matrix(name: str, rows: FloatArray) -> list[str]:
        out = [f"{pad}{name:^{_FIELD_W * len(rows[0]) + 4}}".rstrip()]
        out += [f"{pad}*{''.join(_fmt(v) for v in row)} *" for row in rows]
        return out

    run_headings = ([case_control.title, case_control.subtitle, case_control.label]
                    if case_control is not None else [])
    lines = ["1" + " " * 75 + f"{'sbeam':>20}",
             *(f"{' ' * 42}{h}" for h in run_headings if h),
             "                         O U T P U T   F R O M   G R I D   P O I N T   "
             "W E I G H T   G E N E R A T O R",
             f"{pad}{'REFERENCE POINT =':>40}{table.reference_point:>10}"]
    lines += matrix("M O", table.mo)
    lines += matrix("S", table.s)
    lines.append(f"{pad}  DIRECTION")
    lines.append(f"{pad}  MASS AXIS SYSTEM (S)" + _hdr("", "MASS", "X-C.G.", "Y-C.G.", "Z-C.G."))
    for axis, m, cg in zip("XYZ", table.mass, table.cg):
        lines.append(f"{pad}{axis:>12}{'':10}" + "".join(_fmt(v) for v in (m, *cg)))
    lines += matrix("I(S)", table.i_s)
    lines += matrix("I(Q)", np.diag(table.i_q))
    lines += matrix("Q", table.q)
    lines.append("")
    return "\n".join(lines) + "\n"
