"""SOL 146: dynamic aeroelastic response to a gust, in the frequency domain (#16).

Design note: ``docs/25_notes/dynamic_gust_sol146.md``.  Theory: ``docs/20_theory/
05_dynamic_gust.md``.  The method is MSC's ([MSC-AAUG-2021-3] p. 82–90):

    [−ω²M_hh + iωB_hh + K_hh − q·Q_hh(M, k)]·u_h = q·w_g·PP(ω)·Q_hj·w_j(ω)   (Eq. 2-183, 2-185)

on the normal modes of the subcase, with ``k = ω·REFC/(2V)``.  Three things differ from
MSC and are listed in the deviation register:

- ``Q_hh`` and the gust column are computed at every analysis frequency; MSC interpolates
  them from the MKAERO1 table (p. 83).
- A discrete gust is a Fourier series on the FREQ1 frequencies, period 1/DF.  The term at
  f = 0 is not solved (the matrix is singular there with a free rigid-body mode); the
  constant is fixed by a response of zero at t = 0, before the gust arrives.
- Loads are summed from the forces outboard of a monitor (aerodynamic, inertia, modal
  damping and support reactions), as the transient maneuver solver sums them.

A unit of the solution is one unit of gust angle (gust velocity over flight speed) at the
gust reference point; ``GUST WG`` and the time or frequency function scale it.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field
from typing import Optional, Union

import numpy as np

from sbeam.aero.aero_model import AeroModel
from sbeam.aero.unsteady import gust_incidence, pressure_operator
from sbeam.assembly.coord_transform import get_transform
from sbeam.assembly.load_vector import build_grid_index
from sbeam.assembly.mass_matrix import assemble_global_mass
from sbeam.assembly.reduction import AsetReduction, reduce_to_aset
from sbeam.assembly.rigid_body import build_rigid_vectors_g
from sbeam.assembly.stiffness import assemble_global_stiffness
from sbeam.model.bulk_data import BulkData
from sbeam.model.dynamic import Gust, Rload1, Tabrnd1, Tabrndg, Tload1
from sbeam.model.maneuver import Tabled1
from sbeam.parser.case_control import CaseControl, SubcaseControl
from sbeam.results.monitor_points import evaluate_monitor_point, prepare_monitor_points
from sbeam.results.section_cuts import (
    component_names, evaluate_section_cut, labelled, prepare_section_cuts,
)
from sbeam.solver.gaf import warn_k_limit
from sbeam.solver.sol103 import run_sol103
from sbeam.results.results import SectionCutResult
from sbeam.types import BoolArray, ComplexArray, FloatArray, SparseMatrix

#: numpy 2 renamed trapz
_trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")
#: A mode is a rigid-body mode when it is a combination of the six geometric rigid
#: motions to this relative residual.  The test is on the shape, not the frequency: a
#: real mode far below the others (a heavy store on a soft wing) is elastic
_RIGID_TOL = 1.0e-5
#: D6: a gust harmonic in the top tenth of the frequency list above this fraction of the
#: largest means the list stops inside the gust's content (sbeam's choice of limit)
_TAIL_TOL = 0.1
#: Relative tolerance on a time or a frequency read from two cards
_CARD_TOL = 1.0e-6
#: D6: the response must be this flat over the last tenth of the period
_DECAY_TOL = 0.01
_MONITOR_COMPONENTS = ("FX", "FY", "FZ", "MX", "MY", "MZ")


# ---------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------

@dataclass
class LoadChannel:
    """One printed load: a monitor point component or a section-cut station component."""
    source: str          # 'MONPNT1' | 'MONPNT3' | 'MONSECT'
    name: str
    component: str       # FX … MZ (monitor) or N, V*, Mt, M* (section cut)
    station: Optional[float] = None

    @property
    def tag(self) -> str:
        at = "" if self.station is None else f" @ {self.station:g}"
        return f"{self.name}{at} {self.component}"


@dataclass
class Sol146Result:
    """Response of one SOL 146 subcase.

    ``h_modal`` and ``h_load`` are per unit gust angle at the gust reference point
    (``WG·PP(ω) = 1``); the time histories and the random results carry the deck's scale.
    """
    subcase_id: int
    kind: str                               # 'TRANSIENT' | 'FREQUENCY' | 'RANDOM'
    mach: float
    q: float
    velocity: float
    refc: float
    gust_direction: FloatArray              # unit vector, basic
    x0_basic: float
    mode_frequencies_hz: FloatArray
    modal_damping_g: FloatArray
    n_rigid: int
    frequencies_hz: FloatArray              # the frequencies solved (f = 0 left out if singular)
    reduced_frequencies: FloatArray
    channels: list[LoadChannel]
    h_modal: ComplexArray                   # (n_f, n_h)
    h_load: ComplexArray                    # (n_f, n_channel)
    phi_g: FloatArray                       # (n_g, n_h)
    grid_index: dict[int, int] = field(default_factory=dict)
    # frequency response with the deck's scale: WG·(C + iD)
    input_spectrum: Optional[ComplexArray] = None
    # transient (TLOAD1)
    times: Optional[FloatArray] = None
    gust_history: Optional[FloatArray] = None     # gust angle at X0, (n_t,)
    load_history: Optional[FloatArray] = None     # (n_t, n_channel)
    modal_history: Optional[FloatArray] = None    # (n_t, n_h), displacement
    modal_accel_history: Optional[FloatArray] = None
    period: Optional[float] = None
    decay: Optional[float] = None                 # D6 measure, worst channel
    spectrum_tail: Optional[float] = None         # gust harmonics: top tenth over the largest
    # random (RANDPS)
    input_psd: Optional[FloatArray] = None        # (n_f,)
    input_rms: Optional[float] = None
    input_n0: Optional[float] = None
    load_psd: Optional[FloatArray] = None         # (n_f, n_channel)
    load_rms: Optional[FloatArray] = None         # (n_channel,)
    load_n0: Optional[FloatArray] = None
    correlation: Optional[FloatArray] = None      # (n_channel, n_channel)
    psd_table: str = ""
    notes: list[str] = field(default_factory=list)

    def grid_transfer(self, gid: int, component: int, derivative: int = 0) -> ComplexArray:
        """(iω)^derivative · u of one grid component per unit gust angle, (n_f,)."""
        row = 6 * self.grid_index[gid] + component - 1
        h = self.h_modal @ self.phi_g[row, :]
        return np.asarray(h * (2j * math.pi * self.frequencies_hz) ** derivative)

    def grid_history(self, gid: int, component: int, derivative: int = 2) -> FloatArray:
        """Time history of one grid component (transient): 0 displacement, 2 acceleration."""
        if self.times is None or self.modal_history is None \
                or self.modal_accel_history is None:
            raise ValueError("grid_history: the subcase has no time history (no TLOAD1)")
        if derivative not in (0, 2):
            raise ValueError("grid_history: derivative must be 0 or 2")
        row = 6 * self.grid_index[gid] + component - 1
        hist = self.modal_history if derivative == 0 else self.modal_accel_history
        return np.asarray(hist @ self.phi_g[row, :])


# ---------------------------------------------------------------------------
# Input: what the subcase selects
# ---------------------------------------------------------------------------

@dataclass
class _Case:
    gust: Gust
    load: Union[Tload1, Rload1]
    freqs: FloatArray
    df: float
    mach: float
    q: float
    velocity: float
    refc: float
    direction: FloatArray
    x0_basic: float


def gust_frame(bulk: BulkData) -> tuple[FloatArray, float]:
    """The gust direction (unit, basic) and the basic x of the origin X0 is measured from.

    "The gust angle is in the +z direction of the aerodynamic coordinate system"
    ([MSC-QRG-2024-1] p. 1917, GUST remark 2).  sbeam takes the stream along basic +x,
    so AERO ACSID must be a CORD2R whose x axis is basic +x; its z axis may point
    anywhere normal to it, which is how a lateral gust is given.
    """
    if bulk.aero is None:
        raise ValueError("SOL 146 needs an AERO card (VELOCITY, REFC)")
    acsid = bulk.aero.acsid
    if acsid == 0:
        return np.array([0.0, 0.0, 1.0]), 0.0
    if acsid not in bulk.cord2rs:
        raise ValueError(f"AERO: ACSID = {acsid} is not a CORD2R of the deck")
    origin, rot = get_transform(acsid, bulk.cord2rs)
    if not np.allclose(rot[:, 0], [1.0, 0.0, 0.0], atol=1.0e-9):
        raise ValueError(f"AERO: the x axis of ACSID {acsid} is not basic +x; sbeam takes "
                         "the stream along basic +x. Only its z axis (the gust direction) "
                         "may be turned")
    return np.asarray(rot[:, 2], dtype=float), float(origin[0])


def subcase_faults(sc: SubcaseControl, bulk: BulkData) -> list[str]:
    """Every fault of one SOL 146 subcase against the bulk data, in words."""
    tag = f"Subcase {sc.subcase_id}"
    out: list[str] = []
    for name, value in (("METHOD", sc.method_sid), ("GUST", sc.gust_sid),
                        ("DLOAD", sc.dload_sid), ("FREQUENCY", sc.freq_sid)):
        if value is None:
            out.append(f"{tag}: no {name} selected; a SOL 146 subcase needs METHOD, GUST, "
                       "DLOAD and FREQUENCY.")
    for name, value in (("LOAD", sc.load_sid), ("TRIM", sc.trim_sid),
                        ("DIVERG", sc.diverg_sid), ("MANVR", sc.mloads_sid),
                        ("GUSTLF", sc.gustlf_sid), (sc.mass_card, sc.massset_sid),
                        ("MODEXP", sc.modexp_set)):
        if value is not None:
            out.append(f"{tag}: {name} = {value} is not acted on in SOL 146.")
    if bulk.aero is None:
        out.append("SOL 146 needs an AERO card (VELOCITY, REFC).")
    elif bulk.aero.velocity is None:
        out.append("AERO: VELOCITY is blank; SOL 146 needs the flight speed.")
    else:
        try:
            gust_frame(bulk)
        except ValueError as exc:
            out.append(str(exc))
    if bulk.param_q is None:
        out.append("SOL 146 needs PARAM,Q (the dynamic pressure).")
    if bulk.param_mach is None:
        out.append("SOL 146 needs PARAM,MACH.")
    if sc.method_sid is not None and sc.method_sid not in bulk.eigrls:
        out.append(f"{tag}: METHOD = {sc.method_sid} names no EIGRL.")
    if sc.freq_sid is not None and sc.freq_sid not in bulk.freq1s:
        out.append(f"{tag}: FREQUENCY = {sc.freq_sid} names no FREQ1.")
    if sc.sdamp_sid is not None and sc.sdamp_sid not in bulk.tabdmp1s:
        out.append(f"{tag}: SDAMPING = {sc.sdamp_sid} names no TABDMP1.")
    gust = bulk.gusts.get(sc.gust_sid) if sc.gust_sid is not None else None
    if sc.gust_sid is not None and gust is None:
        out.append(f"{tag}: GUST = {sc.gust_sid} names no GUST card.")
    load: Union[Tload1, Rload1, None] = None
    if sc.dload_sid is not None:
        load = bulk.tload1s.get(sc.dload_sid) or bulk.rload1s.get(sc.dload_sid)
        if load is None:
            out.append(f"{tag}: DLOAD = {sc.dload_sid} names no TLOAD1 or RLOAD1.")
    if gust is not None:
        if sc.dload_sid is not None and gust.dload != sc.dload_sid:
            out.append(f"{tag}: GUST {gust.sid} names dynamic load {gust.dload} but DLOAD "
                       f"= {sc.dload_sid}; the gust takes its time or frequency function "
                       "from the load the case control selects.")
        if bulk.aero is not None and bulk.aero.velocity is not None and abs(
                gust.v - bulk.aero.velocity) > _CARD_TOL * bulk.aero.velocity:
            out.append(f"GUST {gust.sid}: V = {gust.v:g} is not AERO VELOCITY = "
                       f"{bulk.aero.velocity:g} (QRG p. 1917, remark 5).")
    if load is not None:
        if load.exciteid not in bulk.dareas:
            out.append(f"{type(load).__name__.upper()} {load.sid}: EXCITEID = "
                       f"{load.exciteid} names no DAREA.")
        else:
            for gid, _ in bulk.dareas[load.exciteid].points:
                if gid not in bulk.grids:
                    out.append(f"DAREA {load.exciteid}: grid {gid} is not in the model.")
        tids = [load.tid] if isinstance(load, Tload1) else [t for t in (load.tc, load.td)
                                                           if t is not None]
        for tid in tids:
            if tid not in bulk.tabled1s:
                out.append(f"{type(load).__name__.upper()} {load.sid}: table {tid} is not "
                           "a TABLED1 of the deck.")
    transient = isinstance(load, Tload1)
    if transient and sc.tstep_sid is None:
        out.append(f"{tag}: a TLOAD1 gust needs TSTEP (QRG p. 2965, remark 4).")
    if sc.tstep_sid is not None:
        if sc.tstep_sid not in bulk.tsteps:
            out.append(f"{tag}: TSTEP = {sc.tstep_sid} names no TSTEP card.")
        if isinstance(load, Rload1):
            out.append(f"{tag}: TSTEP = {sc.tstep_sid} is not acted on with an RLOAD1 "
                       "(a frequency response has no time history).")
    if sc.random_sid is not None:
        rows = bulk.randps.get(sc.random_sid)
        if transient:
            out.append(f"{tag}: RANDOM = {sc.random_sid} needs an RLOAD1 gust, not a "
                       "TLOAD1.")
        if rows is None:
            out.append(f"{tag}: RANDOM = {sc.random_sid} names no RANDPS.")
        else:
            mine = [r for r in rows if r.j == sc.subcase_id]
            if not mine:
                out.append(f"{tag}: RANDPS {sc.random_sid} has no entry with J = K = "
                           f"{sc.subcase_id}.")
            for r in mine:
                if r.tid is not None and r.tid not in bulk.tabrndgs \
                        and r.tid not in bulk.tabrnd1s:
                    out.append(f"RANDPS {r.sid}: TID = {r.tid} names no TABRNDG or "
                               "TABRND1.")
    if bulk.supports:
        out.append("SUPORT is not acted on in SOL 146: the rigid-body modes are those the "
                   "SPC set leaves free. Remove the card.")
    if not (bulk.monpnt1s or bulk.monpnt3s or bulk.monsects):
        out.append("SOL 146 has no default output (MSC: [MSC-AAUG-2021-3] p. 646) and the "
                   "deck defines no MONPNT1, MONPNT3 or MONSECT: nothing would be printed.")
    return out


def case_faults(cc: CaseControl, bulk: BulkData) -> list[str]:
    """Faults of a SOL 146 deck, every subcase (``precheck.check_case_control``)."""
    out: list[str] = []
    for sc in cc.subcases:
        for fault in subcase_faults(sc, bulk):
            if fault not in out:
                out.append(fault)
    ids = {sc.subcase_id for sc in cc.subcases}
    for sid in sorted({sc.random_sid for sc in cc.subcases if sc.random_sid is not None}):
        for row in bulk.randps.get(sid, []):
            if row.j not in ids:
                out.append(f"RANDPS {sid}: J = K = {row.j} is not a subcase of the deck; "
                           "the entry would not be acted on.")
    return out


def _resolve(sc: SubcaseControl, bulk: BulkData) -> _Case:
    faults = subcase_faults(sc, bulk)
    if faults:
        raise ValueError(" ".join(faults))
    assert bulk.aero is not None and bulk.aero.velocity is not None
    assert bulk.param_q is not None and bulk.param_mach is not None
    assert sc.gust_sid is not None and sc.dload_sid is not None and sc.freq_sid is not None
    gust = bulk.gusts[sc.gust_sid]
    load = bulk.tload1s.get(sc.dload_sid) or bulk.rload1s[sc.dload_sid]
    freq1 = bulk.freq1s[sc.freq_sid]
    direction, x_origin = gust_frame(bulk)
    q, v, rho = bulk.param_q, bulk.aero.velocity, bulk.aero.rhoref
    if abs(q - 0.5 * rho * v * v) > 0.005 * q:
        warnings.warn(f"SOL 146: PARAM,Q = {q:g} differs from ½·RHOREF·VELOCITY² = "
                      f"{0.5 * rho * v * v:g} of the AERO card by more than 0.5 %; "
                      "PARAM,Q is used, as in MSC", UserWarning, stacklevel=3)
    asked = [name for flag, name in (
        (sc.displacement, "DISPLACEMENT"), (sc.spcforce, "SPCFORCES"), (sc.oload, "OLOAD"),
        (sc.force, "FORCE"), (sc.stress, "STRESS"), (sc.aerof, "AEROF"),
        (sc.apres, "APRESSURE")) if flag]
    if asked:
        warnings.warn(f"Subcase {sc.subcase_id}: {', '.join(asked)} requested; SOL 146 "
                      "prints monitor-point and section-cut loads only",
                      UserWarning, stacklevel=3)
    return _Case(gust=gust, load=load, freqs=freq1.frequencies(), df=freq1.df,
                 mach=bulk.param_mach, q=q, velocity=v, refc=bulk.aero.refc,
                 direction=direction, x0_basic=x_origin + gust.x0)


# ---------------------------------------------------------------------------
# Loads: linear operators from the shared monitor and section-cut evaluators
# ---------------------------------------------------------------------------

@dataclass
class _LoadOperators:
    channels: list[LoadChannel]
    from_grid: FloatArray       # (n_channel, n_g): nodal loads (and reactions) → channel
    from_box: FloatArray        # (n_channel, 3·n_box): box forces → channel


def _load_operators(bulk: BulkData, aero: AeroModel,
                    grid_index: dict[int, int]) -> _LoadOperators:
    """Monitor and section-cut loads as matrices on the nodal loads and the box forces.

    The evaluators of ``results/monitor_points.py`` and ``results/section_cuts.py`` own
    the geometry, frames and symmetry factor; they are linear in the loads, so each
    matrix column is one call with a unit load.  Only the members of a collection are
    probed.
    """
    n_g = 6 * len(grid_index)
    n_box = len(aero.boxes)
    channels: list[LoadChannel] = []
    rows_g: list[FloatArray] = []
    rows_b: list[FloatArray] = []

    for name, plan in prepare_monitor_points(bulk, aero, grid_index).items():
        op_g = np.zeros((6, n_g))
        op_b = np.zeros((6, 3 * n_box))
        if plan.mtype == "MONPNT1":
            for k in np.unique(plan.box_ks):
                for c in range(3):
                    f = np.zeros((n_box, 3))
                    f[k, c] = 1.0
                    op_b[:, 3 * k + c] = evaluate_monitor_point(plan, f, None, None).totals
        else:
            for base in np.unique(plan.rows):
                for c in range(6):
                    f = np.zeros(n_g)
                    f[base + c] = 1.0
                    op_g[:, base + c] = evaluate_monitor_point(plan, None, f, None).totals
        rows_g.append(op_g)
        rows_b.append(op_b)
        channels += [LoadChannel(plan.mtype, name, comp) for comp in _MONITOR_COMPONENTS]

    for name, cplan in prepare_section_cuts(bulk, aero, grid_index).items():
        n_st = len(cplan.cut.stations)
        op_g = np.zeros((6 * n_st, n_g))
        op_b = np.zeros((6 * n_st, 3 * n_box))

        def stack(res: SectionCutResult) -> FloatArray:
            return np.concatenate([labelled(s.totals, cplan.comp_map)
                                   for s in res.stations])

        if cplan.listtype == "SET1":
            for base in np.unique(cplan.rows):
                for c in range(6):
                    f = np.zeros(n_g)
                    f[base + c] = 1.0
                    op_g[:, base + c] = stack(
                        evaluate_section_cut(cplan, None, f, None, grid_index))
        else:
            for k in sorted(set(cplan.member_ids)):
                for c in range(3):
                    fb = np.zeros((n_box, 3))
                    fb[k, c] = 1.0
                    op_b[:, 3 * k + c] = stack(
                        evaluate_section_cut(cplan, fb, None, None, grid_index))
        rows_g.append(op_g)
        rows_b.append(op_b)
        names = component_names(cplan.cut.axis)
        channels += [LoadChannel("MONSECT", name, comp, float(s))
                     for s in cplan.cut.stations for comp in names]

    return _LoadOperators(channels=channels,
                          from_grid=np.vstack(rows_g) if rows_g else np.zeros((0, n_g)),
                          from_box=np.vstack(rows_b) if rows_b else np.zeros((0, 3 * n_box)))


#: The fit of #147 puts the same rows on its lag states (``solver/rfa.py``)
load_operators = _load_operators


# ---------------------------------------------------------------------------
# The frequency response per unit gust angle
# ---------------------------------------------------------------------------

@dataclass
class _Response:
    freqs: FloatArray
    k: FloatArray
    h_modal: ComplexArray
    h_load: ComplexArray
    channels: list[LoadChannel]
    mode_freqs: FloatArray
    damping_g: FloatArray
    n_rigid: int
    phi_g: FloatArray
    grid_index: dict[int, int]
    notes: list[str]


def modal_damping(bulk: BulkData, sc: SubcaseControl, mode_freqs: FloatArray,
                  rigid: BoolArray) -> tuple[FloatArray, list[str]]:
    """Structural damping coefficient g of each mode from SDAMPING → TABDMP1.

    A rigid-body mode has none.  A value taken outside the table is reported; a negative
    one is refused (MSC warns: QRG p. 2857, remark 11).
    """
    g = np.zeros(len(mode_freqs))
    notes: list[str] = []
    if sc.sdamp_sid is None:
        notes.append("No SDAMPING: the structure has no damping of its own.")
        return g, notes
    table = bulk.tabdmp1s[sc.sdamp_sid]
    outside = []
    for i, f in enumerate(mode_freqs):
        if rigid[i]:
            continue
        g[i] = table.g(float(f))
        if table.extrapolated(float(f)):
            outside.append(i + 1)
        if g[i] < 0.0:
            raise ValueError(f"TABDMP1 {table.tid}: the damping of mode {i + 1} "
                             f"({f:.4g} Hz) is {g[i]:g}, negative")
    if outside:
        msg = (f"TABDMP1 {table.tid}: mode(s) {outside} lie outside the table; their "
               "damping is extrapolated from its end segment (QRG p. 2856, remark 7)")
        warnings.warn(msg, UserWarning, stacklevel=3)
        notes.append(msg + ".")
    return g, notes


def rigid_modes(bulk: BulkData, grid_index: dict[int, int], phi_g: FloatArray) -> BoolArray:
    """Which columns of ``phi_g`` are rigid-body modes: combinations of the six geometric
    rigid motions (``assembly.rigid_body``), by least squares on the g-set."""
    r6 = build_rigid_vectors_g(bulk, grid_index, [1, 2, 3, 4, 5, 6], np.zeros(3))
    coef = np.linalg.lstsq(r6, phi_g, rcond=None)[0]
    resid = np.linalg.norm(phi_g - r6 @ coef, axis=0)
    norm = np.linalg.norm(phi_g, axis=0)
    return np.asarray(resid < _RIGID_TOL * np.where(norm > 0.0, norm, 1.0))


def reaction_operator(bulk: BulkData, grid_index: dict[int, int], red: AsetReduction,
                      k_gg: SparseMatrix, m_gg: SparseMatrix, from_grid: FloatArray,
                      n_rigid_kept: int) -> FloatArray:
    """What the support reactions add to each load channel, as a matrix on the g-set
    forces (aerodynamic, inertia and damping together).

    The reaction at the constrained degrees of freedom s of the reduced set is that of
    the structure carrying the forces statically, ``R_s = K_sf·K_ff⁻¹·F_f − F_s``
    (``20_theory/05_dynamic_gust.md`` §4).  It is linear in the forces, like the rest of
    the summation, and it balances them whatever the number of modes kept; ``K·Φ·u_h``
    at the supports does so only when every mode is kept.

    With free rigid-body motions ``K_ff`` is singular.  The forces are then in balance
    over those motions (their modal equations have no stiffness), and ``K_ff + α·Z·Zᵀ``
    with ``Z = M_ff·Φ_r`` gives the solution with no rigid-body content.  ``Φ_r`` is
    built from the geometry, so it does not depend on the modes kept; every one of
    those motions must be among the kept modes.
    """
    free = list(red.free_local)
    spc_rows = sorted(set(range(red.n_red)) - set(free))
    if not spc_rows:
        return np.zeros_like(from_grid)
    scatter = from_grid[:, [red.red_dofs[i] for i in spc_rows]]      # (n_ch, n_spc)
    if not np.any(scatter):
        return np.zeros_like(from_grid)
    t = np.asarray(red.T)
    t_s, t_f = t[:, spc_rows], t[:, free]
    k_red = t.T @ np.asarray(k_gg @ t)          # reduced set, constrained rows kept
    k_ff = k_red[np.ix_(free, free)]
    k_fs = k_red[np.ix_(free, spc_rows)]
    # rigid motions the constraints allow: those that move no constrained DOF
    r_red = build_rigid_vectors_g(bulk, grid_index, [1, 2, 3, 4, 5, 6],
                                  np.zeros(3))[red.red_dofs, :]
    _, sv, vt = np.linalg.svd(r_red[spc_rows, :], full_matrices=True)
    rank = int(np.sum(sv > 1.0e-9 * max(float(sv[0]) if sv.size else 0.0, 1.0)))
    phi_r = r_red[free, :] @ vt[rank:].T                             # (n_f, n_free_rigid)
    # ... of which only those with no strain energy are rigid-body modes of the model
    if phi_r.shape[1]:
        strain = np.linalg.norm(k_ff @ phi_r, axis=0)
        scale = float(np.abs(k_ff).max()) * np.linalg.norm(phi_r, axis=0)
        phi_r = phi_r[:, strain < 1.0e-8 * scale]
    if phi_r.shape[1] != n_rigid_kept:
        raise ValueError(
            f"SOL 146: the model has {phi_r.shape[1]} rigid-body mode(s) and the modes "
            f"kept hold {n_rigid_kept}. A monitor point or section cut that includes a "
            "constrained grid needs every rigid-body mode among the modes kept: raise "
            "EIGRL ND")
    if phi_r.shape[1]:
        z = t_f.T @ np.asarray(m_gg @ (t_f @ phi_r))                 # M_ff·Φ_r
        alpha = float(np.trace(k_ff)) / max(float(np.trace(z.T @ z)), 1.0e-300)
        k_ff = k_ff + alpha * (z @ z.T)
    try:
        x = np.linalg.solve(k_ff, k_fs)                              # K_ff⁻¹·K_fs
    except np.linalg.LinAlgError as exc:
        raise ValueError("SOL 146: the stiffness of the free degrees of freedom is "
                         "singular beyond its rigid-body modes (a mechanism); the "
                         "support reactions of a monitor cannot be found") from exc
    resid = np.abs(k_ff @ x - k_fs).max()
    if not resid <= 1.0e-6 * max(float(np.abs(k_fs).max()), 1.0e-300):
        raise ValueError("SOL 146: the stiffness of the free degrees of freedom is "
                         "singular beyond its rigid-body modes (a mechanism); the "
                         "support reactions of a monitor cannot be found")
    return np.asarray(scatter @ (x.T @ t_f.T - t_s.T))


def frequency_response(bulk: BulkData, sc: SubcaseControl, aero: AeroModel,
                       case: _Case, freqs: FloatArray) -> _Response:
    """u_h and the monitor loads per unit gust angle at each frequency of ``freqs`` (> 0,
    or 0 when no mode is rigid)."""
    grid_index = build_grid_index(bulk)
    modes = run_sol103(bulk, sc)
    phi_g = np.asarray(modes.mode_shapes, dtype=float)
    lam = np.asarray(modes.eigenvalues, dtype=float)
    m_h = np.asarray(modes.generalized_masses, dtype=float)
    rigid = rigid_modes(bulk, grid_index, phi_g)
    lam = np.where(rigid, 0.0, lam)
    k_h = m_h * lam
    omega_n = np.sqrt(lam)
    g_h, notes = modal_damping(bulk, sc, np.asarray(modes.frequencies_hz), rigid)
    b_h = g_h * omega_n * m_h            # b = g·K/ω (QRG p. 2856, TABDMP1 remark 10)

    red = reduce_to_aset(bulk, grid_index, sc.spc_sid)
    k_gg = assemble_global_stiffness(bulk)
    m_gg = assemble_global_mass(bulk)
    ops = _load_operators(bulk, aero, grid_index)

    g_load = aero.require_g_load()
    slope_h = aero.require_g_slope() @ phi_g                   # (n_box, n_h)
    plunge_h = aero.require_g_cp() @ phi_g
    w_h = (g_load @ phi_g).T @ aero.skj                         # (n_h, n_box)

    # nodal loads → channel, with the support reactions folded in
    lg_force = ops.from_grid + reaction_operator(
        bulk, grid_index, red, k_gg, m_gg, ops.from_grid, int(rigid.sum()))
    a_aero = lg_force @ g_load.T @ aero.skj + ops.from_box @ aero.skj     # (n_ch, n_box)
    a_mass = lg_force @ np.asarray(m_gg @ phi_g)                           # (n_ch, n_h)

    k_top = 2.0 * math.pi * float(np.max(freqs)) * case.refc / (2.0 * case.velocity)
    warn_k_limit(bulk, aero, case.refc, k_max=k_top,
                 source=f"Subcase {sc.subcase_id}, FREQ1 {sc.freq_sid}")
    n_h = phi_g.shape[1]
    h_modal = np.zeros((len(freqs), n_h), dtype=np.complex128)
    h_load = np.zeros((len(freqs), len(ops.channels)), dtype=np.complex128)
    k_red = np.zeros(len(freqs))
    q = case.q
    for n, f in enumerate(freqs):
        omega = 2.0 * math.pi * float(f)
        k = omega * case.refc / (2.0 * case.velocity)
        k_red[n] = k
        p_op = pressure_operator(aero, k, case.refc)
        cp_h = p_op @ (slope_h - 1j * (2.0 * k / case.refc) * plunge_h)
        cp_g = p_op @ gust_incidence(aero, omega / case.velocity, case.direction,
                                     case.x0_basic)
        z = np.diag(-omega ** 2 * m_h + 1j * omega * b_h + k_h) - q * (w_h @ cp_h)
        try:
            u = np.linalg.solve(z, q * (w_h @ cp_g))
        except np.linalg.LinAlgError as exc:
            raise ValueError(f"SOL 146: the system matrix is singular at f = {f:g} Hz") \
                from exc
        h_modal[n] = u
        # aerodynamic + inertia (−M·ü) + modal damping (−M·Φ·(b/m)·u̇) + reactions
        accel = (omega ** 2 - 1j * omega * g_h * omega_n) * u
        h_load[n] = q * (a_aero @ (cp_h @ u + cp_g)) + a_mass @ accel
    return _Response(freqs=np.asarray(freqs, dtype=float), k=k_red, h_modal=h_modal,
                     h_load=h_load, channels=ops.channels,
                     mode_freqs=np.asarray(modes.frequencies_hz, dtype=float),
                     damping_g=g_h, n_rigid=int(rigid.sum()), phi_g=phi_g,
                     grid_index=grid_index, notes=notes)


# ---------------------------------------------------------------------------
# Discrete gust: the Fourier method
# ---------------------------------------------------------------------------

def fourier_coefficients(table: Tabled1, period: float, n_max: int) -> ComplexArray:
    """``c_n = (1/T)∫₀ᵀ F(t)·e^{−2πi·n·t/T} dt`` for n = 0 … n_max, exactly.

    ``F`` is the TABLED1 on [0, T]: straight lines between its points, and its end
    segments carried on outside them.  On each straight piece the integral is closed
    form.
    """
    cuts = sorted({0.0, period, *[x for x in table.xs if 0.0 < x < period]})
    t = np.array(cuts)
    y = np.array([table.evaluate(float(x)) for x in t])
    c = np.zeros(n_max + 1, dtype=np.complex128)
    dt = np.diff(t)
    c[0] = float(np.sum(0.5 * (y[1:] + y[:-1]) * dt)) / period
    slope = np.diff(y) / dt
    for n in range(1, n_max + 1):
        w = 2.0 * math.pi * n / period
        e = np.exp(-1j * w * t)
        # ∫(a + s·τ)e^{−iwτ}dτ = [ (a + s·τ)·e^{−iwτ}/(−iw) + s·e^{−iwτ}/w² ]
        seg = (y[1:] * e[1:] - y[:-1] * e[:-1]) / (-1j * w) + slope * (e[1:] - e[:-1]) / w ** 2
        c[n] = seg.sum() / period
    return c


def fourier_series(coeffs: ComplexArray, omegas: FloatArray, times: FloatArray) -> FloatArray:
    """``2·Re Σ_n C_n·e^{iω_n t}`` at each time, less its value at t = 0.

    ``coeffs`` is (n_f,) or (n_f, m): the complex amplitude of each harmonic n ≥ 1.  The
    constant term is not in the sum; taking the response as zero at t = 0 replaces it.
    """
    c = np.asarray(coeffs)
    e = np.exp(1j * np.outer(times, omegas))                    # (n_t, n_f)
    return np.asarray(2.0 * np.real(e @ c) - 2.0 * np.real(c.sum(axis=0)))


def _transient(sc: SubcaseControl, bulk: BulkData, aero: AeroModel, case: _Case,
               load: Tload1) -> Sol146Result:
    assert sc.tstep_sid is not None
    tstep = bulk.tsteps[sc.tstep_sid]
    table = bulk.tabled1s[load.tid]
    df = case.df
    period = 1.0 / df
    f1 = float(case.freqs[0])
    # D6: the frequencies are the harmonics of the period
    if not (abs(f1) <= _CARD_TOL * df or abs(f1 - df) <= _CARD_TOL * df):
        raise ValueError(
            f"FREQ1 {sc.freq_sid}: F1 = {f1:g} with DF = {df:g}. A TLOAD1 gust is a "
            "Fourier series of period 1/DF, so the frequencies must be its harmonics: "
            "F1 = 0 or F1 = DF")
    harmonics = np.arange(1, len(case.freqs) + (0 if abs(f1) <= _CARD_TOL * df else 1))
    freqs = harmonics * df
    if tstep.end_time() > period * (1.0 + _CARD_TOL):
        raise ValueError(
            f"TSTEP {tstep.sid} runs to t = {tstep.end_time():g} but the Fourier series "
            f"repeats every 1/DF = {period:g}: later output would be the next gust of a "
            f"train, not the decay of this one. Shorten TSTEP or reduce FREQ1 DF to "
            f"{1.0 / tstep.end_time():g} or less")
    y_end = table.evaluate(period)
    if not any(y != 0.0 for y in table.ys):
        raise ValueError(f"TABLED1 {table.tid}: every value is zero; the TLOAD1 gust of "
                         f"subcase {sc.subcase_id} has no time function")
    if max(x for x, y in zip(table.xs, table.ys) if y != 0.0) > period \
            or abs(y_end) > 1.0e-12 * max(abs(v) for v in table.ys):
        raise ValueError(
            f"TABLED1 {table.tid}: the gust is not zero at the end of the period 1/DF = "
            f"{period:g} (its value there is {y_end:g}). The Fourier method needs the "
            "gust to end, and time for the response to decay, inside the period "
            "([MSC-AAUG-2021-3] p. 84)")
    x_cp = np.array([b.colloc[0] for b in aero.boxes])
    if float(np.min(x_cp)) < case.x0_basic - 1.0e-9 * case.refc:
        raise ValueError(
            f"GUST {case.gust.sid}: X0 = {case.gust.x0:g} is downstream of the foremost "
            f"control point (x = {float(np.min(x_cp)):g}). The response is taken as zero "
            "at t = 0, so the gust must not have reached the aircraft by then: move X0 "
            "upstream of it")

    resp = frequency_response(bulk, sc, aero, case, freqs)
    c = fourier_coefficients(table, period, int(harmonics[-1]))[harmonics]
    amp = case.gust.wg * c                                      # gust angle harmonics
    omegas = 2.0 * math.pi * freqs
    times = tstep.times()
    load_hist = fourier_series(resp.h_load * amp[:, None], omegas, times)
    modal_hist = fourier_series(resp.h_modal * amp[:, None], omegas, times)
    accel_hist = fourier_series(resp.h_modal * (amp * -omegas ** 2)[:, None], omegas, times)
    gust_hist = case.gust.wg * np.array([table.evaluate(float(t)) for t in times])

    # D6: has the response settled by the end of the period?
    tail = np.linspace(0.9 * period, period, 41)
    grid = np.linspace(0.0, period, 801)
    notes = list(resp.notes)
    decay = 0.0
    if resp.h_load.shape[1]:
        full = fourier_series(resp.h_load * amp[:, None], omegas, grid)
        end = fourier_series(resp.h_load * amp[:, None], omegas, tail)
        peak = np.ptp(full, axis=0)
        # a channel that carries no load (round-off only) says nothing about decay
        live = peak > 1.0e-6 * float(np.max(peak)) if peak.size else peak > 0.0
        ratio = np.where(live, np.ptp(end, axis=0) / np.where(live, peak, 1.0), 0.0)
        decay = float(np.max(ratio))
        if decay > _DECAY_TOL:
            worst = resp.channels[int(np.argmax(ratio))].tag
            msg = (f"Subcase {sc.subcase_id}: the response has not decayed by the end of "
                   f"the period 1/DF = {period:g}: over its last tenth '{worst}' still "
                   f"moves by {100.0 * decay:.1f} % of its range. Each gust of the "
                   "periodic train then starts on the tail of the one before; reduce "
                   "FREQ1 DF ([MSC-AAUG-2021-3] p. 84, guideline 3). The method also "
                   "needs a stable system (guideline 1): above the flutter or divergence "
                   "speed the response never decays and the result has no meaning")
            warnings.warn(msg, UserWarning, stacklevel=3)
            notes.append(msg + ".")
    # how much of the gust spectrum lies at the top of the frequency range
    top = np.abs(c[-max(1, len(c) // 10):])
    tail_ratio = float(np.max(top) / max(float(np.max(np.abs(c))), 1.0e-300))
    if tail_ratio > _TAIL_TOL:
        msg = (f"Subcase {sc.subcase_id}: the frequency list stops inside the gust's "
               f"content: a harmonic in its top tenth is {100.0 * tail_ratio:.0f} % of "
               "the largest. Raise FREQ1 NDF ([MSC-AAUG-2021-3] p. 84)")
        warnings.warn(msg, UserWarning, stacklevel=3)
        notes.append(msg + ".")
    return Sol146Result(
        subcase_id=sc.subcase_id, kind="TRANSIENT", mach=case.mach, q=case.q,
        velocity=case.velocity, refc=case.refc, gust_direction=case.direction,
        x0_basic=case.x0_basic, mode_frequencies_hz=resp.mode_freqs,
        modal_damping_g=resp.damping_g, n_rigid=resp.n_rigid, frequencies_hz=resp.freqs,
        reduced_frequencies=resp.k, channels=resp.channels, h_modal=resp.h_modal,
        h_load=resp.h_load, phi_g=resp.phi_g, grid_index=resp.grid_index,
        input_spectrum=amp, times=times, gust_history=gust_hist, load_history=load_hist,
        modal_history=modal_hist, modal_accel_history=accel_hist, period=period,
        decay=decay, spectrum_tail=tail_ratio, notes=notes)


# ---------------------------------------------------------------------------
# Harmonic gust and turbulence
# ---------------------------------------------------------------------------

def rms_and_n0(psd: FloatArray, freqs: FloatArray) -> tuple[FloatArray, FloatArray]:
    """RMS and mean zero-crossing frequency of each column of a one-sided PSD in 1/Hz.

    [MSC-AAUG-2021-3] p. 88, with the spectrum linear between the analysis frequencies
    and zero outside them: the mean square is the trapezoid of Eq. 2-199, and the
    second moment ``∫f²S df`` is integrated exactly for that straight line (Eq. 2-201
    to 2-203, here in cycles: weights (3f₁² + 2f₁f₂ + f₂²)/12 and
    (f₁² + 2f₁f₂ + 3f₂²)/12).  ``N₀ = √(∫f²S df / ∫S df)`` (Eq. 2-191 p. 86, 2-200).
    """
    s = np.asarray(psd, dtype=float)
    f = np.asarray(freqs, dtype=float)
    f1, f2 = f[:-1], f[1:]
    alpha = (3.0 * f1 ** 2 + 2.0 * f1 * f2 + f2 ** 2) / 12.0
    beta = (f1 ** 2 + 2.0 * f1 * f2 + 3.0 * f2 ** 2) / 12.0
    df = f2 - f1
    if s.ndim > 1:
        alpha, beta, df = alpha[:, None], beta[:, None], df[:, None]
    area = np.sum(0.5 * (s[:-1] + s[1:]) * df, axis=0)
    moment = np.sum((alpha * s[:-1] + beta * s[1:]) * df, axis=0)
    rms = np.sqrt(area)
    n0 = np.sqrt(np.divide(moment, area, out=np.zeros_like(np.asarray(moment, dtype=float)),
                           where=np.asarray(area) > 0.0))
    return np.asarray(rms), np.asarray(n0)


def random_statistics(h: ComplexArray, s_in: FloatArray, freqs: FloatArray
                      ) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray]:
    """PSD, RMS, N₀ and correlation coefficients of responses to one random input.

    ``h`` is (n_f, n) frequency responses per unit input, ``s_in`` the one-sided input
    PSD.  ``S_j = |H_j|²·S_a`` ([MSC-AAUG-2021-3] Eq. 2-193 p. 86); the cross spectrum of
    two responses to the same input is ``H_i·conj(H_j)·S_a``, and

        ρ_ij = ∫Re S_ij df / (σ_i·σ_j)

    is the correlation coefficient of the two loads, the one the equal-probability
    design ellipse is drawn with ([ZAERO-TM-9-2] §11.3 p. 11-5).
    """
    s_in = np.asarray(s_in, dtype=float)
    psd = np.abs(h) ** 2 * s_in[:, None]
    rms, n0 = rms_and_n0(psd, freqs)
    cross = np.einsum("fi,fj->fij", h, np.conj(h)).real * s_in[:, None, None]
    cov = _trapz(cross, freqs, axis=0)
    denom = np.outer(rms, rms)
    rho = np.divide(cov, denom, out=np.zeros_like(cov), where=denom > 0.0)
    return psd, rms, n0, rho


def _harmonic(sc: SubcaseControl, bulk: BulkData, aero: AeroModel, case: _Case,
              load: Rload1) -> Sol146Result:
    freqs = np.asarray(case.freqs, dtype=float)

    def part(tid: Optional[int], const: float) -> FloatArray:
        if tid is None:
            return np.full(len(freqs), const)
        return np.array([bulk.tabled1s[tid].evaluate(float(f)) for f in freqs])

    scale = case.gust.wg * (part(load.tc, load.rc) + 1j * part(load.td, load.rd))
    try:
        resp = frequency_response(bulk, sc, aero, case, freqs)
    except ValueError as exc:
        if freqs[0] == 0.0 and "singular" in str(exc):
            raise ValueError(
                f"FREQ1 {sc.freq_sid} starts at f = 0 and the model has a rigid-body "
                "mode: the response at f = 0 does not exist. Start at a small positive "
                "frequency") from exc
        raise
    if freqs[0] == 0.0 and resp.n_rigid:
        raise ValueError(
            f"FREQ1 {sc.freq_sid} starts at f = 0 and the model has {resp.n_rigid} "
            "rigid-body mode(s): the response at f = 0 does not exist. Start at a small "
            "positive frequency")
    result = Sol146Result(
        subcase_id=sc.subcase_id, kind="FREQUENCY", mach=case.mach, q=case.q,
        velocity=case.velocity, refc=case.refc, gust_direction=case.direction,
        x0_basic=case.x0_basic, mode_frequencies_hz=resp.mode_freqs,
        modal_damping_g=resp.damping_g, n_rigid=resp.n_rigid, frequencies_hz=resp.freqs,
        reduced_frequencies=resp.k, channels=resp.channels, h_modal=resp.h_modal,
        h_load=resp.h_load, phi_g=resp.phi_g, grid_index=resp.grid_index,
        input_spectrum=scale, notes=list(resp.notes))
    if sc.random_sid is None:
        return result

    row = next(r for r in bulk.randps[sc.random_sid] if r.j == sc.subcase_id)
    table: Union[Tabrndg, Tabrnd1, None] = None
    if row.tid is not None:
        table = bulk.tabrndgs.get(row.tid) or bulk.tabrnd1s[row.tid]
    s_in = row.x * (table.psd(freqs) if table is not None else np.ones(len(freqs)))
    h = resp.h_load * scale[:, None]                             # per unit of the input
    psd, rms, n0, rho = random_statistics(h, s_in, freqs)
    in_rms, in_n0 = rms_and_n0(s_in, freqs)
    result.kind = "RANDOM"
    result.input_psd = s_in
    result.input_rms = float(in_rms)
    result.input_n0 = float(in_n0)
    result.load_psd = psd
    result.load_rms = rms
    result.load_n0 = n0
    result.correlation = rho
    result.psd_table = ("unit spectrum" if table is None else
                        f"{type(table).__name__.upper()} {table.tid}")
    return result


def run_sol146(bulk: BulkData, sc: SubcaseControl, aero: AeroModel) -> Sol146Result:
    """Solve one SOL 146 subcase.  ``aero`` is the model at ``PARAM,MACH``."""
    case = _resolve(sc, bulk)
    if abs(aero.mach - case.mach) > 1.0e-12:
        raise ValueError(f"run_sol146: the aerodynamic model is at Mach {aero.mach:g}, "
                         f"PARAM,MACH is {case.mach:g}")
    if isinstance(case.load, Tload1):
        return _transient(sc, bulk, aero, case, case.load)
    return _harmonic(sc, bulk, aero, case, case.load)
