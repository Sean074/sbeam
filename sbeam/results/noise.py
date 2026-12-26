"""Round-off residuals are written as zero (#126): the one owner of that rule.

A result that is zero by symmetry (the side force of a symmetric pull-up, the
lateral displacement of a grid on the symmetry plane) leaves the solver as a
floating-point residual.  That residual is not a property of the deck: its value
changes with the linear-algebra library and, on some machines, between two runs.
Written as it is, it makes two listings of one deck differ in lines that carry no
information (#49, #126).

The rule
    A value is written as ``0.0`` when its magnitude is below ``NOISE_FLOOR``
    times the *scale of its block*: the largest magnitude of the same kind
    (force, moment, translation, rotation, stress, coefficient) among the
    values written with it.

Why the scale is the block and not the row
    A grid on the symmetry plane can carry a load that is residual in every
    component, so a row has no scale of its own.

Why ``NOISE_FLOOR = 1e-10``
    * Residuals sit below it.  IEEE 754 double precision rounds each operation to
      2**-53 = 1.1e-16 relative.  On the shipped SOL 144 decks no residual exceeds
      1e-12 of its block scale after assembly, solution and, for a transient, time
      integration: the number of non-zero values written is the same for a floor
      of 1e-12 and of 1e-11 on every deck measured (#126).  The floor is two
      decades above that, because another library can do worse.
    * What it costs.  A real value below the floor is written as zero too.  The
      transient flagship deck has some: spanwise displacements at 1e-10 of the
      largest displacement.  The listings carry 7 significant digits (``1PE13.6``),
      a resolution of 5e-7 of a value, so such a value is more than three decades
      under the resolution of the values it is written beside, and no sum formed
      from the written values can resolve it.

What is not treated
    The SOL 103 eigenvalue table (a rigid-body eigenvalue is small, not zero by
    symmetry: #94), the GPWG block, geometry (reference points, stations), echoed
    input, and the OP4 / Universal modal export, which is a 16-digit matrix
    interchange and not a listing.  ``UNTREATED`` names every such field.

    A block in which nothing is above residual level has no scale, and is written
    as it is: the translations of a pure torsion mode, the grid moments of a load
    that has none.  Forces and moments share no unit, so one cannot set the floor
    of the other without a length, and the choice of that length would make the
    listing depend on the unit system.

Every writer in ``sbeam/results`` passes its result through :func:`quiet` before it
formats a number; the result object the solver returned is never modified.
Guard: ``tests/results/test_noise_floor.py``.
"""

from dataclasses import fields, is_dataclass, replace
from typing import Any, Iterable, Optional, TypeVar, cast

import numpy as np

from sbeam.results.results import (
    BarForce, BarStress, DivergMachResult, DivergRoot, ManeuverResult,
    ManeuverStep, MonitorEnvelope, MonitorEnvelopeEntry, MonitorLoad, RodForce,
    RodStress, SectionCutEnvelope, SectionCutEnvelopeEntry, SectionCutResult,
    SectionCutStation, Sol101Result, Sol103Result, Sol144DivergResult,
    Sol144TrimResult,
)
from sbeam.types import FloatArray

#: A value below this fraction of its block's scale is written as zero.
NOISE_FLOOR = 1.0e-10

_Scale2 = tuple[float, float]            # (forces or translations, moments or rotations)
_R = TypeVar("_R")

# --- element records: groups of fields that share a unit ---------------------------
_RECORD_GROUPS: dict[type, tuple[tuple[str, ...], ...]] = {
    BarForce: (("m1_a", "m2_a", "m1_b", "m2_b", "torque"), ("v1", "v2", "axial")),
    BarStress: (("sa1", "sa2", "sa3", "sa4", "sb1", "sb2", "sb3", "sb4",
                 "axial", "sa_max", "sa_min", "sb_max", "sb_min"),),
    RodForce: (("axial",), ("torque",)),
    RodStress: (("axial", "torsional"),),
}

# --- six-component load fields [Fx, Fy, Fz, Mx, My, Mz] ----------------------------
_LOAD6_FIELDS = ("totals", "aero", "inertia", "reaction", "applied",
                 "elastic_inertia", "damping")
# --- g-set vectors, six DOF per grid ------------------------------------------------
_TRIM_LOAD_VECTORS = ("grid_loads", "inertial_loads", "applied_loads", "net_loads")
_STEP_LOAD_VECTORS = ("grid_loads", "inertial_loads", "net_loads",
                      "elastic_inertial_loads", "damping_loads")
_TRIM_COEFFICIENTS = ("total_cl", "total_cm", "total_cx", "total_cl_wind",
                      "total_cy", "total_cmx", "total_cmz")
_DERIV_TABLES = ("rigid_derivs", "restrained_derivs", "unrestrained_derivs")
_HINGE_TABLES = ("hinge_moments", "hinge_moments_restrained")

#: Fields :func:`quiet` treats, by result class.  With ``UNTREATED`` this is every
#: field of every class, which the guard test checks: a new result field must be
#: put in one of the two before it can be written.
TREATED: dict[type, frozenset[str]] = {
    **{cls: frozenset(f for g in groups for f in g)
       for cls, groups in _RECORD_GROUPS.items()},
    MonitorLoad: frozenset(_LOAD6_FIELDS),
    SectionCutStation: frozenset(_LOAD6_FIELDS + ("d_ds",)),
    SectionCutResult: frozenset({"stations"}),
    MonitorEnvelopeEntry: frozenset({"max_value", "min_value"}),
    SectionCutEnvelopeEntry: frozenset({"max_value", "min_value"}),
    MonitorEnvelope: frozenset({"entries"}),
    SectionCutEnvelope: frozenset({"entries"}),
    Sol101Result: frozenset({"displacements", "reactions", "bar_forces", "bar_stresses",
                             "cbush_forces", "rod_forces", "rod_stresses"}),
    Sol103Result: frozenset({"mode_shapes"}),
    Sol144TrimResult: frozenset(
        {"trim_vars", "displacements", "bar_forces", "bar_stresses", "rod_forces",
         "rod_stresses", "box_cp", "box_forces", "maneuver_closure", "monitor_loads",
         "section_loads", "load_injection_echo"}
        | set(_TRIM_LOAD_VECTORS) | set(_TRIM_COEFFICIENTS) | set(_DERIV_TABLES)
        | set(_HINGE_TABLES)),
    DivergRoot: frozenset({"mode_shape"}),
    DivergMachResult: frozenset({"roots"}),
    Sol144DivergResult: frozenset({"mach_results"}),
    ManeuverStep: frozenset(
        {"trim_vars", "displacements", "bar_forces", "rod_forces", "closure", "Fz_aero",
         "My_aero", "section_loads", "monitor_loads"} | set(_STEP_LOAD_VECTORS)),
    ManeuverResult: frozenset({"steps", "section_envelope", "monitor_envelope"}),
}

def _why(reason: str, *names: str) -> dict[str, str]:
    return {name: reason for name in names}


#: Fields written as they are, or not written at all, with the reason.
UNTREATED: dict[type, dict[str, str]] = {
    BarForce: {"eid": "identifier"},
    BarStress: {"eid": "identifier"},
    RodForce: {"eid": "identifier"},
    RodStress: {"eid": "identifier"},
    MonitorLoad: {
        **_why("identifier or flag", "name", "label", "mtype", "axes", "cid", "parity",
               "whole_airplane", "source_ids"),
        "ref": "geometry"},
    SectionCutStation: {"station": "geometry", "ref": "geometry", "n_members": "count"},
    SectionCutResult: {
        **_why("identifier or flag", "name", "label", "comp", "listtype", "cid", "axis",
               "side", "comp_map", "half_model"),
        "normal": "geometry"},
    MonitorEnvelopeEntry: _why(
        "index or time; the envelope is rebuilt from the treated samples",
        "comp", "max_sample", "max_time", "min_sample", "min_time"),
    SectionCutEnvelopeEntry: _why(
        "geometry, index or time; the envelope is rebuilt from the treated samples",
        "station", "comp", "max_sample", "max_time", "min_sample", "min_time"),
    MonitorEnvelope: _why("identifier or flag", "name", "label", "mtype", "axes", "cid",
                          "whole_airplane", "n_samples"),
    SectionCutEnvelope: _why("identifier or flag", "name", "label", "comp", "listtype",
                             "cid", "axis", "side", "comp_map", "half_model", "n_samples"),
    Sol101Result: {},
    Sol103Result: {
        **_why("eigenvalue table: a rigid-body eigenvalue is small, not zero by "
               "symmetry (#94)", "frequencies_hz", "eigenvalues", "generalized_masses"),
        **_why("solver operand; the modal export writes it at 16 digits",
               "phi_free", "free_dofs", "K_free", "M_free"),
        "gaf": "matrix for another program; the OP4 writes it at 16 digits (#12)",
        "rfa": "fit coefficients for another program; the OP4 writes them at 16 digits "
               "(#147)",
        "massset_sid": "identifier"},
    Sol144TrimResult: {
        **_why("identifier or flag", "subcase_id", "trim_sid", "load_sid", "trim_mode",
               "yaw_rate_iters", "massset_sid", "massset_label", "box_ids",
               "box_msc_sign"),
        **_why("a single physical value, not zero by symmetry", "q", "mach", "q_div",
               "massset_mass", "massset_cg"),
        **_why("solver operand, not written", "q_aa", "free_dofs", "box_gamma"),
        **_why("echo of input", "chordcp_echo", "gust_echo"),
        "unrestrained_intercepts": "CZ0 and CMY0 are symmetric quantities"},
    DivergRoot: {"q_div": "a single physical value"},
    DivergMachResult: {"mach": "input"},
    Sol144DivergResult: _why("identifier or count", "subcase_id", "diverg_sid", "nroots"),
    ManeuverStep: {
        "t": "time", "nz_rel": "a ratio of two symmetric accelerations",
        **_why("solver state, not written", "modal_coords", "xi_r", "xi_r_dot",
               "xi_r_ddot")},
    ManeuverResult: {
        **_why("identifier or flag", "subcase_id", "mloads_sid", "trim_sid", "labels",
               "crit_index", "mldprnt_items", "massset_sid", "massset_label",
               "n_modes_used"),
        "q": "input", "mach": "input", "times": "time",
        "basis_info": "summary of the modal basis"},
}


# --------------------------------------------------------------------------------------
# Primitives
# --------------------------------------------------------------------------------------

def zero_below(values: Any, scale: float) -> FloatArray:
    """A copy of ``values`` with every entry below ``NOISE_FLOOR * scale`` set to zero."""
    out = np.array(values, dtype=float)
    out[np.abs(out) < NOISE_FLOOR * scale] = 0.0
    return out


def _quiet_scalar(value: float, scale: float) -> float:
    return 0.0 if abs(value) < NOISE_FLOOR * scale else value


def _peak(values: Iterable[Any]) -> float:
    """Largest magnitude among arrays and scalars; ``None`` entries are skipped."""
    peak = 0.0
    for v in values:
        if v is None:
            continue
        a = np.abs(np.asarray(v, dtype=float))
        if a.size:
            peak = max(peak, float(a.max()))
    return peak


def _scale6(vectors: Iterable[Any]) -> _Scale2:
    """``(force scale, moment scale)`` of vectors laid out six components per row."""
    sf = sm = 0.0
    for v in vectors:
        if v is None:
            continue
        a = np.abs(np.asarray(v, dtype=float)).reshape(-1, 6)
        if a.size:
            sf = max(sf, float(a[:, :3].max()))
            sm = max(sm, float(a[:, 3:].max()))
    return sf, sm


def quiet6(vector: Any, scale: Optional[_Scale2] = None) -> Any:
    """Treat a vector laid out six components per row; ``None`` passes through.

    Without ``scale`` the vector is its own block.
    """
    if vector is None:
        return None
    out = np.array(vector, dtype=float)
    rows = out.reshape(-1, 6)                  # a view on ``out``
    sf, sm = scale if scale is not None else _scale6([out])
    rows[:, :3][np.abs(rows[:, :3]) < NOISE_FLOOR * sf] = 0.0
    rows[:, 3:][np.abs(rows[:, 3:]) < NOISE_FLOOR * sm] = 0.0
    return out


# --------------------------------------------------------------------------------------
# Element records
# --------------------------------------------------------------------------------------

def _record_scales(tables: Iterable[dict[int, Any]], cls: type) -> tuple[float, ...]:
    tables = list(tables)
    return tuple(
        max((abs(getattr(rec, f)) for t in tables for rec in t.values() for f in group),
            default=0.0)
        for group in _RECORD_GROUPS[cls])


def _quiet_records(table: dict[int, _R], cls: type, scales: tuple[float, ...]) -> dict[int, _R]:
    out: dict[int, _R] = {}
    for key, rec in table.items():
        zeroed = {f: 0.0 for group, s in zip(_RECORD_GROUPS[cls], scales) for f in group
                  if 0.0 < abs(getattr(rec, f)) < NOISE_FLOOR * s}
        out[key] = replace(rec, **zeroed) if zeroed else rec    # type: ignore[type-var]
    return out


def _quiet_dict6(table: dict[int, FloatArray]) -> dict[int, FloatArray]:
    """``{id: (6,)}`` tables (SPC forces, CBUSH forces): one block per table."""
    scale = _scale6(table.values())
    return {key: quiet6(v, scale) for key, v in table.items()}


# --------------------------------------------------------------------------------------
# Monitor points and section cuts
# --------------------------------------------------------------------------------------

def _monitor_scale(tables: Iterable[Optional[dict[str, MonitorLoad]]]) -> _Scale2:
    return _scale6(getattr(ml, f) for t in tables if t for ml in t.values()
                   for f in _LOAD6_FIELDS)


def _quiet_monitors(table: Optional[dict[str, MonitorLoad]],
                    scale: _Scale2) -> Optional[dict[str, MonitorLoad]]:
    if table is None:
        return None
    return {name: replace(ml, **{f: quiet6(getattr(ml, f), scale) for f in _LOAD6_FIELDS})
            for name, ml in table.items()}


def _section_scales(tables: Iterable[Optional[dict[str, SectionCutResult]]]
                    ) -> tuple[_Scale2, _Scale2]:
    """``(load scale, load-gradient scale)`` over every station of every cut."""
    stations = [st for t in tables if t for sc in t.values() for st in sc.stations]
    return (_scale6(getattr(st, f) for st in stations for f in _LOAD6_FIELDS),
            _scale6(st.d_ds for st in stations))


def _quiet_sections(table: Optional[dict[str, SectionCutResult]],
                    scales: tuple[_Scale2, _Scale2]
                    ) -> Optional[dict[str, SectionCutResult]]:
    if table is None:
        return None
    load, gradient = scales
    return {
        name: replace(sc, stations=[
            replace(st, d_ds=quiet6(st.d_ds, gradient),
                    **{f: quiet6(getattr(st, f), load) for f in _LOAD6_FIELDS})
            for st in sc.stations])
        for name, sc in table.items()}


# --------------------------------------------------------------------------------------
# Closure of the net load
# --------------------------------------------------------------------------------------

def _closure_scale(load_vectors: Iterable[Any], moments: Iterable[Any]) -> _Scale2:
    """Scale for the resultant of a net load, which is itself a residual.

    A balanced net load sums to zero, so its resultant has no scale of its own.
    The force scale is the gross force of the largest contribution (the sum of
    the grid-force magnitudes).  The moment scale is the largest of the gross
    grid moment of a contribution and the moments given in ``moments`` (the
    aerodynamic pitching moment, the monitor and section moments).
    """
    sf = sm = 0.0
    for v in load_vectors:
        if v is None:
            continue
        a = np.abs(np.asarray(v, dtype=float)).reshape(-1, 6)
        sf = max(sf, float(a[:, :3].sum()))
        sm = max(sm, float(a[:, 3:].sum()))
    return sf, max(sm, _peak(moments))


# --------------------------------------------------------------------------------------
# Results
# --------------------------------------------------------------------------------------

def _quiet_sol101(r: Sol101Result) -> Sol101Result:
    return replace(
        r,
        displacements=quiet6(r.displacements),
        reactions=_quiet_dict6(r.reactions),
        cbush_forces=_quiet_dict6(r.cbush_forces),
        bar_forces=_quiet_records(r.bar_forces, BarForce,
                                  _record_scales([r.bar_forces], BarForce)),
        bar_stresses=_quiet_records(r.bar_stresses, BarStress,
                                    _record_scales([r.bar_stresses], BarStress)),
        rod_forces=_quiet_records(r.rod_forces, RodForce,
                                  _record_scales([r.rod_forces], RodForce)),
        rod_stresses=_quiet_records(r.rod_stresses, RodStress,
                                    _record_scales([r.rod_stresses], RodStress)),
    )


def _quiet_sol103(r: Sol103Result) -> Sol103Result:
    shapes = np.array(r.mode_shapes, dtype=float)
    for j in range(shapes.shape[1]):               # each mode is its own block
        shapes[:, j] = quiet6(shapes[:, j])
    return replace(r, mode_shapes=shapes)


def _quiet_diverg(r: Sol144DivergResult) -> Sol144DivergResult:
    return replace(r, mach_results=[
        replace(mr, roots=[replace(root, mode_shape=quiet6(root.mode_shape))
                           for root in mr.roots])
        for mr in r.mach_results])


def _quiet_tables_by_row(tables: list[Optional[dict[str, dict[str, float]]]]
                         ) -> list[Optional[dict[str, dict[str, float]]]]:
    """Derivative tables ``{trim variable: {coefficient: value}}``.

    One block per trim variable across the tables: the coefficients of one
    variable share its unit, and a symmetric variable always has a symmetric
    coefficient to set the scale.
    """
    rows = {row for t in tables if t for row in t}
    scale = {row: _peak(v for t in tables if t for v in t.get(row, {}).values())
             for row in rows}
    return [None if t is None else
            {row: {k: _quiet_scalar(v, scale[row]) for k, v in cells.items()}
             for row, cells in t.items()}
            for t in tables]


def _quiet_trim(r: Sol144TrimResult) -> Sol144TrimResult:
    changes: dict[str, Any] = {}

    trim_scale = _peak(r.trim_vars.values())
    changes["trim_vars"] = {k: _quiet_scalar(v, trim_scale) for k, v in r.trim_vars.items()}

    coeff_scale = _peak(getattr(r, f) for f in _TRIM_COEFFICIENTS)
    for f in _TRIM_COEFFICIENTS:
        changes[f] = _quiet_scalar(getattr(r, f), coeff_scale)

    for f, table in zip(_DERIV_TABLES,
                        _quiet_tables_by_row([getattr(r, f) for f in _DERIV_TABLES])):
        changes[f] = table

    # Hinge moments: one block over every surface and both tables, so the two
    # halves of an antisymmetric surface that cancel are measured against a
    # surface that carries load.
    hinge = [getattr(r, f) for f in _HINGE_TABLES]
    hinge_scale = _peak(v for t in hinge if t for cells in t.values() for v in cells.values())
    for f, t in zip(_HINGE_TABLES, hinge):
        changes[f] = None if t is None else {
            surf: {k: _quiet_scalar(v, hinge_scale) for k, v in cells.items()}
            for surf, cells in t.items()}

    changes["displacements"] = quiet6(r.displacements)
    load_scale = _scale6(getattr(r, f) for f in _TRIM_LOAD_VECTORS)
    for f in _TRIM_LOAD_VECTORS:
        changes[f] = quiet6(getattr(r, f), load_scale)

    for f, cls in (("bar_forces", BarForce), ("bar_stresses", BarStress),
                   ("rod_forces", RodForce), ("rod_stresses", RodStress)):
        table = getattr(r, f)
        changes[f] = _quiet_records(table, cls, _record_scales([table], cls))

    if r.box_cp is not None:
        changes["box_cp"] = zero_below(r.box_cp, _peak([r.box_cp]))
    if r.box_forces is not None:
        changes["box_forces"] = zero_below(r.box_forces, _peak([r.box_forces]))

    monitor_scale = _monitor_scale([r.monitor_loads])
    section_scales = _section_scales([r.section_loads])
    changes["monitor_loads"] = _quiet_monitors(r.monitor_loads, monitor_scale)
    changes["section_loads"] = _quiet_sections(r.section_loads, section_scales)

    if r.maneuver_closure is not None:
        closure_scale = _closure_scale(
            (getattr(r, f) for f in _TRIM_LOAD_VECTORS),
            [monitor_scale[1], section_scales[0][1]])
        changes["maneuver_closure"] = quiet6(r.maneuver_closure, closure_scale)

    if r.load_injection_echo:
        fs = _peak(e["force"] for e in r.load_injection_echo)
        ms = _peak(e["moment"] for e in r.load_injection_echo)
        changes["load_injection_echo"] = [
            {**e, "force": zero_below(e["force"], fs), "moment": zero_below(e["moment"], ms)}
            for e in r.load_injection_echo]

    return replace(r, **changes)


def _quiet_maneuver(r: ManeuverResult) -> ManeuverResult:
    """Treat a transient run.  The blocks span the samples.

    A sample is not a block: a value that is residual at every sample would then
    survive at the sample where the others happen to be small.  The envelopes are
    rebuilt from the treated samples, because the sample that "drives" a residual
    component is itself an accident of round-off.
    """
    from sbeam.results.section_envelope import (
        build_monitor_envelope, build_section_envelope,
    )

    steps = r.steps
    if not steps:
        return r
    disp_scale = _scale6(s.displacements for s in steps)
    load_scale = _scale6(getattr(s, f) for s in steps for f in _STEP_LOAD_VECTORS)
    trim_scale = _peak(v for s in steps for v in s.trim_vars.values())
    bar_scale = _record_scales((s.bar_forces for s in steps), BarForce)
    rod_scale = _record_scales((s.rod_forces for s in steps), RodForce)
    monitor_scale = _monitor_scale(s.monitor_loads for s in steps)
    section_scales = _section_scales(s.section_loads for s in steps)
    closure_scale = _closure_scale(
        (getattr(s, f) for s in steps for f in _STEP_LOAD_VECTORS),
        [monitor_scale[1], section_scales[0][1], *(s.My_aero for s in steps)])
    closure_scale = (max(closure_scale[0], _peak(s.Fz_aero for s in steps)), closure_scale[1])

    quiet_steps = [
        replace(
            s,
            trim_vars={k: _quiet_scalar(v, trim_scale) for k, v in s.trim_vars.items()},
            displacements=quiet6(s.displacements, disp_scale),
            bar_forces=_quiet_records(s.bar_forces, BarForce, bar_scale),
            rod_forces=_quiet_records(s.rod_forces, RodForce, rod_scale),
            closure=quiet6(s.closure, closure_scale),
            Fz_aero=_quiet_scalar(s.Fz_aero, closure_scale[0]),
            My_aero=_quiet_scalar(s.My_aero, closure_scale[1]),
            monitor_loads=_quiet_monitors(s.monitor_loads, monitor_scale),
            section_loads=_quiet_sections(s.section_loads, section_scales),
            **{f: quiet6(getattr(s, f), load_scale) for f in _STEP_LOAD_VECTORS},
        )
        for s in steps]
    out = replace(r, steps=quiet_steps)
    if r.section_envelope is not None:
        out.section_envelope = build_section_envelope(out)
    if r.monitor_envelope is not None:
        out.monitor_envelope = build_monitor_envelope(out)
    return out


_Result = TypeVar("_Result", Sol101Result, Sol103Result, Sol144TrimResult,
                  Sol144DivergResult, ManeuverResult)


def quiet(result: _Result) -> _Result:
    """A copy of ``result`` in which every round-off residual is zero.

    Called by every writer before it formats a number.  The argument is not
    modified; arrays that are not treated are shared with it.  Applying it twice
    gives the same result as applying it once.

    Raises:
        TypeError: for a result class this module has no rule for.  A new result
            class is given a rule here before it is written.
    """
    return cast(_Result, _quiet_any(result))


def _quiet_any(result: object) -> object:
    if isinstance(result, Sol144TrimResult):
        return _quiet_trim(result)
    if isinstance(result, ManeuverResult):
        return _quiet_maneuver(result)
    if isinstance(result, Sol101Result):
        return _quiet_sol101(result)
    if isinstance(result, Sol103Result):
        return _quiet_sol103(result)
    if isinstance(result, Sol144DivergResult):
        return _quiet_diverg(result)
    raise TypeError(
        f"quiet: no round-off rule for {type(result).__name__}; add one in "
        f"sbeam/results/noise.py before writing it")


def unclassified_fields() -> dict[str, list[str]]:
    """Result fields in neither ``TREATED`` nor ``UNTREATED``, or in both (guard test)."""
    bad: dict[str, list[str]] = {}
    for cls in sorted(set(TREATED) | set(UNTREATED), key=lambda c: c.__name__):
        assert is_dataclass(cls)
        names = {f.name for f in fields(cls)}
        treated, untreated = set(TREATED.get(cls, ())), set(UNTREATED.get(cls, {}))
        wrong = (names - treated - untreated) | (treated & untreated) | (
            (treated | untreated) - names)
        if wrong:
            bad[cls.__name__] = sorted(wrong)
    return bad
