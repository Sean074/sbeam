"""Rational-function fit of the generalized aerodynamic forces, and the state space (#147).

Design note ``docs/25_notes/rfa_state_space.md``; equations in
``docs/20_theory/06_rational_function_fit.md``.  Roger's form as ZAERO writes it
([ZAERO-TM-9-2] Eq. 8.5 p. 8-2 with Eq. 8.11 p. 8-4), with p = s·b/V and b = REFC/2:

    Q(p) = A0 + A1·p + A2·p² + Σn En·p/(p + βn),      βn > 0, real coefficients

``A0 = Q(0)`` always, because a fitted A0 puts an aerodynamic spring on a free rigid mode
(the note's F1); the damping slope at k → 0 is matched to the doublet lattice at
k = ``SLOPE_K`` unless the card says no ([ZAERO-TM-9-2] Eq. 8.14 p. 8-6).

Nothing here integrates in time or solves flutter: ``state_space`` assembles the matrices
a consumer integrates, at one flight speed and dynamic pressure.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Optional, Sequence, Union

import numpy as np

from sbeam.aero.aero_model import AeroModel
from sbeam.aero.unsteady import gust_incidence, pressure_operator
from sbeam.assembly.mass_matrix import assemble_global_mass
from sbeam.assembly.reduction import reduce_to_aset
from sbeam.assembly.stiffness import assemble_global_stiffness
from sbeam.model.bulk_data import BulkData
from sbeam.parser.case_control import CaseControl, SubcaseControl
from sbeam.results.results import RfaFit, RfaSet, RfaTerm
from sbeam.solver.gaf import gaf_table
from sbeam.solver.sol144_util import AeroCache
from sbeam.types import ComplexArray, FloatArray

Floats = Union[Sequence[float], FloatArray]

#: Reduced frequency at which sbeam evaluates the damping slope Im Q(k)/k (note D1)
SLOPE_K = 1.0e-3
#: A fit error above this fraction of a matrix's largest element warns (note D6)
FIT_WARN = 0.05
#: A monitor load whose own row is fitted worse than this fraction of its largest value
#: warns (#151): the tolerance of the design note's gate on loads (G7, 2 %).  The
#: matrix-wide measure does not see a load that is small in the matrix: on a wing with a
#: tail the tail's rows are 2.6 to 4.9 % out at the default roots (its loads 5 to 6 %
#: from SOL 146) with the matrices at 0.3 and 1.0 %.
LOAD_FIT_WARN = 0.02
#: A slope error above this fraction warns when the slope constraint is on
SLOPE_WARN = 0.01
#: Condition number of the least-squares columns (each scaled to unit length) above which
#: the roots are refused.  ZAERO's roots on a twelve-point table to k = 1 give 1.4e2 with
#: 4 roots and 8e6 with 12; roots far outside the table (50 to 400, or 1e-9 to 1e-7) give
#: 4e10 and more, lag matrices of 1e10 times Q and an unstable state matrix.
COND_LIMIT = 1.0e9


def default_roots(n_lag: int, k_max: float) -> FloatArray:
    """ZAERO's default lag roots, as positive β ([ZAERO-TM-9-2] Eq. 8.6 p. 8-3):
    ``β_i = 1.7·k_max·(i/(N_lag + 1))²``."""
    if n_lag < 1:
        raise ValueError(f"default_roots: n_lag = {n_lag} must be >= 1")
    if k_max <= 0.0:
        raise ValueError(f"default_roots: k_max = {k_max} must be > 0")
    i = np.arange(1, n_lag + 1, dtype=float)
    return np.asarray(1.7 * k_max * (i / (n_lag + 1.0)) ** 2, dtype=float)


def _basis(ks: FloatArray, roots: FloatArray, with_a2: bool) -> ComplexArray:
    """Columns 1, ik, (ik)², ik/(ik + β_n) at each k: (n_k, n_basis)."""
    ik = 1j * np.asarray(ks, dtype=float)
    cols = [np.ones_like(ik), ik]
    if with_a2:
        cols.append(ik ** 2)
    cols += [ik / (ik + b) for b in roots]
    return np.asarray(np.array(cols).T, dtype=np.complex128)


def fit_roger(ks: Floats, q: ComplexArray, roots: Floats,
              slope: Optional[tuple[float, FloatArray]] = None,
              with_a2: bool = True, fix_a0: bool = True) -> RfaTerm:
    """Least-squares Roger fit of ``q[i]`` = Q(i·ks[i]), any trailing shape.

    ``ks[0]`` must be 0 and ``q[0]`` real: it is A0 (``fix_a0`` False frees A0 and exists
    only so that a test can show what the constraint removes).  ``slope`` is
    ``(k1, Im Q(k1)/k1)``: the constraint ``A1 + Σ En·βn/(k1² + βn²) = slope``
    ([ZAERO-TM-9-2] Eq. 8.14 p. 8-6), which eliminates A1.  ``with_a2`` False sets A2 = 0
    (the gust column, [ZAERO-TM-9-2] p. 10-5).  Each element is an independent real
    least-squares problem on the real and imaginary parts at the k > 0 of the table.
    """
    k_arr = np.asarray(ks, dtype=float)
    beta = np.asarray(roots, dtype=float)
    q_arr = np.asarray(q, dtype=np.complex128)
    if k_arr.ndim != 1 or q_arr.shape[0] != len(k_arr):
        raise ValueError(f"fit_roger: {len(k_arr)} reduced frequencies for q of shape "
                         f"{q_arr.shape}")
    if len(k_arr) < 2 or k_arr[0] != 0.0 or np.any(k_arr[1:] <= 0.0):
        raise ValueError("fit_roger: ks must start with 0 and be positive after it")
    if len(set(k_arr.tolist())) != len(k_arr):
        raise ValueError("fit_roger: a reduced frequency is repeated")
    if beta.ndim != 1 or len(beta) == 0 or np.any(beta <= 0.0):
        raise ValueError(f"fit_roger: lag roots must be > 0, got {beta.tolist()}")
    if len(set(beta.tolist())) != len(beta):
        raise ValueError(f"fit_roger: two lag roots are equal ({beta.tolist()}); their "
                         "terms cannot be told apart")
    if fix_a0 and float(np.abs(q_arr[0].imag).max(initial=0.0)) > 0.0:
        raise ValueError("fit_roger: Q(0) must be real")

    shape = q_arr.shape[1:]
    y = q_arr.reshape(len(k_arr), -1).copy()
    phi = _basis(k_arr, beta, with_a2)
    n_basis = phi.shape[1]
    lag0 = n_basis - len(beta)
    coef = np.zeros((n_basis, y.shape[1]))
    free = list(range(n_basis))
    if fix_a0:
        coef[0] = y[0].real
        y = y - coef[0][None, :]
        free.remove(0)
        rows = slice(1, None)                    # k = 0 is met exactly: not an equation
    else:
        rows = slice(0, None)
    weights: Optional[FloatArray] = None
    target: Optional[FloatArray] = None
    if slope is not None:
        k1, value = slope
        if k1 <= 0.0:
            raise ValueError(f"fit_roger: the slope's reduced frequency {k1} must be > 0")
        target = np.asarray(value, dtype=float).reshape(-1)
        if target.shape[0] != y.shape[1]:
            raise ValueError("fit_roger: the slope does not have the shape of Q")
        weights = beta / (k1 ** 2 + beta ** 2)
        y = y - np.outer(phi[:, 1], target)
        phi = phi.copy()
        for n in range(len(beta)):
            phi[:, lag0 + n] = phi[:, lag0 + n] - weights[n] * phi[:, 1]
        free.remove(1)
    n_eq = 2 * len(k_arr[rows])
    if n_eq < len(free):
        raise ValueError(f"fit_roger: {len(k_arr[rows])} reduced frequencies give {n_eq} "
                         f"equations for {len(free)} unknowns of each element; give more "
                         "reduced frequencies or fewer lag roots")
    a = phi[rows][:, free]
    lhs = np.vstack([a.real, a.imag])
    rhs = np.vstack([y[rows].real, y[rows].imag])
    norms = np.linalg.norm(lhs, axis=0)
    sing = np.linalg.svd(lhs / np.where(norms > 0.0, norms, 1.0), compute_uv=False)
    if not np.all(norms > 0.0) or sing[-1] * COND_LIMIT < sing[0]:
        raise ValueError(
            f"fit_roger: the lag roots {beta.tolist()} cannot be told apart on reduced "
            f"frequencies {float(k_arr[1]):g} to {float(k_arr[-1]):g} (condition number "
            f"{'infinite' if sing[-1] == 0.0 else format(sing[0] / sing[-1], '.1e')}, limit "
            f"{COND_LIMIT:.0e}); place the roots inside the range of the table")
    coef[free] = np.linalg.lstsq(lhs, rhs, rcond=None)[0]
    if weights is not None and target is not None:
        coef[1] = target - weights @ coef[lag0:]

    a2 = coef[2] if with_a2 else np.zeros(y.shape[1])
    term = RfaTerm(a0=coef[0].reshape(shape), a1=coef[1].reshape(shape),
                   a2=a2.reshape(shape),
                   e=coef[lag0:].reshape((len(beta),) + shape), fit_error=0.0)
    scale = float(np.abs(q_arr).max(initial=0.0))
    if scale > 0.0 and len(shape) > 0:
        worst = np.abs(evaluate(term, k_arr, beta) - q_arr).max(axis=0)
        term.fit_error = float(worst.max()) / scale
        term.worst_element = tuple(int(i) + 1 for i in
                                   np.unravel_index(int(worst.argmax()), shape))
    return term


def evaluate(term: RfaTerm, ks: Floats, roots: Floats) -> ComplexArray:
    """The fitted Q at each k of ``ks``: (n_k, …)."""
    ik = 1j * np.asarray(ks, dtype=float)
    out = (term.a0[None] + ik.reshape((-1,) + (1,) * term.a0.ndim) * term.a1[None]
           + (ik ** 2).reshape((-1,) + (1,) * term.a0.ndim) * term.a2[None])
    for n, b in enumerate(np.asarray(roots, dtype=float)):
        out = out + (ik / (ik + b)).reshape((-1,) + (1,) * term.a0.ndim) * term.e[n][None]
    return np.asarray(out, dtype=np.complex128)


def low_frequency_slope(term: RfaTerm, roots: Floats) -> FloatArray:
    """d Im Q / dk of the fit at k = 0: ``A1 + Σ En/βn``."""
    out = term.a1.copy()
    for n, b in enumerate(np.asarray(roots, dtype=float)):
        out = out + term.e[n] / b
    return np.asarray(out, dtype=float)


# ---------------------------------------------------------------------------
# The fit of a deck's MKAERO1 table on one mode set
# ---------------------------------------------------------------------------

@dataclass
class _Operators:
    w_h: FloatArray                # (n_h, n_box): pressure → generalized force
    slope_h: FloatArray            # (n_box, n_h)
    plunge_h: FloatArray
    a_aero: Optional[FloatArray]   # (n_channel, n_box) or None when no monitor is defined
    zones: list[tuple[int, FloatArray, float]]   # CAERO1 id, box mask, x_ref


def _zones(aero: AeroModel) -> list[tuple[int, FloatArray, float]]:
    """One gust input per CAERO1 (note Q4): its boxes and the mean x of their ¾-chord
    control points, about which its gust column is fitted."""
    ids = sorted({box.caero_eid for box in aero.boxes})
    out: list[tuple[int, FloatArray, float]] = []
    for eid in ids:
        mask = np.array([1.0 if box.caero_eid == eid else 0.0 for box in aero.boxes])
        xs = [float(box.colloc[0]) for box in aero.boxes if box.caero_eid == eid]
        out.append((eid, mask, float(np.mean(xs))))
    return out


def _q_at(aero: AeroModel, ops: _Operators, k: float, refc: float,
          direction: FloatArray) -> tuple[ComplexArray, ComplexArray,
                                          Optional[ComplexArray], Optional[ComplexArray]]:
    """Q_hh, Q_hg (one column per zone), and the monitor-load rows Q_lh, Q_lg at one k."""
    p_op = pressure_operator(aero, k, refc)
    cp_h = p_op @ (ops.slope_h - 1j * (2.0 * k / refc) * ops.plunge_h)
    cp_g = np.array([p_op @ (mask * gust_incidence(aero, 2.0 * k / refc, direction, x_ref))
                     for _eid, mask, x_ref in ops.zones]).T          # (n_box, n_zone)
    q_lh = None if ops.a_aero is None else ops.a_aero @ cp_h
    q_lg = None if ops.a_aero is None else ops.a_aero @ cp_g
    return ops.w_h @ cp_h, ops.w_h @ cp_g, q_lh, q_lg


def rfa_request_faults(cc: CaseControl, bulk: BulkData) -> list[str]:
    """What stops an RFAFIT card from being acted on, known before any solve."""
    card = bulk.rfafit
    if card is None:
        return []
    if cc.sol != 103:
        return [f"RFAFIT: the fit is written with the modal model of SOL 103 (MODEXP); "
                f"SOL {cc.sol} would not act on the card"]
    faults: list[str] = []
    if not bulk.mkaero1s:
        return ["RFAFIT: the deck has no MKAERO1 table; the fit is made on its reduced "
                "frequencies"]
    if not any(sc.modexp_set is not None for sc in cc.subcases):
        faults.append("RFAFIT: no subcase has a MODEXP request; the fit is written with "
                      "the modal model, so without one the card would not be acted on")
    for mach, ks in _table_by_mach(bulk).items():
        n_roots = len(card.roots) if card.roots else card.nlag
        for what, unknowns in (("NLAG", n_roots + (1 if card.slope else 2)),
                               ("NGUST", card.ngust + 1)):
            if 2 * (len(ks) - 1) < unknowns:
                faults.append(
                    f"RFAFIT: Mach {mach:g} has {len(ks) - 1} reduced frequencies on "
                    f"MKAERO1, {2 * (len(ks) - 1)} equations for {unknowns} unknowns of "
                    f"each element ({what}); list more reduced frequencies or fewer roots")
    return faults


def _table_by_mach(bulk: BulkData) -> dict[float, list[float]]:
    out: dict[float, list[float]] = {}
    for mach, k in gaf_table(bulk):
        out.setdefault(mach, []).append(k)
    return out


def build_rfa_set(bulk: BulkData, grid_index: dict[int, int], sc: SubcaseControl,
                  phi_g: FloatArray, aero_cache: Optional[AeroCache] = None) -> RfaSet:
    """Fit the MKAERO1 table of the deck on the modes ``phi_g``, as RFAFIT asks.

    Per Mach: Q_hh, one gust column per CAERO1 about its own reference point, and, when
    the deck defines monitor points or section cuts, the aerodynamic part of each of
    their loads; all on the same lag roots.  ``sc`` gives the SPC set of the modes.
    """
    from sbeam.solver.sol146 import (
        gust_frame, load_operators, reaction_operator, rigid_modes,
    )
    card = bulk.rfafit
    if card is None or bulk.aero is None or not bulk.mkaero1s:
        raise ValueError("build_rfa_set: the deck needs RFAFIT, AERO and MKAERO1 cards")
    refc = bulk.aero.refc
    phi = np.asarray(phi_g, dtype=float)
    if phi.ndim != 2 or phi.shape[0] != 6 * len(grid_index):
        raise ValueError(f"build_rfa_set: phi_g must have {6 * len(grid_index)} rows; got "
                         f"shape {phi.shape}")
    direction, _x_origin = gust_frame(bulk)
    cache = aero_cache if aero_cache is not None else AeroCache(bulk, grid_index)

    fits: list[RfaFit] = []
    channels = None
    a_mass: Optional[FloatArray] = None
    lg_force: Optional[FloatArray] = None
    for mach, ks in _table_by_mach(bulk).items():
        aero = cache.get(mach)
        g_load = aero.require_g_load()
        a_aero: Optional[FloatArray] = None
        if bulk.monpnt1s or bulk.monpnt3s or bulk.monsects:
            load_ops = load_operators(bulk, aero, grid_index)
            if lg_force is None:
                red = reduce_to_aset(bulk, grid_index, sc.spc_sid)
                k_gg = assemble_global_stiffness(bulk)
                m_gg = assemble_global_mass(bulk, sc.massset_sid)
                n_rigid = int(rigid_modes(bulk, grid_index, phi).sum())
                reaction = reaction_operator(bulk, grid_index, red, k_gg, m_gg,
                                             load_ops.from_grid, n_rigid)
                a_mass = np.asarray((load_ops.from_grid + reaction) @ (m_gg @ phi))
                channels = load_ops.channels
                lg_force = load_ops.from_grid + reaction
            a_aero = lg_force @ g_load.T @ aero.skj + load_ops.from_box @ aero.skj
        ops = _Operators(w_h=(g_load @ phi).T @ aero.skj,
                         slope_h=aero.require_g_slope() @ phi,
                         plunge_h=aero.require_g_cp() @ phi, a_aero=a_aero,
                         zones=_zones(aero))
        roots = (np.asarray(card.roots, dtype=float) if card.roots
                 else default_roots(card.nlag, max(ks)))
        gust_roots = default_roots(card.ngust, max(ks))
        table = [_q_at(aero, ops, k, refc, direction) for k in ks]
        at_slope = _q_at(aero, ops, SLOPE_K, refc, direction)

        def fit(i: int, gust: bool) -> Optional[RfaTerm]:
            if table[0][i] is None:
                return None
            q = np.array([row[i] for row in table])
            q[0] = q[0].real              # the steady block: imaginary part is round-off
            slope = None
            if card.slope and not gust:
                slope = (SLOPE_K, np.asarray(at_slope[i]).imag / SLOPE_K)
            term = fit_roger(ks, q, gust_roots if gust else roots, slope=slope,
                             with_a2=not gust)
            if not gust:
                ref = np.asarray(at_slope[i]).imag / SLOPE_K
                scale = float(np.abs(ref).max(initial=0.0))
                term.slope_error = 0.0 if scale == 0.0 else float(
                    np.abs(low_frequency_slope(term, roots) - ref).max()) / scale
            if i >= 2:                    # a load matrix: one row per monitor load
                used = gust_roots if gust else roots
                miss = np.abs(evaluate(term, ks, used) - q).max(axis=(0, 2))
                size = np.abs(q).max(axis=(0, 2))
                loaded = size > 1.0e-9 * float(size.max(initial=0.0))
                term.row_error = np.where(loaded, miss / np.where(loaded, size, 1.0), 0.0)
            return term

        hh, hg, lh, lg = fit(0, False), fit(1, True), fit(2, False), fit(3, True)
        assert hh is not None and hg is not None
        fits.append(RfaFit(mach=mach, ks=list(ks), roots=roots, gust_roots=gust_roots, hh=hh, hg=hg, lh=lh, lg=lg,
                           zone_ids=[z[0] for z in ops.zones],
                           zone_x_ref=[z[2] for z in ops.zones]))
        for name, term in (("Q_hh", hh), ("Q_hg", hg), ("Q_lh", lh), ("Q_lg", lg)):
            if term is None:
                continue
            if term.fit_error > FIT_WARN:
                warnings.warn(
                    f"RFAFIT, Mach {mach:g}: the fit of {name} is {100 * term.fit_error:.1f} "
                    f"% of its largest element away from the table, worst at element "
                    f"{term.worst_element} (limit {100 * FIT_WARN:g} %); use more lag "
                    "roots, or roots placed for this table", UserWarning, stacklevel=2)
            if term.row_error is not None and channels is not None:
                poor = [(ch.tag, float(e)) for ch, e in zip(channels, term.row_error)
                        if e > LOAD_FIT_WARN]
                if poor:
                    count, which = ((card.ngust, "NGUST") if name == "Q_lg"
                                    else (len(roots), "NLAG"))
                    worst = max(poor, key=lambda t: t[1])
                    warnings.warn(
                        f"RFAFIT, Mach {mach:g}: {len(poor)} monitor load"
                        f"{'s are' if len(poor) > 1 else ' is'} fitted more than "
                        f"{100 * LOAD_FIT_WARN:g} % of the load's own largest value away "
                        f"from the table in {name} ({', '.join(t for t, _e in poor)}; "
                        f"worst {worst[0]} at {100 * worst[1]:.1f} %) with {which} = "
                        f"{count}: raise {which}. Surfaces in tandem need more roots "
                        "than a single surface", UserWarning, stacklevel=2)
            if card.slope and term.slope_error > SLOPE_WARN:
                warnings.warn(
                    f"RFAFIT, Mach {mach:g}: the damping slope of {name} at k = 0 is "
                    f"{100 * term.slope_error:.1f} % from the doublet lattice (limit "
                    f"{100 * SLOPE_WARN:g} %): a lag root below k = {SLOPE_K:g} undoes the "
                    "constraint, which is imposed there", UserWarning, stacklevel=2)
    return RfaSet(refc=refc, slope=card.slope, direction=direction, fits=fits,
                  channels=channels or [], a_mass=a_mass)


# ---------------------------------------------------------------------------
# The state space at one flight point
# ---------------------------------------------------------------------------

@dataclass
class StateSpace:
    """ẋ = A·x + B·u, y = C·x + D·u at one speed and dynamic pressure.

    States: ξ (n_h), ξ̇ (n_h), the lag states of the modes x_1 … x_N (n_h each), the lag
    states of the gust xg_1 … xg_NG (n_zone each, on the gust roots).  Inputs: the gust angle w = w_g/V at
    each zone's reference point (n_zone), its rate ẇ (n_zone), a generalized force
    (n_h).  Outputs: ξ̈ (n_h), then the monitor loads in ``channels`` order.
    """
    a: FloatArray
    b: FloatArray
    c: FloatArray
    d: FloatArray
    n_modes: int
    n_lag: int
    n_gust_lag: int
    n_zone: int


def state_space(fit: RfaFit, refc: float, m_hh: FloatArray, k_hh: FloatArray,
                velocity: float, q: float, b_hh: Optional[FloatArray] = None,
                a_mass: Optional[FloatArray] = None) -> StateSpace:
    """The aeroelastic state space of one fit ([ZAERO-TM-9-2] Eq. 8.16 to 8.23 p. 8-7, 8-8).

    ``M̄·ξ̈ + (B − q(b/V)A1)·ξ̇ + (K − q·A0)·ξ = q·ΣEn·xn + f_gust + f``,
    ``M̄ = M − q(b/V)²·A2``, ``ẋn = ξ̇ − (V/b)·βn·xn``; the gust force is
    ``q·[A0g·w + (b/V)·A1g·ẇ + ΣEng·xgn]`` with ``ẋgn = ẇ − (V/b)·βgn·xgn`` on the
    gust roots ``fit.gust_roots``.
    ``m_hh``, ``k_hh``, ``b_hh`` are the generalized mass, stiffness and damping (full
    matrices); ``a_mass`` is the inertia operator of the monitor loads (``RfaSet.a_mass``),
    needed when the fit has monitor rows.
    """
    if velocity <= 0.0:
        raise ValueError(f"state_space: velocity = {velocity} must be > 0")
    if q < 0.0:
        raise ValueError(f"state_space: q = {q} must be >= 0")
    m = np.asarray(m_hh, dtype=float)
    k = np.asarray(k_hh, dtype=float)
    n = m.shape[0]
    damp = np.zeros((n, n)) if b_hh is None else np.asarray(b_hh, dtype=float)
    for name, mat in (("m_hh", m), ("k_hh", k), ("b_hh", damp)):
        if mat.shape != (n, n) or fit.hh.a0.shape != (n, n):
            raise ValueError(f"state_space: {name} has shape {mat.shape}; the fit is on "
                             f"{fit.hh.a0.shape[0]} modes")
    if fit.lh is not None and a_mass is None:
        raise ValueError("state_space: the fit has monitor-load rows; give a_mass")
    b = 0.5 * refc
    tau = b / velocity
    roots = np.asarray(fit.roots, dtype=float)
    groots = np.asarray(fit.gust_roots, dtype=float)
    n_lag, n_g, n_z = len(roots), len(groots), fit.hg.a0.shape[1]
    n_x = 2 * n + n_lag * n + n_g * n_z
    i_v = slice(n, 2 * n)

    def lag(j: int) -> slice:
        return slice(2 * n + j * n, 2 * n + (j + 1) * n)

    def glag(j: int) -> slice:
        return slice(2 * n + n_lag * n + j * n_z, 2 * n + n_lag * n + (j + 1) * n_z)

    m_bar = m - q * tau ** 2 * fit.hh.a2
    try:
        m_inv = np.linalg.inv(m_bar)
    except np.linalg.LinAlgError as exc:
        raise ValueError("state_space: M − q(b/V)²·A2 is singular at this flight point") \
            from exc
    a = np.zeros((n_x, n_x))
    bm = np.zeros((n_x, 2 * n_z + n))
    a[:n, i_v] = np.eye(n)
    a[i_v, :n] = -m_inv @ (k - q * fit.hh.a0)
    a[i_v, i_v] = -m_inv @ (damp - q * tau * fit.hh.a1)
    bm[i_v, :n_z] = m_inv @ (q * fit.hg.a0)
    bm[i_v, n_z:2 * n_z] = m_inv @ (q * tau * fit.hg.a1)
    bm[i_v, 2 * n_z:] = m_inv
    for j in range(n_lag):
        a[i_v, lag(j)] = m_inv @ (q * fit.hh.e[j])
        a[lag(j), i_v] = np.eye(n)
        a[lag(j), lag(j)] = -(roots[j] / tau) * np.eye(n)
    for j in range(n_g):
        a[i_v, glag(j)] = m_inv @ (q * fit.hg.e[j])
        a[glag(j), glag(j)] = -(groots[j] / tau) * np.eye(n_z)
        bm[glag(j), n_z:2 * n_z] = np.eye(n_z)

    n_ch = 0 if fit.lh is None else fit.lh.a0.shape[0]
    c = np.zeros((n + n_ch, n_x))
    d = np.zeros((n + n_ch, 2 * n_z + n))
    c[:n] = a[i_v]
    d[:n] = bm[i_v]
    if fit.lh is not None and fit.lg is not None and a_mass is not None:
        am = np.asarray(a_mass, dtype=float)
        # L = q[A0·ξ + τA1·ξ̇ + τ²A2·ξ̈ + ΣEn·xn] + q[A0g·w + τA1g·ẇ + ΣEng·xgn]
        #     − a_mass·(ξ̈ + M⁻¹B·ξ̇): the inertia and modal-damping forces of SOL 146
        acc = q * tau ** 2 * fit.lh.a2 - am
        rows = slice(n, n + n_ch)
        c[rows, :n] = q * fit.lh.a0
        c[rows, i_v] = q * tau * fit.lh.a1 - am @ np.linalg.solve(m, damp)
        for j in range(n_lag):
            c[rows, lag(j)] = q * fit.lh.e[j]
        for j in range(n_g):
            c[rows, glag(j)] = q * fit.lg.e[j]
        d[rows, :n_z] = q * fit.lg.a0
        d[rows, n_z:2 * n_z] = q * tau * fit.lg.a1
        c[rows] += acc @ a[i_v]
        d[rows] += acc @ bm[i_v]
    # note D6: a real positive root is a divergence, or the mark of a bad fit (a fitted A0
    # on a free mode, lag matrices that are large against Q).  Flutter roots are complex.
    ev = np.linalg.eigvals(a)
    real = ev[np.abs(ev.imag) <= 1.0e-9 * np.abs(ev).max(initial=1.0)].real
    if real.size and float(real.max()) > 1.0e-6 * float(np.abs(ev).max()):
        warnings.warn(
            f"state_space: the state matrix at V = {velocity:g}, q = {q:g} has a real "
            f"positive root, {float(real.max()):.3g} /s: a static divergence, or a fit "
            "that is not usable at this flight point (check the fit errors and the lag "
            "roots)", UserWarning, stacklevel=2)
    return StateSpace(a=a, b=bm, c=c, d=d, n_modes=n, n_lag=n_lag, n_gust_lag=n_g,
                      n_zone=n_z)
