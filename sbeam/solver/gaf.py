"""Generalized aerodynamic forces Q_hh(M, k) over the MKAERO1 table (#12).

Design note: ``docs/25_notes/matrix_gaf_export.md``.  One mode set Φ (the one MODEXP
exports) projects the aerodynamic stiffness at every (Mach, k) pair:

    Q_hh(M, k) = Φ_gᵀ · Q_gg(M, k) · Φ_g,     Q_gg = G_loadᵀ S A⁻¹(M, k) D G_slope

(``docs/20_theory/01_aeroelastics_theory.md``, the GAF derivation).  q·Q_hh adds to the
right-hand side, (K − q·Q)u = f: the −q·A of [FLAPS-UM-2-3-4] Eq. 2.2.5 with A = Q_hh,
no sign change and no transpose.  The reduced frequency is k = ω·REFC/(2V) with REFC from
the AERO card ([MSC-QRG-2024-1] p. 1118).

k = 0 is the steady vortex-lattice matrix, always computed and written first for each
Mach (D5; ZAERO adds k = 0 in the same way, [ZAERO-UM-9-2] MKAEROZ remark 8, p. 4-262).
k > 0 is the doublet-lattice matrix of ``aero/unsteady.py`` (#14, design note
``docs/25_notes/dlm_rfa_flutter_gust.md``), reached through ``qgg_at``.
"""

import warnings
from typing import Optional, Union

import numpy as np

from sbeam.aero.aero_model import AeroModel
from sbeam.aero.coupling import build_qaa
from sbeam.aero.unsteady import build_qgg_unsteady
from sbeam.model.bulk_data import BulkData
from sbeam.parser.case_control import CaseControl
from sbeam.results.results import GafBlock, GafSet
from sbeam.solver.sol144_util import AeroCache
from sbeam.types import ComplexArray, FloatArray


def gaf_request_faults(cc: CaseControl, bulk: BulkData) -> list[str]:
    """What stops the MKAERO1 table from being written, known before any solve.

    Listed by ``precheck.check_case_control`` so that a run stops before the first
    eigensolve and before any file is written.
    """
    if not bulk.mkaero1s:
        return []
    faults: list[str] = []
    for sc in cc.subcases:
        if sc.modexp_set is not None and sc.modexp_formats \
                and "OP4" not in sc.modexp_formats:
            faults.append(f"Subcase {sc.subcase_id}: the MKAERO1 table is written as QHHL "
                          "in the OP4 file, but MODEXP does not ask for OP4; add the OP4 "
                          "describer")
    faults.extend(_strip_body_faults(bulk))
    return faults


def _strip_body_faults(bulk: BulkData) -> list[str]:
    """A PSTRIP strip body has no unsteady aerodynamics: no MKAERO1 table with one."""
    strips = sorted(c.eid for c in bulk.caero1s.values() if c.pid in bulk.pstrips)
    if not strips:
        return []
    return [f"CAERO1 {strips[0]} is a PSTRIP strip body: sbeam has no unsteady "
            "aerodynamics for strip panels, so the MKAERO1 table cannot be "
            "computed for this model"]


def gaf_table(bulk: BulkData) -> list[tuple[float, float]]:
    """The (Mach, k) of every QHHL block, in block order (D5).

    Each distinct Mach in the order it first appears on the MKAERO1 cards; within a
    Mach, k = 0 first, then its k values in card and field order.
    """
    ks_of: dict[float, list[float]] = {}
    for card in bulk.mkaero1s:
        for mach in card.machs:
            ks_of.setdefault(mach, []).extend(card.ks)
    return [(mach, k) for mach, ks in ks_of.items() for k in [0.0] + ks]


def qgg_at(aero: AeroModel, k: float, refc: float) -> Union[FloatArray, ComplexArray]:
    """Aerodynamic stiffness Q_gg(M, k) on the g-set, at the Mach ``aero`` was built for.

    k = 0 is the corrected steady matrix of SOL 144 (``coupling.build_qaa``), real;
    k > 0 is the doublet-lattice matrix (``unsteady.build_qgg_unsteady``), complex.
    ``refc`` is the AERO REFC that k is referred to.
    """
    if k == 0.0:
        return build_qaa(aero, aero.require_g_load(), aero.require_g_slope())
    return build_qgg_unsteady(aero, k, refc)


def _correction_lines(bulk: BulkData) -> list[str]:
    """One line per correction card ``build_aero_model`` applies, with the Mach it is from."""
    lines = [f"WKK {c.sid} on CAERO1 {c.caero_eid} (weights, no Mach)"
             for _, c in sorted(bulk.wkks.items())]
    lines += [f"AECORR {c.sid} {c.method} on CAERO1 {c.caero_eid}, ratio formed at "
              f"Mach {c.mach:g}" for _, c in sorted(bulk.aecorrs.items())]
    return lines


def _warn_k_limit(bulk: BulkData, aero: AeroModel, refc: float,
                  k_max: Optional[float] = None, source: str = "MKAERO1") -> None:
    """k should stay below REFC/(4Δx) ([MSC-QRG-2024-1] MKAERO1 remark 5, p. 2257).

    ``k_max`` defaults to the largest k of the MKAERO1 table; SOL 146 gives the reduced
    frequency of its highest analysis frequency and names itself in ``source``.
    """
    if k_max is None:
        k_max = max((k for card in bulk.mkaero1s for k in card.ks), default=0.0)
    dx_of: dict[int, float] = {}
    for box in aero.boxes:
        # streamwise length of the box: corners are root-LE, tip-LE, tip-TE, root-TE
        # (AeroBox.chord is the local chord of the whole panel, not of the box)
        c = box.corners
        dx = 0.5 * float((c[3][0] - c[0][0]) + (c[2][0] - c[1][0]))
        dx_of[box.caero_eid] = max(dx_of.get(box.caero_eid, 0.0), dx)
    for eid, dx in sorted(dx_of.items()):
        limit = refc / (4.0 * dx)
        if k_max > limit:
            warnings.warn(
                f"{source}: the largest reduced frequency {k_max:g} is above REFC/(4·Δx) = "
                f"{limit:.4g} for CAERO1 {eid} (largest box chord {dx:.4g}); MSC advises "
                "k below a quarter of the boxes on a chord (QRG p.2257 remark 5)",
                UserWarning, stacklevel=3)


#: The one owner of the doublet-lattice frequency limit; SOL 146 calls it too (#16)
warn_k_limit = _warn_k_limit


def build_gaf_set(bulk: BulkData, grid_index: dict[int, int], phi_g: FloatArray,
                  aero_cache: Optional[AeroCache] = None) -> GafSet:
    """Q_hh(M, k) for every block of the MKAERO1 table, on the g-set modes ``phi_g``.

    ``phi_g`` is (6·n_grids, n_modes): the expanded modes, dependent DOFs included and
    constrained DOFs zero, so Φ_gᵀ Q_gg Φ_g equals the a-set product Φ_aᵀ Q_aa Φ_a.
    It is used for every Mach as given; nothing here solves or rescales a mode.
    """
    if bulk.aero is None or not bulk.mkaero1s:
        raise ValueError("build_gaf_set: the deck has no AERO and MKAERO1 cards")
    phi_g = np.asarray(phi_g, dtype=float)
    if phi_g.ndim != 2 or phi_g.shape[0] != 6 * len(grid_index):
        raise ValueError(f"build_gaf_set: phi_g must have {6 * len(grid_index)} rows "
                         f"(six per grid); got shape {phi_g.shape}")
    for fault in _strip_body_faults(bulk):
        # also what makes _correction_lines true: with no strip body, every WKK and
        # AECORR card of the deck is on a lattice panel and build_aero_model applies it
        raise ValueError(f"build_gaf_set: {fault}")
    table = gaf_table(bulk)
    cache = aero_cache if aero_cache is not None else AeroCache(bulk, grid_index)
    _warn_k_limit(bulk, cache.get(table[0][0]), bulk.aero.refc)

    correction_lines = _correction_lines(bulk)
    blocks: list[GafBlock] = []
    for mach, k in table:
        q_gg = qgg_at(cache.get(mach), k, bulk.aero.refc)
        q_hh: ComplexArray = np.asarray(phi_g.T @ q_gg @ phi_g, dtype=np.complex128)
        blocks.append(GafBlock(mach=mach, k=k, q_hh=q_hh))
    return GafSet(refc=bulk.aero.refc, blocks=blocks,
                  corrections={mach: list(correction_lines) for mach, _ in table})
