"""Cards of the flutter solution, SOL 145 by the PK method (#149).

Layouts are MSC's (MSC Nastran 2024.1 Quick Reference Guide; printed pages are given
with each card).  Design note: ``docs/25_notes/flutter_sol145_pk.md``.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass
class Flfact:
    """FLFACT (QRG p. 1817): a list of density ratios, Mach numbers or velocities.

    The factors are kept in the order given, which is the order of the looping
    (remark 3).  The ``THRU`` form is expanded by the parser (remark 4).
    """
    sid: int
    factors: list[float]


@dataclass
class Flutter:
    """FLUTTER (QRG p. 1832): the flutter method and its three FLFACT lists.

    sbeam has ``METHOD = PK`` only.  ``IMETH`` is blank or ``L``: sbeam evaluates the
    aerodynamics at each iterated reduced frequency and interpolates nothing.
    """
    sid: int
    method: str
    dens: int          # FLFACT of density ratios (density = ratio × AERO RHOREF, remark 2)
    mach: int          # FLFACT of Mach numbers
    vel: int           # FLFACT of velocities
    nvalue: int | None = None     # number of roots printed, from the first; all when blank
    eps: float = 1.0e-3           # convergence on k (remark 4)
