"""Small real results for the writer tests.

A writer passes its result through ``sbeam.results.noise.quiet``, which has a rule per
result class and refuses any other object (#126).  So a writer test builds a real
``Sol144TrimResult`` / ``ManeuverResult`` with only the fields it is about; these helpers
fill the rest with empty values.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from sbeam.results.results import ManeuverResult, ManeuverStep, Sol144TrimResult

_EMPTY = np.zeros(0)


def trim_stub(**fields: Any) -> Sol144TrimResult:
    base: dict[str, Any] = dict(
        subcase_id=1, trim_sid=1, q=1.0, mach=0.0, trim_vars={}, displacements=_EMPTY,
        bar_forces={}, bar_stresses={}, q_aa=_EMPTY, free_dofs=[], rigid_derivs={},
        restrained_derivs={})
    return Sol144TrimResult(**{**base, **fields})


def step_stub(**fields: Any) -> ManeuverStep:
    base: dict[str, Any] = dict(
        t=0.0, trim_vars={}, displacements=_EMPTY, bar_forces={}, grid_loads=_EMPTY,
        inertial_loads=_EMPTY, net_loads=_EMPTY, closure=np.zeros(6))
    return ManeuverStep(**{**base, **fields})


def maneuver_stub(**fields: Any) -> ManeuverResult:
    base: dict[str, Any] = dict(
        subcase_id=1, mloads_sid=1, trim_sid=1, q=1.0, mach=0.0, labels=[],
        times=_EMPTY, steps=[], crit_index=0)
    return ManeuverResult(**{**base, **fields})
