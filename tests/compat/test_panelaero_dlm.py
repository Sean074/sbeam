"""G3 (#14): the doublet-lattice increment, element by element, against DLR PanelAero.

PanelAero ([PANELAERO], BSD-3-Clause; test-only dependency, the ``compat`` extra) is an
independent doublet-lattice program.  Its ``DLM.calc_Ajj`` returns the same quantity as
``dlm.kernel_matrix(..., remove_steady=True)``: the normalwash matrix less its k = 0
value, in ΔCp units, with ω/U as the frequency.  The cases cover what Blair's benchmark
does not: sweep and taper, a tail in a plane above the wing, a fin, and dihedral.
"""
import warnings

import numpy as np
import pytest

pytest.importorskip("panelaero")
from panelaero import DLM  # noqa: E402

from sbeam.aero import dlm  # noqa: E402
from sbeam.aero.panel import mesh_caero1  # noqa: E402
from sbeam.parser.bdf_reader import _read_cards  # noqa: E402

CASES = {
    "swept tapered wing": [
        "CAERO1,100,1,0,6,4,,,1", "+,0.,0.,0.,3.,2.,8.,0.,1.5",
        "CAERO1,200,1,0,6,4,,,1", "+,2.,-8.,0.,1.5,0.,0.,0.,3."],
    "wing, raised tail and fin": [
        "CAERO1,100,1,0,5,3,,,1", "+,0.,0.,0.,3.,1.,6.,0.,2.",
        "CAERO1,200,1,0,5,3,,,1", "+,1.,-6.,0.,2.,0.,0.,0.,3.",
        "CAERO1,300,1,0,3,2,,,1", "+,9.,0.,.7,1.5,9.5,2.5,.7,1.",
        "CAERO1,400,1,0,3,2,,,1", "+,9.5,-2.5,.7,1.,9.,0.,.7,1.5",
        "CAERO1,500,1,0,3,2,,,1", "+,8.5,0.,.7,2.,9.5,0.,3.,1.2"],
    "dihedral wing": [
        "CAERO1,100,1,0,5,3,,,1", "+,0.,0.,0.,3.,1.,6.,1.,2.",
        "CAERO1,200,1,0,5,3,,,1", "+,1.,-6.,1.,2.,0.,0.,0.,3."],
}


def _mesh(cards):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        bulk = _read_cards(["PAERO1,1"] + cards)
        boxes = []
        for eid in sorted(bulk.caero1s):
            boxes += mesh_caero1(bulk.caero1s[eid], bulk.paero1s[1], bulk.aefacts,
                                 bulk.cord2rs, start_k=len(boxes))
    return boxes


def _aerogrid(boxes):
    """PanelAero's box description, from sbeam's own box geometry: the ¼-chord line ends
    (P1, P3), its middle (l), the ¾-chord control point (j) and the box chord."""
    return {
        "n": len(boxes),
        "offset_j": np.array([b.colloc for b in boxes]),
        "offset_P1": np.array([b.bound_a for b in boxes]),
        "offset_P3": np.array([b.bound_b for b in boxes]),
        "offset_l": np.array([b.force_point for b in boxes]),
        "l": dlm.box_chords(boxes),
        "N": np.array([b.normal for b in boxes]),
    }


@pytest.mark.parametrize("case", sorted(CASES))
@pytest.mark.parametrize("mach", [0.0, 0.5, 0.8])
@pytest.mark.parametrize("k_len", [0.1, 1.0, 2.0])
def test_increment_equals_panelaero(case, mach, k_len):
    boxes = _mesh(CASES[case])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ref = DLM.calc_Ajj(_aerogrid(boxes), mach, k_len, method="parabolic")
    got = dlm.kernel_matrix(boxes, mach, k_len, remove_steady=True)
    scale = np.abs(ref).max()
    assert scale > 0.0
    assert np.abs(got - ref).max() <= 1e-6 * scale


def test_the_cases_are_not_all_in_one_plane():
    """The comparison would prove nothing about the out-of-plane terms otherwise."""
    boxes = _mesh(CASES["wing, raised tail and fin"])
    normals = {tuple(np.round(np.abs(b.normal), 6)) for b in boxes}
    assert (0.0, 0.0, 1.0) in normals and (0.0, 1.0, 0.0) in normals
    assert len({round(float(b.colloc[2]), 6) for b in boxes if abs(b.normal[2]) > 0.9}) == 2
