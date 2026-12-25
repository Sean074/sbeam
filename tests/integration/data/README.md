# Reference data of the integration tests

| File | What it is | Source |
|---|---|---|
| `bah_plane_qhh.op4` | The generalized aerodynamic force matrices `QHH` that MSC.NASTRAN wrote for the BAH wing with a tail: 30 complex 10 × 10 blocks, Mach 0 and 0.2, k = 0.001 to 10 | `models/aero/bah_plane/bah_plane_qhh.op4` of the pyNastran repository (github.com/SteveDoyle2/pyNastran, BSD-3-Clause), unedited |

The file is read by `TestV29BahPlaneQhh` in `tests/integration/test_verification.py`
against `bdf/v29_bah_plane_qhh.bdf`. Its blocks are in MSC's order: for each `MKAERO1`
card in turn, every Mach of the card, and for each Mach the card's k values.
