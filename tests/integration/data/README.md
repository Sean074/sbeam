# Reference data of the integration tests

| File | What it is | Source |
|---|---|---|
| `bah_plane_qhh.op4` | The generalized aerodynamic force matrices `QHH` that MSC.NASTRAN wrote for the BAH wing with a tail: 30 complex 10 × 10 blocks, Mach 0 and 0.2, k = 0.001 to 10 | `models/aero/bah_plane/bah_plane_qhh.op4` of the pyNastran repository (github.com/SteveDoyle2/pyNastran, BSD-3-Clause), unedited |
| `bah_plane_flutter.f06` | The flutter pages of the f06 MSC.NASTRAN wrote for the same run: the eigenvalue table after augmentation of residual vectors (lines 494–512 of the file) and the twenty PK flutter summaries, Mach 0 and 0.2, ten points each (lines 1334–2412) | `models/aero/bah_plane/bah_plane_qhh.f06` of the same repository; those lines unedited, nothing else kept |

The file is read by `TestV29BahPlaneQhh` in `tests/integration/test_verification.py`
against `bdf/v29_bah_plane_qhh.bdf`. Its blocks are in MSC's order: for each `MKAERO1`
card in turn, every Mach of the card, and for each Mach the card's k values.

`bah_plane_flutter.f06` is read by `tests/solver/test_sol145.py` (gates G1 to G3 of
`docs/25_notes/flutter_sol145_pk.md`) and by `tests/results/test_f06_sol145.py` (G7).
