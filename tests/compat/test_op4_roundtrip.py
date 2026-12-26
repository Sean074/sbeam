"""G4 (#100): pyNastran reads sbeam's OP4 back to the same matrices.

pyNastran is an independent OUTPUT4 reader (test-only dependency, the ``compat`` extra).
MHH and KHH rebuilt from the PHIA read back, with sbeam's assembled a-set matrices, must
match the MHH and KHH in the file.
"""
import warnings

import numpy as np
import pytest

pytest.importorskip("pyNastran")
from pyNastran.op4.op4 import read_op4  # noqa: E402

from sbeam.parser.bdf_reader import parse_bdf  # noqa: E402
from sbeam.results.modal_export import build_modal_model, export_modal_model  # noqa: E402
from sbeam.solver.sol103 import run_sol103  # noqa: E402
from tests.samples import sample_path



def _case(deck, set_grids=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cc, bulk = parse_bdf(sample_path(deck))
        sc = cc.subcases[0]
        if set_grids is not None:
            sc.modexp_set, sc.sets = 1, {1: set_grids}
        r = run_sol103(bulk, sc)
        return cc, bulk, sc, r, build_modal_model(cc, bulk, sc, r)


@pytest.mark.parametrize("deck, grids", [("goland_wing_modes.bdf", None),
                                         ("val_free_free_modes.bdf", [1, 6, 11])])
def test_pynastran_reads_every_matrix(deck, grids, tmp_path):
    cc, bulk, sc, r, mm = _case(deck, grids)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        export_modal_model(str(tmp_path / "m"), cc, bulk, sc, r, formats=("OP4",))
    with warnings.catch_warnings():
        warnings.simplefilter("error")          # G4: "reads with no warnings"
        got = read_op4(str(tmp_path / "m.op4"), debug=False)
    assert sorted(got) == ["KHH", "MHH", "PHIA", "PHIX"]
    for name, ref in (("MHH", mm.mhh), ("KHH", mm.khh), ("PHIA", mm.phia), ("PHIX", mm.phix)):
        mat = got[name][1] if isinstance(got[name], tuple) else got[name].data
        mat = mat.toarray() if hasattr(mat, "toarray") else np.asarray(mat)
        assert mat.shape == ref.shape, name
        assert np.allclose(mat, ref, rtol=1e-12, atol=1e-12 * max(1.0, np.abs(ref).max())), name

    phia = got["PHIA"][1] if isinstance(got["PHIA"], tuple) else got["PHIA"].data
    m_free, k_free = r.M_free, r.K_free
    assert np.allclose(phia.T @ (m_free @ phia), mm.mhh, atol=1e-8)
    scale = np.abs(mm.khh).max()
    assert np.allclose(phia.T @ (k_free @ phia), mm.khh, atol=1e-8 * scale)


def test_pynastran_reads_a_complex_qhhl(tmp_path):
    """G6 (#12): a known complex n × n·N matrix, written as TYPE 4, reads back term for term.

    The first block is real-valued (a k = 0 block), the second has both parts, and the
    matrix has a zero column and a column whose first rows are zero, so the ICOL / IROW /
    NW records are exercised.
    """
    from sbeam.results.modal_export import write_op4
    rng = np.random.default_rng(12)
    n, n_blocks = 4, 3
    q = rng.standard_normal((n, n * n_blocks)) + 1j * rng.standard_normal((n, n * n_blocks))
    q[:, :n] = q[:, :n].real                      # k = 0: complex type, real value
    q[:, 5] = 0.0
    q[:2, 6] = 0.0
    mhh = np.eye(n)
    write_op4(str(tmp_path / "q.op4"), [("MHH", mhh, 6), ("QHHL", q, 2)])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        got = read_op4(str(tmp_path / "q.op4"), debug=False)
    assert sorted(got) == ["MHH", "QHHL"]
    mat = got["QHHL"][1] if isinstance(got["QHHL"], tuple) else got["QHHL"].data
    mat = mat.toarray() if hasattr(mat, "toarray") else np.asarray(mat)
    assert mat.shape == q.shape and np.iscomplexobj(mat)
    assert np.abs(mat - q).max() <= 1e-15 * np.abs(q).max()


def test_rfa_matrices_read_back(tmp_path):
    """The Roger-fit matrices of #147 (real double, FORM 2, names of ``RFA_MATRICES`` and
    ``ALM``) read by pyNastran: gate G8 of ``rfa_state_space.md``."""
    from sbeam.results.modal_export import rfa_matrices, write_op4
    from sbeam.results.results import RfaFit, RfaSet, RfaTerm
    rng = np.random.default_rng(147)
    n, n_ch, n_z, n_lag = 3, 2, 2, 2

    def term(rows, cols, a2=True):
        return RfaTerm(a0=rng.standard_normal((rows, cols)),
                       a1=rng.standard_normal((rows, cols)),
                       a2=rng.standard_normal((rows, cols)) if a2 else np.zeros((rows, cols)),
                       e=rng.standard_normal((n_lag, rows, cols)), fit_error=0.0)
    fits = [RfaFit(mach=m, ks=[0.0, 0.1], roots=np.array([0.1, 0.4]),
                   gust_roots=np.array([0.1, 0.4]), hh=term(n, n),
                   hg=term(n, n_z, False), lh=term(n_ch, n), lg=term(n_ch, n_z, False),
                   zone_ids=[1, 2], zone_x_ref=[0.0, 1.0]) for m in (0.0, 0.5)]
    rfa = RfaSet(refc=1.0, slope=True, direction=np.array([0.0, 0.0, 1.0]), fits=fits,
                 channels=[], a_mass=rng.standard_normal((n_ch, n)))
    matrices = rfa_matrices(rfa)
    write_op4(str(tmp_path / "r.op4"), matrices)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        got = read_op4(str(tmp_path / "r.op4"), debug=False)
    assert sorted(got) == sorted(name for name, _m, _f in matrices)
    assert len(matrices) == 15
    for name, want, _form in matrices:
        mat = got[name][1] if isinstance(got[name], tuple) else got[name].data
        mat = mat.toarray() if hasattr(mat, "toarray") else np.asarray(mat)
        assert mat.shape == want.shape, name
        assert np.abs(mat - want).max() <= 1e-15 * np.abs(want).max(), name
    # Mach blocks side by side; within a Mach of an E matrix, the lag blocks in root order
    assert np.array_equal(dict((m[0], m[1]) for m in matrices)["EHH"][:, n:2 * n],
                          fits[0].hh.e[1])
    assert np.array_equal(dict((m[0], m[1]) for m in matrices)["AHG1"][:, n_z:],
                          fits[1].hg.a1)
