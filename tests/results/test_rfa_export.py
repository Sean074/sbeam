"""The fit in the modal export files (#147; ``10_export_schemas.md`` §8): gate G8, and
the CLI end to end on the sample deck."""
import csv
import math
import shutil
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from sbeam.main import main
from sbeam.results.results import RfaFit, RfaTerm
from sbeam.solver.rfa import state_space
from tests.results.test_modal_export import _read_op4_text

SAMPLE = Path(__file__).parents[2] / "sample" / "goland_wing" / "goland_wing_rfa.bdf"


def _cli(deck):
    """Run the command line on ``deck``; the files are written beside it."""
    argv = sys.argv
    sys.argv = ["sbeam", str(deck)]
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            main()
    finally:
        sys.argv = argv


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("rfa_cli")
    deck = tmp / SAMPLE.name
    shutil.copy(SAMPLE, deck)
    _cli(deck)
    stem = str(deck.with_suffix(""))
    with open(stem + "_rfa.csv", newline="") as fh:
        rows = [r for r in csv.reader(fh) if r and not r[0].startswith("#")]
    return stem, _read_op4_text(stem + ".op4"), rows[1:], rows[0]


def _records(rows, record, mach=None):
    return [r for r in rows if r[0] == record and (mach is None or r[1] == mach)]


def _fit_from_files(op4, rows, mach):
    """The reader's side of the contract: one Mach block of each matrix, from the OP4
    and the CSV alone."""
    machs = []
    for r in _records(rows, "root"):
        if r[1] not in machs:
            machs.append(r[1])
    i = machs.index(mach)
    roots = np.array([float(r[4]) for r in _records(rows, "root", mach)])
    groots = np.array([float(r[4]) for r in _records(rows, "gust_root", mach)])
    zones = _records(rows, "zone", mach)
    n_z = len(zones)
    n = op4["MHH"][4].shape[0]

    def term(tag, cols, a2=True):
        n_lag = len(roots) if a2 else len(groots)

        def a(name):
            return op4[name][4][:, i * cols:(i + 1) * cols]
        e_all = op4["E" + tag][4][:, i * cols * n_lag:(i + 1) * cols * n_lag]
        e = np.array([e_all[:, j * cols:(j + 1) * cols] for j in range(n_lag)])
        a0 = a(f"A{tag}0")
        return RfaTerm(a0=a0, a1=a(f"A{tag}1"),
                       a2=a(f"A{tag}2") if a2 else np.zeros_like(a0), e=e, fit_error=0.0)

    return RfaFit(mach=float(mach), ks=[float(r[4]) for r in _records(rows, "k", mach)],
                  roots=roots, gust_roots=groots, hh=term("HH", n), hg=term("HG", n_z, a2=False),
                  lh=term("LH", n), lg=term("LG", n_z, a2=False),
                  zone_ids=[int(r[3]) for r in zones],
                  zone_x_ref=[float(r[4]) for r in zones])


class TestFiles:
    def test_matrices_and_shapes(self, run):
        _stem, op4, _rows, _header = run
        n, n_ch, n_m, n_lag, n_g, n_z = 16, 12, 2, 4, 8, 2
        shapes = {name: op4[name][4].shape for name in op4}
        assert shapes["AHH0"] == shapes["AHH1"] == shapes["AHH2"] == (n, n * n_m)
        assert shapes["EHH"] == (n, n * n_lag * n_m)
        assert shapes["AHG0"] == shapes["AHG1"] == (n, n_z * n_m)
        assert shapes["EHG"] == (n, n_z * n_g * n_m)
        assert shapes["ALH0"] == shapes["ALH1"] == shapes["ALH2"] == (n_ch, n * n_m)
        assert shapes["ELH"] == (n_ch, n * n_lag * n_m)
        assert shapes["ALG0"] == shapes["ALG1"] == (n_ch, n_z * n_m)
        assert shapes["ELG"] == (n_ch, n_z * n_g * n_m)
        assert shapes["ALM"] == (n_ch, n)
        assert "AHG2" not in op4 and "ALG2" not in op4
        assert all(op4[name][3] == 2 for name in shapes if name[0] in "AE")   # real double
        # the matrices that were there before are untouched, and come first
        assert list(op4)[:5] == ["MHH", "KHH", "PHIA", "PHIX", "QHHL"]

    def test_a0_is_the_k0_block_of_qhhl(self, run):
        _stem, op4, _rows, _header = run
        n = 16
        qhhl, a0 = op4["QHHL"][4], op4["AHH0"][4]
        for i in range(2):                                  # 12 blocks per Mach, k = 0 first
            block = qhhl[:, i * 12 * n:i * 12 * n + n]
            assert np.abs(a0[:, i * n:(i + 1) * n] - block.real).max() \
                <= 1e-15 * np.abs(block).max()

    def test_csv(self, run):
        _stem, _op4, rows, header = run
        assert header == ["record", "mach", "index", "id", "value", "detail"]
        assert _records(rows, "b")[0][4] == "0.915"
        assert _records(rows, "slope_constraint")[0][4] == "YES"
        assert [r[4] for r in _records(rows, "gust_direction")] == ["0.0", "0.0", "1.0"]
        for mach in ("0.0", "0.5"):
            assert [float(r[4]) for r in _records(rows, "root", mach)] == pytest.approx(
                [0.068, 0.272, 0.612, 1.088])
            assert [float(r[4]) for r in _records(rows, "gust_root", mach)] == pytest.approx(
                [1.7 * (i / 9.0) ** 2 for i in range(1, 9)])
            assert len(_records(rows, "k", mach)) == 12
            assert [r[3] for r in _records(rows, "zone", mach)] == ["2001", "3001"]
            errors = {r[3]: float(r[4]) for r in _records(rows, "fit_error", mach)}
            assert set(errors) == {"HH", "HG", "LH", "LG"} and max(errors.values()) < 0.05
            assert {r[3] for r in _records(rows, "slope_error", mach)} == {"HH", "LH"}
        channels = _records(rows, "channel")
        assert len(channels) == 12
        assert channels[2][3:] == ["ROOTS FZ", "", "MONPNT3"]

    def test_report(self, run):
        stem, _op4, _rows, _header = run
        text = Path(stem + ".f06").read_text()
        assert "R A T I O N A L   F U N C T I O N   F I T   ( R F A F I T )" in text
        assert "A0 = Q(0) EXACTLY.  DAMPING SLOPE AT K = 0 MATCHED" in text
        assert "MONITOR-LOAD ROWS: 12" in text
        assert text.count("      Q_HH") == 2 and text.count("      Q_LG") == 2

    def test_g8_state_matrices_assembled_from_the_schema(self, run):
        """G8: A, B, C, D written out here from the equations printed in
        ``10_export_schemas.md`` §8, on the matrices of the OP4 and the rows of the CSV,
        equal ``state_space`` to 1e-12.  Mach 0.5, with a damping matrix."""
        _stem, op4, rows, _header = run
        mach, i_m = "0.5", 1
        b = float(_records(rows, "b")[0][4])
        beta = [float(r[4]) for r in _records(rows, "root", mach)]
        gbeta = [float(r[4]) for r in _records(rows, "gust_root", mach)]
        n_lag, n_g, n_z = len(beta), len(gbeta), len(_records(rows, "zone", mach))
        m, k = op4["MHH"][4], op4["KHH"][4]
        n = m.shape[0]
        damp = 0.02 * np.sqrt(np.abs(k))                    # any B
        vel, qd = 150.0, 0.5 * 1.225 * 150.0 ** 2
        tau = b / vel

        def blk(name, cols, j=0, per=1):
            """Mach block i_m of a matrix; ``j`` its lag block when ``per`` = n_lag."""
            start = i_m * cols * per + j * cols
            return op4[name][4][:, start:start + cols]

        n_x = 2 * n + n_lag * n + n_g * n_z
        xi, xd = slice(0, n), slice(n, 2 * n)

        def x_(j):
            return slice(2 * n + j * n, 2 * n + (j + 1) * n)

        def xg(j):
            return slice(2 * n + n_lag * n + j * n_z, 2 * n + n_lag * n + (j + 1) * n_z)
        w, wd, f = slice(0, n_z), slice(n_z, 2 * n_z), slice(2 * n_z, 2 * n_z + n)
        a = np.zeros((n_x, n_x))
        bm = np.zeros((n_x, 2 * n_z + n))
        mi = np.linalg.inv(m - qd * tau ** 2 * blk("AHH2", n))
        a[xi, xd] = np.eye(n)
        a[xd, xi] = -mi @ (k - qd * blk("AHH0", n))
        a[xd, xd] = -mi @ (damp - qd * tau * blk("AHH1", n))
        bm[xd, w] = mi @ (qd * blk("AHG0", n_z))
        bm[xd, wd] = mi @ (qd * tau * blk("AHG1", n_z))
        bm[xd, f] = mi
        for j in range(n_lag):
            a[xd, x_(j)] = mi @ (qd * blk("EHH", n, j, n_lag))
            a[x_(j), xd] = np.eye(n)
            a[x_(j), x_(j)] = -(beta[j] / tau) * np.eye(n)
        for j in range(n_g):
            a[xd, xg(j)] = mi @ (qd * blk("EHG", n_z, j, n_g))
            a[xg(j), xg(j)] = -(gbeta[j] / tau) * np.eye(n_z)
            bm[xg(j), wd] = np.eye(n_z)
        alm = op4["ALM"][4]
        n_ch = alm.shape[0]
        c = np.zeros((n_ch, n_x))
        d = np.zeros((n_ch, 2 * n_z + n))
        acc = qd * tau ** 2 * blk("ALH2", n) - alm          # multiplies ξ''
        c[:, xi] = qd * blk("ALH0", n)
        c[:, xd] = qd * tau * blk("ALH1", n) - alm @ np.linalg.solve(m, damp)
        for j in range(n_lag):
            c[:, x_(j)] = qd * blk("ELH", n, j, n_lag)
        for j in range(n_g):
            c[:, xg(j)] = qd * blk("ELG", n_z, j, n_g)
        d[:, w] = qd * blk("ALG0", n_z)
        d[:, wd] = qd * tau * blk("ALG1", n_z)
        c += acc @ a[xd]
        d += acc @ bm[xd]

        ss = state_space(_fit_from_files(op4, rows, mach), 2.0 * b, m, k, vel, qd,
                         b_hh=damp, a_mass=alm)
        for name, mine, theirs in (("A", a, ss.a), ("B", bm, ss.b), ("C", c, ss.c[n:]),
                                   ("D", d, ss.d[n:])):
            assert np.abs(mine - theirs).max() <= 1e-12 * np.abs(theirs).max(), name

    def test_flutter_speed_from_the_files(self, run):
        """The state matrix of the files is unstable just above the Goland flutter speed
        and stable just below it."""
        _stem, op4, rows, _header = run
        b = float(_records(rows, "b")[0][4])
        fit = _fit_from_files(op4, rows, "0.5")
        m, k = op4["MHH"][4], op4["KHH"][4]

        def worst(speed):
            ss = state_space(fit, 2.0 * b, m, k, speed, 0.5 * 1.225 * speed ** 2,
                             a_mass=op4["ALM"][4])
            ev = np.linalg.eigvals(ss.a)
            return ev[ev.imag > 2.0 * math.pi * 3.0].real.max()
        # 148.6 m/s (test_rfa.py G6).  The in-plane modes take no aerodynamic force and the
        # deck has no damping, so below flutter the largest real part is round-off zero.
        assert worst(145.0) < 1e-9
        assert worst(152.0) > 0.1

    def test_report_gives_the_fit_error_of_each_load(self, run):
        """#151: each monitor load against its own largest value; the sample's loads are
        within 2 %, so none is flagged."""
        stem, _op4, _rows, _header = run
        text = Path(stem + ".f06").read_text()
        assert "FIT ERROR Q_LH  FIT ERROR Q_LG" in text
        rows = [ln.split() for ln in text.splitlines() if ln.startswith("      ROOTS ")
                or ln.startswith("      ROOTP ")]
        assert len(rows) == 2 * 6                      # FZ, MX, MY of two roots, two Machs
        assert all(0.0 < float(x) < 0.02 for r in rows for x in r[2:4])
        assert "ABOVE 2 %" not in text

    def test_without_the_card_nothing_changes(self, tmp_path):
        deck = tmp_path / "plain.bdf"
        deck.write_text(SAMPLE.read_text().replace("RFAFIT, 4, YES\n", ""))
        _cli(deck)
        op4 = _read_op4_text(tmp_path / "plain.op4")
        assert list(op4) == ["MHH", "KHH", "PHIA", "PHIX", "QHHL"]
        assert not (tmp_path / "plain_rfa.csv").exists()
        assert "R F A F I T" not in (tmp_path / "plain.f06").read_text()


class TestOtherModels:
    """Finding 3 of the review of #147 (#151): models the fit had not been run on."""

    def test_a_free_free_model_is_fitted_on_the_geometric_rigid_vectors(self, tmp_path):
        """The two wings joined at the root and no SPC: one free body, whose six
        rigid-body modes are the geometric vectors about the C.G. (three translations,
        then three rotations), scaled to unit generalized mass.

        A rigid translation, a roll and a yaw change no incidence in steady flow, so
        their columns of the steady matrix are zero; pitch is not.  The inertia operator
        of the starboard root shear under a unit heave is the mass outboard of the root
        over √(total mass): 12 of the 26 CONM2s of 16.74923077 kg."""
        deck = tmp_path / "free.bdf"
        text = SAMPLE.read_text()
        for old, new in (("  SPC    = 1\n", ""), ("SPC1, 1, 123456, 1, 101\n", ""),
                         ("GRID, 101, , 0.0, -0.000000, 0.0\n", ""),
                         ("CBAR, 101, 1, 101, 102,", "CBAR, 101, 1, 1, 102,"),
                         ("CONM2, 1101, 101,", "CONM2, 1101, 1,"),
                         ("SET1, 11, 101, 102,", "SET1, 11, 1, 102,")):
            assert text.count(old) == 1, old
            text = text.replace(old, new)
        deck.write_text(text)
        _cli(deck)
        stem = str(deck.with_suffix(""))
        assert "geometric vectors about the C.G.: yes" in Path(stem + "_dofmap.csv").read_text()
        op4 = _read_op4_text(stem + ".op4")
        k = np.diag(op4["KHH"][4])
        n = len(k)
        assert np.abs(k[:6]).max() < 1e-9 * k[6]
        a0 = op4["AHH0"][4][:, :n]                          # the first Mach
        size = np.abs(a0).max()
        for column in (0, 1, 2, 3, 5):                      # Tx, Ty, Tz, roll, yaw
            assert np.abs(a0[:, column]).max() < 1e-9 * size, column
        assert np.abs(a0[:, 4]).max() > 0.1 * size          # pitch
        alm = op4["ALM"][4]                                 # rows: ROOTS FX … MZ, ROOTP …
        m = 16.74923077
        assert abs(alm[2, 2]) == pytest.approx(12 * m / math.sqrt(26 * m), rel=1e-9)
        assert abs(alm[1, 1]) == pytest.approx(12 * m / math.sqrt(26 * m), rel=1e-9)

    def test_two_export_subcases_with_different_spc_sets_are_fitted_apart(self, run,
                                                                          tmp_path):
        """Each MODEXP subcase gets the fit of its own modes: the clamped subcase equals
        the one-subcase sample, the unconstrained one has the modes of its own SPC set."""
        deck = tmp_path / "two.bdf"
        text = SAMPLE.read_text()
        one = "SUBCASE 1\n  SPC    = 1\n  METHOD = 1\n  MODEXP(OP4) = 1\n"
        assert one in text
        deck.write_text(text.replace(one, one + "SUBCASE 2\n  METHOD = 1\n"
                                                "  MODEXP(OP4) = 1\n"))
        _cli(deck)
        stem = str(deck.with_suffix(""))
        first, second = (_read_op4_text(f"{stem}_sc{i}.op4") for i in (1, 2))
        _stem, single, _rows, _header = run
        for name in ("AHH0", "AHH1", "EHH", "AHG0", "ALH0", "ALM"):
            ref = single[name][4]
            assert np.abs(first[name][4] - ref).max() <= 1e-9 * np.abs(ref).max(), name
        # unconstrained, the two wings of the sample are two bodies: twelve zero modes
        k2 = np.diag(second["KHH"][4])
        assert np.abs(k2[:12]).max() < 1e-6 * k2[12]
        assert np.abs(np.diag(first["KHH"][4])).min() > 1.0
