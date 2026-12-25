"""Reduced modal model export, MODEXP (#100): MHH, KHH, PHIA, PHIX as OP4 + Universal file.

Gates agreed in the #100 design note (2026-11-22):
  G1  Goland, cg = 0, tributary lumping: flap and torsion 49.48 / 87.10 rad/s within 0.5 %
      (closed form, Goland 1945 / Bisplinghoff et al. 1955 §9.3).
  G2  Goland as Flaps builds it (sample/goland_wing/goland_wing_modes.bdf): 7.370 / 14.119 Hz within
      0.5 % (Flaps 2.3.4, flaps_env/docs/demo_results.md).
  G3  Free-free: MHH = I, KHH = diag(ω²) to 1e-8, six rigid modes that are geometric rigid
      motions, PHIX = the g-set rows of the SET grids.
  G4  The OP4 reads back in pyNastran (tests/compat/test_op4_roundtrip.py).
"""
import math
import warnings
from pathlib import Path

import numpy as np
import pytest

from sbeam.assembly.load_vector import build_grid_index
from sbeam.assembly.rigid_body import build_rigid_vectors_g
from sbeam.parser.bdf_reader import parse_bdf, parse_bulk_data
from sbeam.parser.case_control import CaseControl, SubcaseControl, parse_case_control
from sbeam.results.modal_export import build_modal_model, export_modal_model
from sbeam.solver.sol103 import run_sol103
from tests.samples import sample_path



def _quiet(fn, *a, **k):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return fn(*a, **k)


def _mode_by_shape(result, component):
    """Index of the first mode whose largest share of Σφ² is in the given DOF component."""
    for j in range(len(result.frequencies_hz)):
        phi = result.mode_shapes[:, j]
        if int(np.argmax([np.sum(phi[c::6] ** 2) for c in range(6)])) == component:
            return j
    raise AssertionError(f"no mode dominated by component {component + 1}")


def _goland_tributary(n=13, length=6.096, mass=217.74, i_tors=52.68):
    """cg = 0, end grids carrying half a bay each — the closed form's distributed beam."""
    w = np.ones(n)
    w[0] = w[-1] = 0.5
    w /= w.sum()
    lines = ["MAT1, 1, 1.0, 1.0, , 0.0", "PBAR, 1, 1, 2.0e5, 3.0e7, 9.773e6, 9.876e5",
             "EIGRL, 1, , , 10", "SPC1, 1, 123456, 1"]
    for k in range(n):
        lines += [f"GRID, {k + 1}, , 0.0, {length * k / (n - 1)!r}, 0.0",
                  f"CONM2, {100 + k}, {k + 1}, , {float(mass * w[k])!r}",
                  f"+, {float(w[k])!r}, 0.0, {float(i_tors * w[k])!r}, 0.0, 0.0, {float(w[k])!r}"]
    lines += [f"CBAR, {k + 1}, 1, {k + 1}, {k + 2}, 1.0, 0.0, 0.0" for k in range(n - 1)]
    return parse_bulk_data(lines)


class TestGoland:
    def test_g1_uncoupled_closed_form(self):
        bulk = _quiet(_goland_tributary)
        r = run_sol103(bulk, SubcaseControl(subcase_id=1, spc_sid=1, method_sid=1))
        m, ei, gj, i_a, length = 217.74 / 6.096, 9.773e6, 9.876e5, 52.68 / 6.096, 6.096
        flap = 1.875104 ** 2 * math.sqrt(ei / (m * length ** 4))           # 49.48 rad/s
        tors = (math.pi / 2) * math.sqrt(gj / (i_a * length ** 2))         # 87.10 rad/s
        w = 2 * math.pi * r.frequencies_hz
        assert w[_mode_by_shape(r, 2)] == pytest.approx(flap, rel=5e-3)
        assert w[_mode_by_shape(r, 4)] == pytest.approx(tors, rel=5e-3)

    def test_g2_flaps_coupled_modes(self):
        cc, bulk = _quiet(parse_bdf, sample_path("goland_wing_modes.bdf"))
        r = run_sol103(bulk, cc.subcases[0])
        f = r.frequencies_hz
        assert f[_mode_by_shape(r, 2)] == pytest.approx(7.370, rel=5e-3)
        assert f[_mode_by_shape(r, 4)] == pytest.approx(14.119, rel=5e-3)

    def test_export_writes_three_files(self, tmp_path):
        cc, bulk = _quiet(parse_bdf, sample_path("goland_wing_modes.bdf"))
        sc = cc.subcases[0]
        paths = export_modal_model(str(tmp_path / "g"), cc, bulk, sc, run_sol103(bulk, sc))
        assert [Path(p).name for p in paths] == ["g.op4", "g_dofmap.csv", "g.uf"]
        op4 = (tmp_path / "g.op4").read_text().splitlines()
        assert [ln[32:40].strip() for ln in op4 if ln[32:40].strip()
                in ("MHH", "KHH", "PHIA", "PHIX")] == ["MHH", "KHH", "PHIA", "PHIX"]
        uf = (tmp_path / "g.uf").read_text().splitlines()
        assert uf.count("    15") == 1 and uf.count("    82") == 1
        assert uf.count("    55") == len(run_sol103(bulk, sc).frequencies_hz)


class TestFreeFree:
    @pytest.fixture(scope="class")
    def model(self):
        cc, bulk = _quiet(parse_bdf, sample_path("val_free_free_modes.bdf"))
        sc = cc.subcases[0]
        sc.modexp_set, sc.sets = 1, {1: [1, 6, 11]}
        r = run_sol103(bulk, sc)
        return cc, bulk, sc, r, _quiet(build_modal_model, cc, bulk, sc, r)

    def test_g3_generalized_matrices(self, model):
        *_, r, mm = model
        assert mm.rigid_replaced
        assert mm.mhh == pytest.approx(np.eye(len(mm.mhh)), abs=1e-8)
        scale = float(np.max(np.abs(mm.khh)))
        assert np.max(np.abs(mm.khh - np.diag(np.diag(mm.khh)))) <= 1e-8 * scale
        elastic = (2 * np.pi * r.frequencies_hz[6:]) ** 2
        assert np.diag(mm.khh)[6:] == pytest.approx(elastic, rel=1e-8)
        assert np.all(np.abs(np.diag(mm.khh)[:6]) <= 1e-8 * scale)   # rigid: no strain

    def test_g3_rigid_modes_are_geometric(self, model):
        _cc, bulk, _sc, _r, mm = model
        r_g = build_rigid_vectors_g(bulk, build_grid_index(bulk), [1, 2, 3, 4, 5, 6],
                                    np.zeros(3))
        # every exported rigid column lies in the span of the six geometric motions
        coef, *_ = np.linalg.lstsq(r_g, mm.phi_g[:, :6], rcond=None)
        assert np.allclose(r_g @ coef, mm.phi_g[:, :6], atol=1e-10)

    def test_g3_phix_is_the_set_rows(self, model):
        _cc, bulk, _sc, _r, mm = model
        gi = build_grid_index(bulk)
        rows = [6 * gi[g] + c for g in (1, 6, 11) for c in range(6)]
        assert np.array_equal(mm.phix, mm.phi_g[rows, :])
        assert mm.x_rows[:2] == [(1, "T1"), (1, "T2")] and len(mm.x_rows) == 18


class TestCaseControl:
    def test_msc_set_example(self):
        """QRG p.625: SET 88 = 5 … 10 THRU 55 EXCEPT 15, 16, 77, 78, 79, 100 THRU 300."""
        cc = parse_case_control(["SOL 103", "SET 88=5, 6, 7, 8, 9, 10 THRU 55 EXCEPT 15, 16, "
                                 "77, 78, 79, 100 THRU 300", "SUBCASE 1", "  METHOD = 1"])
        s = cc.sets[88]
        assert 15 not in s and 16 not in s and {5, 14, 17, 55, 77, 300} <= set(s)
        assert len(s) == 49 + 3 + 201

    def test_modexp_needs_sol_103(self):
        with pytest.raises(ValueError, match="MODEXP needs SOL 103"):
            parse_case_control(["SOL 144", "SET 1 = ALL", "SUBCASE 1", "  TRIM = 1",
                                "  MODEXP = 1"])

    def test_unknown_describer_is_refused(self):
        with pytest.raises(ValueError, match="unknown describer"):
            parse_case_control(["SOL 103", "SET 1 = ALL", "SUBCASE 1", "  MODEXP(OP2) = 1"])

    def test_norm_max_is_refused(self):
        cc, bulk = _quiet(parse_bdf, sample_path("goland_wing_modes.bdf"))
        sc = cc.subcases[0]
        bulk.eigrls[1].norm = "MAX"
        r = run_sol103(bulk, sc)
        with pytest.raises(ValueError, match="NORM = MAX"):
            build_modal_model(cc, bulk, sc, r)

    def test_missing_set_is_refused(self):
        cc = CaseControl(sol=103, subcases=[SubcaseControl(subcase_id=1, modexp_set=9)])
        _cc, bulk = _quiet(parse_bdf, sample_path("goland_wing_modes.bdf"))
        r = run_sol103(bulk, _cc.subcases[0])
        with pytest.raises(ValueError, match="names no SET 9"):
            build_modal_model(cc, bulk, cc.subcases[0], r)


class TestTraceLines:
    """Dataset 82 (#106): every two-grid element is drawn; PLOTEL was dropped."""

    @staticmethod
    def _ds82(text):
        """[(trace number, [entries])] for every dataset 82 in a Universal file."""
        lines, out, k = text.splitlines(), [], 0
        while k < len(lines):
            if lines[k] == "    82":
                num, n = int(lines[k + 1][:10]), int(lines[k + 1][10:20])
                vals, j = [], k + 3
                while len(vals) < n:
                    vals += [int(lines[j][i:i + 10]) for i in range(0, len(lines[j]), 10)]
                    j += 1
                out.append((num, vals))
                k = j
            else:
                k += 1
        return out

    def _uf(self, bulk, tmp_path):
        from sbeam.results.modal_export import ModalModel, write_universal
        n = 6 * len(bulk.grids)
        mm = ModalModel(mhh=np.eye(1), khh=np.eye(1), phia=np.zeros((0, 1)),
                        phix=np.zeros((0, 1)), frequencies_hz=np.ones(1), a_rows=[],
                        x_rows=[], phi_g=np.zeros((n, 1)), rigid_replaced=False)
        write_universal(str(tmp_path / "t.uf"), bulk, mm)
        return (tmp_path / "t.uf").read_text()

    def test_cbar_crod_plotel_each_give_a_segment(self, tmp_path):
        bulk = _quiet(parse_bulk_data, [
            "GRID, 1, , 0., 0., 0.", "GRID, 2, , 1., 0., 0.", "GRID, 3, , 2., 0., 0.",
            "GRID, 4, , 3., 0., 0.", "MAT1, 1, 1.e7, , 0.3", "PBAR, 1, 1, 1., 1., 1., 1.",
            "PROD, 2, 1, 1.", "CBAR, 10, 1, 1, 2, 0., 0., 1.", "CROD, 20, 2, 2, 3",
            "PLOTEL, 30, 3, 4"])
        assert self._ds82(self._uf(bulk, tmp_path)) == [(1, [1, 2, 0, 2, 3, 0, 3, 4, 0])]

    def test_long_traces_split_at_250_entries(self, tmp_path):
        n = 200
        lines = [f"GRID, {k}, , {float(k)!r}, 0., 0." for k in range(1, n + 2)]
        lines += [f"PLOTEL, {k}, {k}, {k + 1}" for k in range(1, n + 1)]
        traces = self._ds82(self._uf(_quiet(parse_bulk_data, lines), tmp_path))
        assert [t for t, _ in traces] == [1, 2, 3]
        assert all(len(v) <= 250 and len(v) % 3 == 0 for _, v in traces)
        assert sum(len(v) for _, v in traces) == 3 * n


class TestVisualisationOutline:
    """#107: the Goland sample's massless LE/TE outline (RBE2 + PLOTEL) shows torsion in
    a translations-only animator and changes nothing else."""

    @staticmethod
    def _run(text, tmp_path, name):
        deck = tmp_path / name
        deck.write_text(text)
        cc, bulk = _quiet(parse_bdf, deck)
        sc = cc.subcases[0]
        r = run_sol103(bulk, sc)
        return bulk, r, _quiet(build_modal_model, cc, bulk, sc, r)

    @pytest.fixture(scope="class")
    def pair(self, tmp_path_factory):
        tmp = tmp_path_factory.mktemp("viz")
        text = (sample_path("goland_wing_modes.bdf")).read_text()
        start = text.index("$ ---- VISUALISATION OUTLINE")
        end = text.index("$ ---- END VISUALISATION OUTLINE ----\n") + len(
            "$ ---- END VISUALISATION OUTLINE ----\n")
        return (self._run(text, tmp, "with.bdf"),
                self._run(text[:start] + text[end:], tmp, "without.bdf"))

    def test_frequencies_and_phix_unchanged(self, pair):
        (_b1, r1, m1), (_b0, r0, m0) = pair
        assert r1.frequencies_hz == pytest.approx(r0.frequencies_hz, rel=1e-9)
        assert m1.x_rows == m0.x_rows
        signs = np.sign(np.sum(m1.phix * m0.phix, axis=0))   # eigenvector sign is free
        assert np.allclose(m1.phix, m0.phix * signs, atol=1e-9)

    def test_outline_follows_rigid_kinematics(self, pair):
        """RBE2: T3 at x is T3_beam − R2_beam·x for every station and mode (u + θ × r)."""
        (bulk, _r, mm), _ = pair
        gi = build_grid_index(bulk)
        for k in range(13):
            beam = 6 * gi[k + 1]
            for off in (200, 300):
                g = bulk.grids[off + k + 1]
                pred = mm.phi_g[beam + 2] - mm.phi_g[beam + 4] * g.x
                assert np.allclose(mm.phi_g[6 * gi[off + k + 1] + 2], pred, rtol=1e-9, atol=1e-12)

    def test_torsion_twists_the_tip_chord(self, pair):
        """Mode 5 (14.119 Hz): tip LE and TE move in opposite senses; mode 2 (flap) does not."""
        (bulk, r, mm), _ = pair
        gi = build_grid_index(bulk)
        le, te = 6 * gi[213] + 2, 6 * gi[313] + 2
        assert r.frequencies_hz[4] == pytest.approx(14.119, rel=5e-3)
        assert mm.phi_g[le, 4] * mm.phi_g[te, 4] < 0.0
        assert mm.phi_g[le, 1] * mm.phi_g[te, 1] > 0.0

    def test_universal_file_draws_beam_and_outline(self, pair, tmp_path):
        (bulk, _r, mm), _ = pair
        from sbeam.results.modal_export import write_universal
        write_universal(str(tmp_path / "v.uf"), bulk, mm)
        traces = TestTraceLines._ds82((tmp_path / "v.uf").read_text())
        assert len(traces) == 1 and len(traces[0][1]) == 3 * (12 + 37)


# ---------------------------------------------------------------------------
# QHHL and the block csv (#12, design note matrix_gaf_export.md)
# ---------------------------------------------------------------------------

GAF_WING = Path(__file__).parents[1] / "integration" / "bdf" / "gaf_table_wing.bdf"


def _read_op4_text(path):
    """{name: (ncol, nrow, form, type, array)} from an ASCII OP4, read by this file's own
    few lines so the test does not depend on the writer (pyNastran is the independent
    reader, tests/compat/test_op4_roundtrip.py)."""
    lines = Path(path).read_text().splitlines()
    out, i = {}, 0
    while i < len(lines):
        ncol, nrow, form, typ = (int(lines[i][8 * k:8 * k + 8]) for k in range(4))
        name = lines[i][32:40].strip()
        a = np.zeros((nrow, ncol), dtype=complex if typ == 4 else float)
        i += 1
        while True:
            icol, irow, nw = (int(lines[i][8 * k:8 * k + 8]) for k in range(3))
            n_lines = -(-nw // 3)
            words = [float(lines[i + 1 + r][23 * c:23 * c + 23])
                     for r in range(n_lines)
                     for c in range(len(lines[i + 1 + r]) // 23)]
            i += 1 + n_lines
            if icol > ncol:
                break
            if typ == 4:
                a[irow - 1:irow - 1 + nw // 2, icol - 1] = (
                    np.array(words[0::2]) + 1j * np.array(words[1::2]))
            else:
                a[irow - 1:irow - 1 + nw, icol - 1] = words
        out[name] = (ncol, nrow, form, typ, a)
    return out


class TestGafExport:
    @pytest.fixture()
    def steady(self, tmp_path):
        """The wing deck with its k lists emptied: the two steady blocks alone."""
        from sbeam.model.aero import Mkaero1
        from sbeam.solver.gaf import build_gaf_set
        cc, bulk = _quiet(parse_bdf, GAF_WING)
        bulk.mkaero1s = [Mkaero1(machs=[0.5, 0.0], ks=[])]
        sc = cc.subcases[0]
        r = run_sol103(bulk, sc)
        mm = _quiet(build_modal_model, cc, bulk, sc, r)
        gaf = _quiet(build_gaf_set, bulk, build_grid_index(bulk), mm.phi_g)
        paths = export_modal_model(str(tmp_path / "w"), cc, bulk, sc, r, model=mm, gaf=gaf)
        return cc, bulk, r, mm, gaf, paths, tmp_path

    def test_files(self, steady):
        *_, paths, _tmp = steady
        assert [Path(p).name for p in paths] == ["w.op4", "w_dofmap.csv", "w_qhh.csv"]

    def test_qhhl_is_complex_and_holds_every_block(self, steady):
        _cc, _bulk, _r, mm, gaf, _paths, tmp = steady
        op4 = _read_op4_text(tmp / "w.op4")
        assert list(op4) == ["MHH", "KHH", "PHIA", "PHIX", "QHHL"]
        n = mm.mhh.shape[0]
        ncol, nrow, form, typ, q = op4["QHHL"]
        assert (ncol, nrow, form, typ) == (2 * n, n, 2, 4)
        assert [op4[name][3] for name in ("MHH", "KHH", "PHIA", "PHIX")] == [2, 2, 2, 2]
        ref = gaf.qhhl()
        assert np.abs(q - ref).max() <= 1e-15 * np.abs(ref).max()
        assert np.all(q.imag == 0.0)                  # k = 0 blocks: complex type, real value

    def test_real_matrices_are_written_as_before(self, steady):
        """G7: adding QHHL changes no byte of the four real matrices."""
        cc, bulk, r, mm, _gaf, _paths, tmp = steady
        export_modal_model(str(tmp / "plain"), cc, bulk, cc.subcases[0], r, model=mm)
        with_q = (tmp / "w.op4").read_text()
        plain = (tmp / "plain.op4").read_text()
        assert with_q.startswith(plain)
        assert "QHHL" not in plain and not (tmp / "plain_qhh.csv").exists()

    def test_block_csv(self, steady):
        *_, tmp = steady
        rows = [ln for ln in (tmp / "w_qhh.csv").read_text().splitlines()
                if not ln.startswith("#")]
        assert rows == ["block,mach,k,rf,b", "1,0.5,0.0,0.0,0.5", "2,0.0,0.0,0.0,0.5"]

    def test_csv_rf_is_k_over_b(self, tmp_path):
        """rf = k/b, b = REFC/2: Goland's k = 0.0915 at b = 0.915 m is rf = 0.1 1/m
        (flaps_env docs/formats.md §GAF)."""
        from sbeam.results.modal_export import write_qhh_csv
        from sbeam.results.results import GafBlock, GafSet
        q = np.zeros((1, 1), dtype=complex)
        write_qhh_csv(str(tmp_path / "g.csv"), GafSet(refc=1.83, blocks=[
            GafBlock(0.5, 0.0, q), GafBlock(0.5, 0.0915, q)]))
        last = (tmp_path / "g.csv").read_text().splitlines()[-1].split(",")
        assert last[:3] == ["2", "0.5", "0.0915"]
        assert float(last[3]) == pytest.approx(0.1, rel=1e-12)
        assert float(last[4]) == pytest.approx(0.915, rel=1e-12)

    def test_gaf_needs_the_op4_describer(self, steady):
        cc, bulk, r, mm, gaf, _paths, tmp = steady
        with pytest.raises(ValueError, match="MODEXP does not ask for OP4"):
            export_modal_model(str(tmp / "x"), cc, bulk, cc.subcases[0], r,
                               formats=("UF",), model=mm, gaf=gaf)

    def test_f06_lists_blocks_and_corrections(self, steady):
        from sbeam.results.f06_writer import build_f06_sol103_text
        cc, bulk, r, _mm, gaf, _paths, _tmp = steady
        assert "Q H H L" not in build_f06_sol103_text(cc, bulk, r, 1)
        r.gaf = gaf
        text = build_f06_sol103_text(cc, bulk, r, 1)
        block = text[text.index("G E N E R A L I Z E D   A E R O D Y N A M I C"):]
        rows = [ln.split() for ln in block.splitlines() if ln.split()[:1] in (["1"], ["2"])]
        assert [float(x) for x in rows[0]] == [1.0, 0.5, 0.0, 0.0]
        assert [float(x) for x in rows[1]] == [2.0, 0.0, 0.0, 0.0]
        assert "MACH 5.000000E-01: NONE" in block and "MACH 0.000000E+00: NONE" in block

    def test_complex_column_layout(self, tmp_path):
        """TYPE 4, NW counts words: two per entry, real then imaginary (the layout MSC wrote
        in pyNastran's bah_plane_qhh.op4: ``10 10 1 4QHH`` with column records ``j 1 20``)."""
        from sbeam.results.modal_export import write_op4
        a = np.array([[1 + 2j, 0], [3 - 4j, 5j]])
        write_op4(str(tmp_path / "c.op4"), [("QHHL", a, 1)])
        lines = (tmp_path / "c.op4").read_text().splitlines()
        assert lines[0] == "       2       2       1       4QHHL    1P,3E23.16"
        assert lines[1] == "       1       1       4"
        assert [float(lines[2][23 * c:23 * c + 23]) for c in range(3)] == [1.0, 2.0, 3.0]
        assert float(lines[3]) == -4.0
        assert lines[4] == "       2       2       2"          # column 2 starts at row 2
        assert [float(lines[5][23 * c:23 * c + 23]) for c in range(2)] == [0.0, 5.0]
        assert lines[6] == "       3       1       1"
        assert _read_op4_text(tmp_path / "c.op4")["QHHL"][4] == pytest.approx(a)

    def test_a_value_wider_than_its_field_is_refused(self, tmp_path):
        """A negative value with a three-digit exponent is 24 characters in E23.16 and
        would put every later field of the line one character out (#143 item 7)."""
        from sbeam.results.modal_export import write_op4
        a = np.array([[1.0, 0.0], [0.0, -1.25e-120]])
        with pytest.raises(ValueError, match=r"write_op4: KHH row 2 column 2 is -1\.25e-120"):
            write_op4(str(tmp_path / "w.op4"), [("KHH", a, 6)])
        assert not (tmp_path / "w.op4").exists()
        b = np.array([[1.0 - 3e-150j]])
        with pytest.raises(ValueError, match="write_op4: QHHL row 1 column 1 is -3e-150"):
            write_op4(str(tmp_path / "w.op4"), [("QHHL", b, 1)])
        write_op4(str(tmp_path / "w.op4"), [("KHH", np.array([[-1e-99], [2e120]]), 2)])
        assert len((tmp_path / "w.op4").read_text().splitlines()[2]) == 46


class TestGafFromTheCommandLine:
    def test_the_wing_deck_writes_qhhl_csv_and_the_f06_block(self, tmp_path, monkeypatch):
        """The wiring in ``main``, on the deck as written: one modal model, Q_hh on its
        modes for the seven blocks of the two MKAERO1 cards, three files and the f06
        block."""
        import sys
        import sbeam.main as main_mod
        deck = tmp_path / "wing.bdf"
        deck.write_text(GAF_WING.read_text())
        monkeypatch.setattr(sys, "argv", ["sbeam", str(deck)])
        _quiet(main_mod.main)
        op4 = _read_op4_text(tmp_path / "wing.op4")
        n = op4["MHH"][0]
        assert op4["QHHL"][:4] == (7 * n, n, 2, 4)
        assert not (tmp_path / "wing.uf").exists()
        rows = [ln.split(",") for ln in (tmp_path / "wing_qhh.csv").read_text().splitlines()
                if not ln.startswith("#")][1:]
        assert [(float(r[1]), float(r[2])) for r in rows] == [
            (0.5, 0.0), (0.5, 0.1), (0.5, 0.3), (0.5, 1.0), (0.5, 0.05), (0.0, 0.0), (0.0, 0.05)]
        f06 = (tmp_path / "wing.f06").read_text()
        block = f06[f06.index("G E N E R A L I Z E D   A E R O D Y N A M I C   F O R C E S"):]
        assert sum(ln.split()[:1] == [str(j)] for ln in block.splitlines()
                   for j in range(1, 8)) == 7
        # the blocks written are those of the modes written.  k = 0: Q = PHIAᵀ Q_aa PHIA
        cc, bulk = _quiet(parse_bdf, deck)
        gi = build_grid_index(bulk)
        from sbeam.aero.aero_model import build_aero_model
        from sbeam.aero.coupling import build_qaa
        from sbeam.aero.unsteady import build_qgg_unsteady
        from sbeam.assembly.reduction import reduce_to_aset
        aero = _quiet(build_aero_model, bulk, grid_index=gi, mach=0.5)
        red = reduce_to_aset(bulk, gi, 1)
        phia, q = op4["PHIA"][4], op4["QHHL"][4]
        steady = phia.T @ red.reduce_matrix(
            build_qaa(aero, aero.require_g_load(), aero.require_g_slope())) @ phia
        assert np.abs(q[:, :n].real - steady).max() <= 1e-10 * np.abs(steady).max()
        assert np.all(q[:, :n].imag == 0.0)
        # k = 1.0, the fourth block
        q_gg = build_qgg_unsteady(aero, 1.0, bulk.aero.refc)
        ref = phia.T @ (red.reduce_matrix(q_gg.real) + 1j * red.reduce_matrix(q_gg.imag)) @ phia
        assert np.abs(q[:, 3 * n:4 * n] - ref).max() <= 1e-10 * np.abs(ref).max()
        assert np.abs(ref.imag).max() > 0.1 * np.abs(ref).max()
