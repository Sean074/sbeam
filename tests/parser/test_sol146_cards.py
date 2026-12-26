"""The SOL 146 cards (#16): MSC layouts, and every field read or refused (SB-1)."""
import numpy as np
import pytest

from sbeam.parser.bdf_reader import parse_bulk_data
from sbeam.parser.case_control import parse_case_control

GRID = ["GRID, 1, , 0.0, 0.0, 0.0"]


def _bulk(*cards):
    return parse_bulk_data(GRID + list(cards))


class TestRead:
    def test_gust(self):
        g = _bulk("GUST, 133, 61, 1.0, 0., 1.+4").gusts[133]       # the QRG's example
        assert (g.dload, g.wg, g.x0, g.v) == (61, 1.0, 0.0, 1.0e4)

    def test_tload1_and_rload1(self):
        b = _bulk("TLOAD1, 5, 7, , LOAD, 13", "RLOAD1, 6, 7, , , 10, 2.5",
                  "DAREA, 7, 1, 3, 0.0")
        assert (b.tload1s[5].exciteid, b.tload1s[5].tid) == (7, 13)
        r = b.rload1s[6]
        assert (r.tc, r.rc, r.td, r.rd) == (10, 0.0, None, 2.5)
        assert b.dareas[7].points == [(1, 3)]

    def test_freq1_is_remark_3(self):
        f = _bulk("FREQ1, 6, 2.9, 0.5, 13").freq1s[6].frequencies()   # the QRG's example
        assert len(f) == 14 and f[0] == 2.9 and f[-1] == pytest.approx(9.4)
        assert len(_bulk("FREQ1, 6, 0.0, 0.5").freq1s[6].frequencies()) == 2   # NDF = 1

    def test_tstep_is_remark_2(self):
        """The QRG's example: 10 steps of .001 saved every 5th, then 9 of .01: output at
        t = 0, .005, .01, .02, .03 …"""
        t = _bulk("TSTEP, 2, 10, .001, 5", "+, , 9, 0.01, 1").tsteps[2]
        assert np.allclose(t.times()[:5], [0.0, 0.005, 0.01, 0.02, 0.03])
        assert t.end_time() == pytest.approx(0.1) and len(t.times()) == 12

    def test_tabdmp1_types(self):
        """Remark 10: C/C₀ = g/2 and Q = 1/g."""
        for dtype, value, g in (("G", 0.04, 0.04), ("CRIT", 0.02, 0.04), ("Q", 25.0, 0.04)):
            t = _bulk(f"TABDMP1, 2, {dtype}", f"+, 0.0, {value}, 10.0, {value}, ENDT").tabdmp1s[2]
            assert t.g(5.0) == pytest.approx(g)
        assert _bulk("TABDMP1, 2", "+, 0.0, .03, 10., .03, ENDT").tabdmp1s[2].dtype == "G"

    def test_tabdmp1_interpolates_and_extrapolates(self):
        """Remark 7: linear inside, and outside along the end segment."""
        t = _bulk("TABDMP1, 2", "+, 2.0, 0.02, 4.0, 0.04, ENDT").tabdmp1s[2]
        assert t.g(3.0) == pytest.approx(0.03) and t.g(6.0) == pytest.approx(0.06)
        assert t.extrapolated(6.0) and not t.extrapolated(3.0)

    def test_table_skip_and_descending_order(self):
        t = _bulk("TABDMP1, 2", "+, 4.0, 0.04, SKIP, 9.9, 2.0, 0.02, ENDT").tabdmp1s[2]
        assert t.fs == [2.0, 4.0] and t.gs == [0.02, 0.04]

    def test_randps_and_spectra(self):
        b = _bulk("RANDPS, 5, 3, 3, 2.0, 0.0, 4", "TABRNDG, 1020, 1, 1.3, .1",
                  "TABRND1, 4, LOG, LOG", "+, 1.0, 1.0, 10.0, 0.01, ENDT")
        assert (b.randps[5][0].j, b.randps[5][0].x, b.randps[5][0].tid) == (3, 2.0, 4)
        assert (b.tabrndgs[1020].ptype, b.tabrndgs[1020].l_over_u) == (1, 1.3)
        # LOG-LOG: a straight line on log paper, slope −2 (QRG p. 2892, remark 9)
        assert b.tabrnd1s[4].psd(np.array([2.0, 5.0])) == pytest.approx([0.25, 0.04])

    def test_tabrnd1_axes(self):
        """Remark 9, the four combinations, half-way between (1, 1) and (4, 16)."""
        for axes, expect in ((("LINEAR", "LINEAR"), 8.5), (("LOG", "LINEAR"), 8.5 if False else
                                                           1.0 + 15.0 * np.log(2.5) / np.log(4)),
                             (("LINEAR", "LOG"), 4.0), (("LOG", "LOG"), 2.5 ** 2)):
            t = _bulk(f"TABRND1, 4, {axes[0]}, {axes[1]}", "+, 1.0, 1.0, 4.0, 16.0, ENDT").tabrnd1s[4]
            assert t.psd(np.array([2.5]))[0] == pytest.approx(expect)

    def test_params(self):
        b = _bulk("PARAM, Q, 4.00747", "PARAM, MACH, 0.62", "PARAM, GUSTAERO, -1",
                  "PARAM, KDAMP, 1")
        assert (b.param_q, b.param_mach) == (4.00747, 0.62)

    def test_case_control_selectors(self):
        sc = parse_case_control(["SOL 146", "SUBCASE 1", "METHOD = 10", "SDAMP = 2000",
                                 "GUST = 1000", "DLOAD = 1001", "FREQ = 40", "TSTEP = 41",
                                 "RANDOM = 1031"]).subcases[0]
        assert (sc.sdamp_sid, sc.gust_sid, sc.dload_sid, sc.freq_sid, sc.tstep_sid,
                sc.random_sid) == (2000, 1000, 1001, 40, 41, 1031)
        assert parse_case_control(["SOL SEAERO", "SUBCASE 1"]).sol == 146


@pytest.mark.parametrize("cards, message", [
    (["GUST, 1, 2, 0.0, 0., 100."], "WG .* must be non-zero"),
    (["GUST, 1, 2, 1.0, 0., 0."], "V must be > 0"),
    (["GUST, 1, , 1.0, 0., 100."], "DLOAD must name"),
    (["GUST, 1, 2, 1.0, 0., 100., 7"], "beyond the card's layout"),
    (["GUST, 1, 2, 1.0, 0., 100.", "GUST, 1, 2, 1.0, 0., 100."], "Duplicate GUST"),
    (["TLOAD1, 5, 7, 0.1, , 13"], "DELAY = 0.1 is not supported"),
    (["TLOAD1, 5, 7, 3, , 13"], "DELAY = 3 is not supported"),
    (["TLOAD1, 5, 7, , DISP, 13"], "TYPE = DISP is enforced motion"),
    (["TLOAD1, 5, 7, , , 2.5"], "must be the ID of a TABLED1"),
    (["TLOAD1, 5, 7, , , 13, 1.0"], "US0 = 1 belongs to enforced motion"),
    (["TLOAD1, 5, 7, , , 13", "RLOAD1, 5, 7, , , 1.0"], "Duplicate dynamic load SID 5"),
    (["RLOAD1, 5, 7, , 30., 1.0"], "DPHASE = 30. is not supported"),
    (["RLOAD1, 5, 7"], "both blank or zero"),
    (["RLOAD1, 5, 7, , , 1.0, , ACCE"], "TYPE = ACCE is enforced motion"),
    (["DAREA, 3, 1, 2, 8.2"], "A = 8.2. sbeam applies no dynamic load but the gust"),
    (["DAREA, 3, 1, 0, 0.0"], "must be a component 1 to 6"),
    (["FREQ1, 6, 1.0, 0.0, 4"], "DF must be > 0"),
    (["FREQ1, 6, -1.0, 0.5, 4"], "F1 must be >= 0"),
    (["FREQ1, 6, 1.0, 0.5, 4", "FREQ1, 6, 4.0, 0.5, 4"], "Duplicate FREQ1"),
    (["TSTEP, 2, 10, 0.0"], "DT must be > 0"),
    (["TSTEP, 2, 10, .001, 5, 9"], "beyond the card's layout"),
    (["TABDMP1, 2, X", "+, 0.0, .03, 10., .03, ENDT"], "TYPE = X must be G, CRIT or Q"),
    (["TABDMP1, 2", "+, 0.0, .03, 10., .03"], "has no ENDT"),
    (["TABDMP1, 2", "+, 0.0, .03, 5.0, .03, 2.0, .03, ENDT"], "ascending or descending"),
    (["TABDMP1, 2", "+, 2.0, .03, 2.0, .05, ENDT"], "discontinuity"),
    (["TABRND1, 4, CUBIC", "+, 1., 1., 2., 1., ENDT"], "XAXIS = CUBIC"),
    (["TABRND1, 4, LOG", "+, 0., 1., 2., 1., ENDT"], "LOG axis is not positive"),
    (["TABRND1, 4", "+, 1., 1., ENDT"], "at least two entries"),
    (["TABRNDG, 9, 3, 1.3, .1"], "TYPE = 3 must be 1"),
    (["TABRNDG, 9, 1, 1.3, 0."], "WG .* must be > 0"),
    (["RANDPS, 5, 1, 2, 1.0, 0.0, 4"], "cross spectrum between two subcases"),
    (["RANDPS, 5, 1, 1, 1.0, 0.5, 4"], "X > 0 and Y = 0"),
    (["RANDPS, 5, 1, 1, 1.0, 0.0, 4", "RANDPS, 5, 1, 1, 2.0, 0.0, 4"], "Duplicate RANDPS"),
    (["PARAM, Q, 0.0"], "PARAM,Q: a value > 0"),
    (["PARAM, MACH, 0.5", "PARAM, MACH, 0.6"], "PARAM,MACH is given twice"),
    (["PARAM, KDAMP, -1"], "KDAMP,-1 is not supported"),
    (["PARAM, GUSTAERO, 2"], "must be 1 or -1"),
    (["DLOAD, 17, 1.0, 2.0, 6"], "DLOAD x1"),
    (["TLOAD2, 4, 10"], "TLOAD2 x1"),
    (["RANDT1, 5, 10, 3.2, 9.6"], "RANDT1 x1"),
    (["FREQ, 3, 2.98, 3.05"], "FREQ x1"),
])
def test_refusals(cards, message):
    with pytest.raises(ValueError, match=message):
        _bulk(*cards)


def test_param_q_in_case_control_is_refused():
    with pytest.raises(ValueError, match="PARAM,Q in case control is not read"):
        parse_case_control(["SOL 146", "PARAM,Q,4.0", "SUBCASE 1"])


def test_tabrnd1_negative_spectrum_is_refused_when_evaluated():
    t = _bulk("TABRND1, 4", "+, 1., 1., 2., 0., ENDT").tabrnd1s[4]
    with pytest.raises(ValueError, match="spectrum is negative"):
        t.psd(np.array([3.0]))
