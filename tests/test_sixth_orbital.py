"""Tests for the Sixth Orbit Catalog (ORB6) parser.

The fixture ``data/orb6_sample.txt`` holds the 7 header lines and 31 byte-exact orbit
lines in catalogue order, shared with the conditioning tests. Among them: the first three
orbit lines of ``orb6orbits.txt`` and six lines that exercise the column boundaries:
MKT 11Aa,Ab (period error spilling into col 105), MSH 1 (a error from col 116, T0 error
from col 176), LSC 10Aa,Ab (node and omega 'q' flags), STF 73AB (5-digit period from
col 81), STF 295 (4-digit period error from col 94) and STT 73A (node '*' flag).
"""
from pathlib import Path

import numpy as np
import pytest

from wds_astropy_table.orb6_prepare import PERIOD_UNITS
from wds_astropy_table.sixth_orbital import parse_sixth_orbital

SAMPLE = Path(__file__).parent / "data" / "orb6_sample.txt"


def _table():
    return parse_sixth_orbital(SAMPLE)


def test_row_count():
    assert len(_table()) == 31


def test_j2000_is_columns_1_to_18():
    # L-11: j2000 used to span columns 1-20 and picked up the first digit
    # of the WDS id.
    t = _table()
    assert list(t["j2000"][:3]) == [
        "000000.91-192955.8",
        "000019.10-441726.0",
        "000034.35-530551.8",
    ]
    for value in t["j2000"]:
        # 18 characters, or fewer when trailing blanks of a reduced-precision
        # position are stripped; never the WDS id's first digit
        assert len(value) <= 18 and value[-1] in ".0123456789"


def test_other_fields_still_parse():
    t = _table()
    assert list(t["id"][:3]) == ["00000-1930", "00003-4417", "00006-5306"]
    assert list(t["discoverer"][:3]) == ["LTT 9831", "I  1477", "HJ 5437"]
    assert list(t["discoverer_normalized"][:3]) == ["LTT9831", "I1477", "HJ5437"]
    assert list(t["hd_id"][:3]) == [224690, 224750, 224782]
    assert t["hip_id"][1] == 25
    assert np.isclose(t["period"][0], 499.7989)
    assert list(t["period_units"][:3]) == ["d", "y", "y"]
    assert np.isclose(t["semi_major"][1], 0.435)
    assert list(t["semi_major_units"][:3]) == ["a", "a", "a"]


def _row(t, discoverer):
    idx = list(t["discoverer"]).index(discoverer)
    return t[idx]


def test_period_starts_at_column_81():
    # L-11: period used to start at col 82 and lost the leading digit of
    # 5-digit periods (STF 73AB: 61183 d read as 1183 d).
    r = _row(_table(), "STF  73AB")
    assert r["period"] == 61183.0
    assert r["period_units"] == "d"


def test_period_error_starts_at_column_94():
    # L-11: period_error used to start at col 95 (STF 295: 775.8156).
    t = _table()
    assert np.isclose(_row(t, "STF 295")["period_error"], 1775.8156)
    # Over-precise values spill into separator col 105; keep the last digit.
    assert np.isclose(_row(t, "MKT  11Aa,Ab")["period_error"], 0.0043829)


def test_semi_major_and_t0_errors():
    # L-11: semi_major_error started at col 117 and time_periastron_error
    # at col 177 instead of T116 / T176.
    r = _row(_table(), "MSH   1")
    assert r["semi_major_units"] == "m"
    assert np.isclose(r["semi_major"], 383.3386)
    assert np.isclose(r["semi_major_error"], 176.4257)
    assert r["time_periastron_units"] == "d"
    assert np.isclose(r["time_periastron_error"], 9999.99)


def test_node_and_omega_flags_are_separate_columns():
    # L-11: the flag character after node (col 152) and omega (col 214)
    # used to be read as part of the number, masking the value.
    t = _table()
    r = _row(t, "LSC  10Aa,Ab")
    assert np.isclose(r["node"], 134.0)
    assert r["node_flag"] == "q"
    assert np.isclose(r["lon_periastron"], 356.3)
    assert r["lon_periastron_flag"] == "q"
    r = _row(t, "STT  73A")
    assert np.isclose(r["node"], 296.0)
    assert r["node_flag"] == "*"
    assert r["lon_periastron_flag"] == ""
    assert _row(t, "STF 295")["node_flag"] == ""


def test_trailing_fields():
    t = _table()
    r = _row(t, "STF 295")
    assert np.isclose(r["eccentricity"], 0.80099)
    assert np.isclose(r["lon_periastron"], 117.242)
    assert np.isclose(r["lon_periastron_error"], 41.718)
    assert r["last_date"] == 2012
    assert r["grade"] == 5
    assert r["notes"] == "n"
    assert r["reference"] == "Izm2019"
    assert r["orbit_image"] == "wds02412-0042a.png"
    assert _row(t, "I  1477")["equinox"] == 2000


def test_numeric_fields_parse_in_fixture():
    # Every non-blank numeric field in the fixture must parse.
    t = _table()
    rows = np.isin(np.asarray(t["discoverer"]),
                   ["I  1477", "HJ 5437", "MKT  11Aa,Ab", "MSH   1", "LSC  10Aa,Ab",
                    "STF  73AB", "STF 295"])
    assert rows.sum() == 7
    for col in ["period", "period_error", "semi_major", "semi_major_error",
                "inclination", "node", "time_periastron", "eccentricity",
                "lon_periastron"]:
        assert np.isfinite(np.asarray(t[col][rows], dtype=float)).all(), col


# ------------------------------------------- the same boundaries after prepare_orb6

def _prepared_row(t, designation):
    sel = np.asarray(t["designation_raw"]) == designation
    assert sel.sum() == 1, designation
    return t[sel][0]


def test_prepared_period_and_error_full_width(boundary_table):
    stf295 = _prepared_row(boundary_table, "STF 295")
    assert stf295["period_units_raw"] == "y"
    assert stf295["period"] == pytest.approx(3193.9628)
    assert stf295["period_error"] == pytest.approx(1775.8156)  # yr; was 775.8156
    stf73 = _prepared_row(boundary_table, "STF  73AB")
    assert stf73["period_units_raw"] == "d"
    assert stf73["period"] == pytest.approx(61183.0 * PERIOD_UNITS["d"])  # was 1183 d


def test_prepared_node_and_omega_flags(boundary_table):
    lsc = _prepared_row(boundary_table, "LSC  10Aa,Ab")
    assert lsc["node"] == pytest.approx(134.0)
    assert lsc["node_flag"] == "q"
    assert lsc["lon_periastron"] == pytest.approx(356.3)
    assert lsc["lon_periastron_flag"] == "q"
    stt = _prepared_row(boundary_table, "STT  73A")
    assert stt["node"] == pytest.approx(296.0)
    assert stt["node_flag"] == "*"
    assert stt["lon_periastron_flag"] == ""
    assert boundary_table["node"].unit == "deg"
    assert not np.ma.getmaskarray(boundary_table["node"]).any()
    assert not np.ma.getmaskarray(boundary_table["lon_periastron"]).any()
