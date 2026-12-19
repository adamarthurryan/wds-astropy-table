"""Tests for wds_astropy_table.orb6_prepare (ORB6 preparation)."""
import numpy as np
import pytest
from astropy.table import Table

from wds_astropy_table.orb6_prepare import (PERIOD_UNITS, SEMI_MAJOR_UNITS, convert_units,
                                            flag_preferred, split_designation)


def _row(t: Table, designation: str, wds_id: str | None = None):
    sel = np.asarray(t["designation_raw"]) == designation
    if wds_id is not None:
        sel &= np.asarray(t["wds_id"]) == wds_id
    assert sel.sum() == 1, designation
    return t[sel][0]


# ----------------------------------------------------------------------- split_designation

def test_split_designation_wds_name():
    disc, comp = split_designation(np.array(["HO    3Aa,Ab   "]))
    assert (disc[0], comp[0]) == ("HO3", "Aa,Ab")


def test_split_designation_non_wds_name_is_meaningless():
    # Pinned on purpose: the 7-character split of another catalogue's name gives
    # meaningless parts; the join must not rely on them (tier 3 handles such rows).
    disc, comp = split_designation(np.array(["LTT 9831       ", "107 Psc", "STF2912Ba,Bb"]))
    assert (disc[0], comp[0]) == ("LTT983", "1")
    assert (disc[1], comp[1]) == ("107Psc", "")
    assert (disc[2], comp[2]) == ("STF2912", "Ba,Bb")


# ----------------------------------------------------------------------- convert_units

@pytest.mark.parametrize("value, code, table, expected", [
    (499.7989, "d", PERIOD_UNITS, 1.36838),
    (1.0, "c", PERIOD_UNITS, 100.0),
    (24.0 * 365.25, "h", PERIOD_UNITS, 1.0),
    (2.80380, "a", SEMI_MAJOR_UNITS, 2.80380),
    (75.0, "m", SEMI_MAJOR_UNITS, 0.075),
    (2.0, "M", SEMI_MAJOR_UNITS, 120.0),
])
def test_convert_units(value, code, table, expected):
    out = convert_units(np.array([value]), np.array([code]), table)
    assert not np.ma.getmaskarray(out)[0]
    assert out[0] == pytest.approx(expected, rel=1e-5)


def test_convert_units_blank_unknown_or_missing_is_masked():
    out = convert_units(np.array([10.0, 10.0, np.nan, 10.0]), np.array(["", "x", "y", "y"]),
                        PERIOD_UNITS)
    assert np.ma.getmaskarray(out).tolist() == [True, True, True, False]


# ----------------------------------------------------------------------- prepare_orb6

def test_prepare_orb6_keeps_rows_and_units(orb6_raw, orb6_table):
    assert len(orb6_table) == len(orb6_raw) == 31
    assert orb6_table["period"].unit == "yr"
    assert orb6_table["semi_major"].unit == "arcsec"
    ltt = _row(orb6_table, "LTT 9831")
    assert ltt["period"] == pytest.approx(1.36838, rel=1e-5)
    assert ltt["semi_major"] == pytest.approx(14.31)  # coded "a" in the catalogue
    alp = _row(orb6_table, "alp Phe")
    assert alp["semi_major"] == pytest.approx(0.1035)  # 103.5 mas


def test_prepare_orb6_every_unit_code_in_fixture(orb6_table):
    assert set(orb6_table["period_units_raw"]) == {"y", "d", "c", "h", "m", ""}
    assert set(orb6_table["semi_major_units_raw"]) == {"a", "m", "M", ""}
    blank_p = np.asarray(orb6_table["period_units_raw"]) == ""
    assert np.ma.getmaskarray(orb6_table["period"])[blank_p].all()
    blank_a = np.asarray(orb6_table["semi_major_units_raw"]) == ""
    assert np.ma.getmaskarray(orb6_table["semi_major"])[blank_a].all()
    lds = _row(orb6_table, "LDS 494AC")  # alp Cen + Proxima: a in arcminutes, P in centuries
    assert lds["semi_major_units_raw"] == "M" and lds["semi_major"] > 60.0
    # time_periastron is not converted; the undocumented 'j' code is kept as is
    luh = _row(orb6_table, "LUH  16")
    assert luh["time_periastron_units"] == "j"
    assert 2000 < luh["time_periastron"] < 2030


def test_prepare_orb6_components_normalised(orb6_table):
    assert _row(orb6_table, "CSI   1Aa1,2")["components"] == "Aa1,Aa2"
    assert _row(orb6_table, "HO    3AB")["components"] == "AB"
    assert _row(orb6_table, "STF 326AB")["components"] == "AB"
    assert _row(orb6_table, "107 Psc")["components"] == "AB"  # blank -> AB
    assert _row(orb6_table, "107 Psc")["components_raw"] == ""


def test_j2000_parses_for_every_fixture_row(orb6_table):
    # L-11: j2000 is cols 1-18
    assert orb6_table["coord_ok"].all()
    stf = _row(orb6_table, "STF2912Ba,Bb")
    assert stf["coord_precision"] == "reduced"
    alg = _row(orb6_table, "LAB   2Aa,Ab")
    assert alg["ra"] == pytest.approx(15 * (3 + 8 / 60 + 10.13 / 3600))
    assert alg["dec"] == pytest.approx(40 + 57 / 60 + 20.3 / 3600)


# ----------------------------------------------------------------------- flag_preferred

def _groups(t: Table) -> np.ndarray:
    return np.array([f"{a}|{b}|{c}" for a, b, c in zip(t["wds_id"], t["discoverer"], t["components"])])


def test_flag_preferred_one_per_group(orb6_table):
    groups = _groups(orb6_table)
    pref = np.asarray(orb6_table["orbit_preferred"])
    for g in np.unique(groups):
        assert pref[groups == g].sum() == 1, g


def test_flag_preferred_fixture_duplicates(orb6_table):
    t = orb6_table
    # YR 1Aa,Ab: grade 2 (last 2020) beats grade 4 (no last date)
    yr = t[np.asarray(t["designation_raw"]) == "YR    1Aa,Ab"]
    assert yr["grade"].tolist() == [4, 2]
    assert yr["orbit_preferred"].tolist() == [False, True]
    # STF 13: equal grade 4, later last_date (2016 vs 2013) wins
    stf = t[np.asarray(t["designation_raw"]) == "STF  13"]
    assert stf["last_date"].tolist() == [2016, 2013]
    assert stf["orbit_preferred"].tolist() == [True, False]


def test_flag_preferred_rule():
    t = Table({
        "wds_id": ["X"] * 9,
        "discoverer": ["D"] * 9,
        "components": ["AB", "AB", "AC", "AC", "AD", "AD", "AE", "AE", "AE"],
        "grade": [3, 2, 4, 4, 8, 5, 7, 9, 9],
        "last_date": np.ma.MaskedArray([2020, 2000, 2000, 2010, 2020, 1990, 2020, 0, 0],
                                       mask=[0, 0, 0, 0, 0, 0, 0, 1, 1]),
    })
    pref = flag_preferred(t)
    assert pref.tolist() == [False, True,   # grade 2 beats grade 3
                             False, True,   # equal grade: later last_date
                             False, True,   # grade 5 beats grade 8
                             True, False, False]  # 7/8/9 tied last: date, then file order
