"""Tests for wds_astropy_table.wds_prepare on hand-checked values and the WDS sample in tests/data/."""
import astropy.units as u
import numpy as np
import pytest
from astropy.coordinates import SkyCoord

from wds_astropy_table.wds_prepare import (NOTE_CODES, is_multiple_label, normalise_components,
                                           note_flags, parse_arcsec_coords, prepare_wds,
                                           proper_motions, split_components)

MAS_DEG = 1.0 / 3.6e6


# --------------------------------------------------------------------------- coordinates

@pytest.mark.parametrize("s, ra, dec", [
    ("000006.64+752859.8", 0.027667, 75.483278),
    # 00h01m13.19s = 0.304958 deg; +13 58 30.3 = 13.975083 deg
    ("000113.19+135830.3", 0.304958, 13.975083),
    # 04h15m16.32s = 63.818000 deg; -07 39 10.3 = -7.652861 deg
    ("041516.32-073910.3", 63.818000, -7.652861),
])
def test_parse_arcsec_coords_hand_checked(s, ra, dec):
    r, d, ok, prec = parse_arcsec_coords(np.array([s]))
    assert ok[0] and prec[0] == "full"
    assert r[0] == pytest.approx(ra, abs=1e-6)
    assert d[0] == pytest.approx(dec, abs=1e-6)


def test_parse_arcsec_coords_negative_zero_degrees():
    # -00 20 37.6: the sign must survive a zero degrees field
    r, d, ok, _ = parse_arcsec_coords(np.array(["000010.39-002037.6"]))
    assert ok[0]
    assert d[0] == pytest.approx(-(20 / 60 + 37.6 / 3600), abs=1e-9)
    assert r[0] == pytest.approx(15 * 10.39 / 3600, abs=1e-9)


@pytest.mark.parametrize("s", ["001453.  +461002. ", "001453.  +461002.", "003000.28+625018. "])
def test_parse_arcsec_coords_reduced(s):
    r, d, ok, prec = parse_arcsec_coords(np.array([s]))
    assert ok[0] and prec[0] == "reduced"
    assert np.isfinite(r[0]) and np.isfinite(d[0])


def test_parse_arcsec_coords_reduced_value():
    r, d, _, _ = parse_arcsec_coords(np.array(["001453.  +461002. "]))
    assert r[0] == pytest.approx(15 * (14 / 60 + 53 / 3600), abs=1e-9)
    assert d[0] == pytest.approx(46 + 10 / 60 + 2 / 3600, abs=1e-9)


@pytest.mark.parametrize("s", ["       .         . ", "       .         .", "", "garbage",
                               "250000.00+000000.0", "000000.00+000000.0X"])
def test_parse_arcsec_coords_blank_or_malformed(s):
    r, d, ok, prec = parse_arcsec_coords(np.array([s]))
    assert not ok[0] and prec[0] == "none"
    assert np.isnan(r[0]) and np.isnan(d[0])


def test_parse_arcsec_coords_matches_skycoord(wds_raw):
    s = np.asarray(wds_raw["j2000"], dtype=str)
    ra, dec, ok, _ = parse_arcsec_coords(s)
    assert ok.sum() == len(s) - 1  # one blank coordinate in the sample
    sk = [x.strip() for x in s[ok]]
    ra_str = [f"{x[0:2]}h{x[2:4]}m{x[4:9].strip()}s" for x in sk]
    dec_str = [f"{x[9]}{x[10:12]}d{x[12:14]}m{x[14:].strip()}s" for x in sk]
    ref = SkyCoord(ra_str, dec_str, unit=(u.hourangle, u.deg))
    assert np.max(np.abs(ref.ra.deg - ra[ok])) < MAS_DEG
    assert np.max(np.abs(ref.dec.deg - dec[ok])) < MAS_DEG


# --------------------------------------------------------------------------- components

def test_normalise_components():
    got = normalise_components(np.array(["", "Aa1,2", "Ab1,2", "AB,C", " AB ", "Aa,Ab"]))
    assert list(got) == ["AB", "Aa1,Aa2", "Ab1,Ab2", "AB,C", "AB", "Aa,Ab"]


SPLIT_CASES = [("AB", "A", "B"), ("AC", "A", "C"), ("BC", "B", "C"), ("AB,C", "AB", "C"),
               ("A,BC", "A", "BC"), ("Aa,Ab", "Aa", "Ab"), ("Aa1,Aa2", "Aa1", "Aa2"),
               ("AB,CD", "AB", "CD")]


def test_split_components():
    comp = np.array([c for c, _, _ in SPLIT_CASES])
    pri, sec = split_components(comp)
    assert list(pri) == [p for _, p, _ in SPLIT_CASES]
    assert list(sec) == [s for _, _, s in SPLIT_CASES]
    rejoined = [p + s if "," not in c else f"{p},{s}" for c, p, s in zip(comp, pri, sec)]
    assert rejoined == list(comp)


def test_is_multiple_label():
    labels = np.array(["A", "Aa", "Aa1", "AB", "BC", "CD"])
    assert list(is_multiple_label(labels)) == [False, False, False, True, True, True]


# --------------------------------------------------------------------------- notes, PM

def test_note_flags():
    flags = note_flags(np.array(["NO P"]))
    assert set(flags) == set(NOTE_CODES.values())
    on = {k for k, v in flags.items() if v[0]}
    assert on == {"note_N", "note_O", "note_P"}


def test_note_flags_any_position():
    flags = note_flags(np.array(["   P", "P   ", "    ", ""]))
    assert list(flags["note_P"]) == [True, True, False, False]


def test_proper_motions():
    pm = proper_motions(np.array([34.0, 34.0, np.nan, -0.0]), np.array([False, True, False, True]))
    assert pm.unit == u.mas / u.yr
    assert pm[0].value == 34 and pm[1].value == 340
    assert pm.mask.tolist() == [False, False, True, False]


# --------------------------------------------------------------------------- prepare_wds

def test_prepare_wds_no_rows_dropped(wds_raw, wds_table):
    assert len(wds_table) == len(wds_raw) == 22
    assert list(wds_table["wds_row"]) == list(range(22))


def test_prepare_wds_pair_key_unique_except_planted_duplicate(wds_table):
    keys, counts = np.unique(wds_table["pair_key"], return_counts=True)
    assert list(keys[counts > 1]) == ["00140+2507POU10AB"]
    dup = wds_table[wds_table["key_duplicate"]]
    assert len(dup) == 2 and set(dup["wds_id"]) == {"00140+2507"}


def test_prepare_wds_system_sizes(wds_table):
    es = wds_table[wds_table["discoverer"] == "ES2543"]
    assert list(es["components"]) == ["AB", "AC"]
    assert list(es["n_pairs_in_system"]) == [2, 2]
    single = wds_table[wds_table["wds_id"] == "00000+7530"]
    assert single["n_pairs_in_system"][0] == 1


def test_prepare_wds_components(wds_table):
    t = {(r["wds_id"], r["discoverer"]): r for r in wds_table}
    blank = t[("00000+7530", "A1248")]
    assert blank["components_raw"] == "" and blank["components"] == "AB"
    algol = t[("03082+4057", "CSI1")]
    assert algol["components"] == "Aa1,Aa2"
    assert (algol["primary_label"], algol["secondary_label"]) == ("Aa1", "Aa2")
    abc = t[("00024+1047", "BGH1")]
    assert abc["components"] == "AB,C" and abc["primary_is_multiple"]
    assert abc["involves_multiple"] and not abc["secondary_is_multiple"]
    eri = wds_table[(wds_table["wds_id"] == "04153-0739") & (wds_table["components"] == "A,BC")][0]
    assert eri["secondary_is_multiple"] and not eri["primary_is_multiple"]


def test_prepare_wds_proper_motions(wds_table):
    pm_unit = u.mas / u.yr
    for c in ["pri_pmra", "pri_pmdec", "sec_pmra", "sec_pmdec"]:
        assert wds_table[c].unit == pm_unit
    first = wds_table[0]  # 00000+7530: +034+005, no secondary PM, no P
    assert first["pri_pmra"] == 34 and first["pri_pmdec"] == 5
    assert wds_table["sec_pmra"].mask[0] and wds_table["sec_pmdec"].mask[0]
    # 40 Eri A,BC with note P: -224-342 / -223-338 -> x10
    eri = wds_table[(wds_table["wds_id"] == "04153-0739") & (wds_table["components"] == "A,BC")][0]
    assert eri["note_P"]
    assert (eri["pri_pmra"], eri["pri_pmdec"]) == (-2240, -3420)
    assert (eri["sec_pmra"], eri["sec_pmdec"]) == (-2230, -3380)
    assert wds_table["note_P"].sum() == 3


def test_prepare_wds_units_and_masks(wds_table):
    assert wds_table["ra"].unit == u.deg and wds_table["dec"].unit == u.deg
    assert wds_table["first_date"].unit == u.yr
    assert wds_table["first_pa"].unit == u.deg and wds_table["last_sep"].unit == u.arcsec
    assert wds_table["pri_mag"].unit == u.mag
    blank = wds_table[wds_table["wds_id"] == "00123-2729"][0]
    assert not blank["coord_ok"] and blank["coord_precision"] == "none"
    assert wds_table["ra"].mask[wds_table["wds_id"] == "00123-2729"].all()
    prec = dict(zip(*np.unique(wds_table["coord_precision"], return_counts=True)))
    assert prec == {"full": 19, "reduced": 2, "none": 1}
    assert wds_table["num_obs"].dtype.kind == "i"


def test_prepare_wds_negative_placeholders_masked():
    from astropy.table import Table
    raw = Table({"id": ["00109+3602"], "discoverer": ["HJ 5450"], "components": [""],
                 "first_date": [-1], "last_date": [-1], "num_obs": [0], "first_pa": [-1],
                 "last_pa": [-1], "first_sep": [-1.0], "last_sep": [-1.0], "pri_mag": [9.0],
                 "sec_mag": [np.nan], "spectral": [""], "pri_pm_ra": [np.nan],
                 "pri_pm_dec": [np.nan], "sec_pm_ra": [np.nan], "sec_pm_dec": [np.nan],
                 "dm": [""], "notes": [""], "j2000": ["001054.00+360200.0"]})
    t = prepare_wds(raw)
    for c in ["first_date", "last_date", "first_pa", "last_pa", "first_sep", "last_sep",
              "sec_mag", "pri_pmra"]:
        assert t[c].mask[0], c
    assert t["num_obs"][0] == 0 and not t["pri_mag"].mask[0]

