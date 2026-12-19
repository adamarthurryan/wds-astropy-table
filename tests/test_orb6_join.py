"""Tests for wds_astropy_table.orb6_join (the tiered join of ORB6 to WDS)."""
import numpy as np
from astropy.table import Table

from wds_astropy_table.orb6_join import join_summary, join_to_wds


def _row(t: Table, designation: str, wds_id: str | None = None):
    sel = np.asarray(t["designation_raw"]) == designation
    if wds_id is not None:
        sel &= np.asarray(t["wds_id"]) == wds_id
    assert sel.sum() == 1, designation
    return t[sel][0]


# ----------------------------------------------------------------------- join_to_wds

def test_join_exact(orb6_joined, wds_table):
    for desig, key in [("HO    3AB", "00335+4006HO3AB"),
                       ("CSI   1Aa1,2", "03082+4057CSI1Aa1,Aa2"),
                       ("LAB   2Aa,Ab", "03082+4057LAB2Aa,Ab"),
                       ("STF 518BC", "04153-0739STF518BC")]:
        r = _row(orb6_joined, desig)
        assert r["join_method"] == "exact"
        assert wds_table["pair_key"][r["wds_row"]] == key


def test_join_tier3_non_wds_name_single_pair_system(orb6_joined, wds_table):
    r = _row(orb6_joined, "BD+36  212")
    assert r["join_method"] == "id_only_single_pair"
    assert wds_table["pair_key"][r["wds_row"]] == "01155+3745SHY121AB"


def test_join_non_wds_name_two_pair_system_is_none(orb6_joined):
    # 00490+1656 has BUP 12 AB and AC; '64 Psc Aa,Ab' matches neither
    r = _row(orb6_joined, "64 Psc Aa,Ab")
    assert r["join_method"] == "none"
    assert np.ma.is_masked(r["wds_row"])


def test_join_wds_designation_never_tier3(orb6_joined):
    # L-09: 00335+4006 has one WDS pair (HO 3 AB), but HO 3 Aa,Ab and Aa1,Aa2 are
    # real WDS designations of *other* pairs, so they must not join at tier 3.
    for desig in ("HO    3Aa,Ab", "HO    3Aa1,Aa2"):
        r = _row(orb6_joined, desig)
        assert r["join_method"] == "none", desig


def test_join_blank_components_skip_tier2(orb6_joined):
    # L-09: '107 Psc' has blank raw components (normalised to AB). It must not join
    # HJ 2071 AB at tier 2 (107 Psc is an astrometric orbit, a = 4.55 mas; HJ 2071 AB is a
    # 54" pair). Its system 01425+2016 has more than one WDS pair, so tier 3 does not apply.
    r = _row(orb6_joined, "107 Psc")
    assert r["join_method"] == "none"
    assert np.ma.is_masked(r["wds_row"])
    assert r["wds_system_exists"]


def test_join_blank_components_tier2_synthetic_skipped():
    wds = Table({"wds_row": np.arange(2, dtype=np.int64), "wds_id": ["11111+1111"] * 2,
                 "discoverer": ["STF1", "STF1"], "components": ["AB", "AC"]})
    wds["pair_key"] = [i + d + c for i, d, c in zip(wds["wds_id"], wds["discoverer"],
                                                     wds["components"])]
    orb = Table({"wds_id": ["11111+1111", "11111+1111"], "discoverer": ["FIN9", "FIN9"],
                 "components_raw": ["", "AB"], "components": ["AB", "AB"]})
    j = join_to_wds(orb, wds)
    assert j["join_method"].tolist() == ["none", "id+components"]


def test_join_no_wds_system_is_none(orb6_joined):
    for desig in ("LTT 9831", "alp Phe"):
        r = _row(orb6_joined, desig)
        assert r["join_method"] == "none"
        assert not r["wds_system_exists"]


def test_join_wds_system_exists(orb6_joined):
    assert _row(orb6_joined, "64 Psc Aa,Ab")["wds_system_exists"]  # system exists, not matched
    assert _row(orb6_joined, "HO    3AB")["wds_system_exists"]


def test_join_each_row_once_and_consistent(orb6_table, orb6_joined):
    assert len(orb6_joined) == len(orb6_table)
    assert np.array_equal(orb6_joined["orb6_row"], orb6_table["orb6_row"])
    unjoined = np.asarray(orb6_joined["join_method"]) == "none"
    assert np.array_equal(np.ma.getmaskarray(orb6_joined["wds_row"]), unjoined)
    assert "wds_row" not in orb6_table.colnames  # input not modified


def test_join_tier3_uses_given_discoverer_set(orb6_table, wds_table):
    # If 'BD+36' were a known WDS discoverer code (e.g. from the full catalogue),
    # the row would no longer qualify for tier 3.
    known = set(np.asarray(wds_table["discoverer"]).tolist()) | {"BD+36"}
    j = join_to_wds(orb6_table, wds_table, wds_discoverers=known)
    assert _row(j, "BD+36  212")["join_method"] == "none"


def test_join_tier2_synthetic():
    # SYNTHETIC tables (not catalogue lines): tier 2 joins on wds_id + components when the
    # ORB6 discoverer differs from WDS's; it never overrides an exact join, and it is not
    # used when the id+components match is ambiguous (two different WDS pairs).
    wds = Table({
        "wds_row": np.arange(5, dtype=np.int64),
        "wds_id": ["11111+1111", "11111+1111", "22222+2222", "22222+2222", "33333+3333"],
        "discoverer": ["STF1", "STF1", "BU2", "A3", "HU4"],
        "components": ["AB", "Aa,Ab", "AB", "AB", "AB"],
    })
    wds["pair_key"] = [i + d + c for i, d, c in zip(wds["wds_id"], wds["discoverer"],
                                                     wds["components"])]
    orb = Table({
        "wds_id": ["11111+1111", "11111+1111", "22222+2222", "33333+3333"],
        "discoverer": ["FIN9", "STF1", "FIN9", "HU4"],
        "components": ["Aa,Ab", "Aa,Ab", "AB", "Aa,Ab"],
    })
    orb["components_raw"] = orb["components"]  # non-blank, so tier 2 applies
    j = join_to_wds(orb, wds)
    assert j["join_method"].tolist() == ["id+components", "exact", "none", "none"]
    assert j["wds_row"][0] == 1 and j["wds_row"][1] == 1


def test_join_summary(orb6_joined):
    s = join_summary(orb6_joined)
    assert sum(s[m] for m in ("exact", "id+components", "id_only_single_pair", "none")) \
        == len(orb6_joined)
    assert s["none"] == s["none_no_wds_system"] + s["none_not_matched"]
    assert s["none_no_wds_system"] >= 2  # LTT 9831, alp Phe
