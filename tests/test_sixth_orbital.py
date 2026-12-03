"""Tests for the Sixth Orbit Catalog (ORB6) parser.

The fixture ``data/orb6_sample.txt`` holds the 7 header lines and the first
three orbit lines of ``orb6orbits.txt``.
"""
from pathlib import Path

import numpy as np

from wds_astropy_table.sixth_orbital import parse_sixth_orbital

SAMPLE = Path(__file__).parent / "data" / "orb6_sample.txt"


def _table():
    return parse_sixth_orbital(SAMPLE)


def test_row_count():
    assert len(_table()) == 3


def test_j2000_is_columns_1_to_18():
    # B-01: j2000 used to span columns 1-20 and picked up the first digit
    # of the WDS id.
    t = _table()
    assert list(t["j2000"]) == [
        "000000.91-192955.8",
        "000019.10-441726.0",
        "000034.35-530551.8",
    ]
    for value in t["j2000"]:
        assert len(value) == 18


def test_other_fields_still_parse():
    t = _table()
    assert list(t["id"]) == ["00000-1930", "00003-4417", "00006-5306"]
    assert list(t["discoverer"]) == ["LTT 9831", "I  1477", "HJ 5437"]
    assert list(t["discoverer_normalized"]) == ["LTT9831", "I1477", "HJ5437"]
    assert list(t["hd_id"]) == [224690, 224750, 224782]
    assert t["hip_id"][1] == 25
    assert np.isclose(t["period"][0], 499.7989)
    assert list(t["period_units"]) == ["d", "y", "y"]
    assert np.isclose(t["semi_major"][1], 0.435)
    assert list(t["semi_major_units"]) == ["a", "a", "a"]
