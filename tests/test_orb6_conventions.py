"""Tests for wds_astropy_table.orb6_conventions: T0 unit codes (y / j Besselian years,
L-10; d = JD - 2400000, m = MJD, c = year / 100) and the first-order precession of the
node to J2000 (blank equinox = 2000).
"""
import numpy as np
import pytest
from astropy.time import Time

from wds_astropy_table.orb6_conventions import (precess_node, precess_position_angle,
                                                t0_error_years, t0_julian_year)


# ----------------------------------------------------------------------------- T0

def test_t0_julian_year_codes():
    values = np.array([51545.0, 51544.5, 1950.0, 1950.0, 19.5, 2000.0, 2000.0])
    codes = np.array(["d", "m", "y", "j", "c", "", "x"])
    t0, ok = t0_julian_year(values, codes)
    assert ok.tolist() == [True] * 5 + [False, False]
    assert t0[0] == pytest.approx(2000.0, abs=1e-9)          # JD 2451545.0
    assert t0[1] == pytest.approx(2000.0, abs=1e-9)          # MJD 51544.5
    # B1950.0 = JD 2433282.4235 = J1949.99979
    assert Time(1950.0, format="byear", scale="tt").jd == pytest.approx(2433282.4235, abs=1e-4)
    assert t0[2] == pytest.approx(2000.0 + (2433282.4235 - 2451545.0) / 365.25, abs=5e-7)  # JD to 1e-4 d
    assert t0[2] == pytest.approx(1949.99979, abs=1e-5)
    assert t0[3] == t0[2]                                    # j read as Besselian (L-10)
    assert t0[4] == t0[2]                                    # c: 19.5 centuries = B1950.0
    assert np.isnan(t0[5]) and np.isnan(t0[6])


def test_t0_julian_year_masked_and_broadcast():
    v = np.ma.MaskedArray([2010.0, 2011.0], mask=[False, True])
    t0, ok = t0_julian_year(v, "y")
    assert ok.tolist() == [True, False] and np.isnan(t0[1])
    t0, ok = t0_julian_year(55000.0, "m")
    assert np.ndim(t0) == 0 and bool(ok)


def test_t0_error_years():
    err = t0_error_years([0.5, 365.25, 365.25, 0.02, 0.01, 1.0, np.nan],
                         [2000.0] * 7, ["y", "d", "m", "j", "c", "", "y"])
    np.testing.assert_allclose(err[:5], [0.5, 1.0, 1.0, 0.02, 1.0])
    assert np.isnan(err[5]) and np.isnan(err[6])


# ----------------------------------------------------------------------------- precession

def test_precess_node_unchanged_for_2000_and_blank():
    node = np.array([10.0, 200.0])
    eq = np.ma.MaskedArray([2000, 0], mask=[False, True])
    np.testing.assert_array_equal(precess_node(node, eq, [57.0, 57.0], [68.7, 68.7]), node)
    # no position needed when nothing moves
    assert precess_node(10.0, 2000, np.nan, np.nan) == 10.0


def test_precess_node_hand_worked_1950():
    """KUI 13BC (equinox 1950, ra 57.0077, dec +68.6778): by hand,
    0.0055667 deg/yr x sin(57.0077) / cos(68.6778) x 50 yr
    = 0.0055667 x 0.83887 / 0.36360 x 50 = +0.6422 deg; the node increases."""
    got = precess_node(46.2, 1950, 57.00770833333333, 68.67780555555557)
    assert got - 46.2 == pytest.approx(0.6422, abs=2e-4)
    # equinox 1900 doubles it; a negative ra flips the sign
    assert precess_node(46.2, 1900, 57.0077, 68.6778) - 46.2 == pytest.approx(1.2844, abs=4e-4)
    assert precess_node(46.2, 1950, -57.0077, 68.6778) - 46.2 == pytest.approx(-0.6422, abs=2e-4)


def test_precess_position_angle_round_trip():
    pa = precess_position_angle(100.0, 2000.0, 2027.0, 210.0, -40.0)
    assert precess_position_angle(pa, 2027.0, 2000.0, 210.0, -40.0) == pytest.approx(100.0)
