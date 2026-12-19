"""ORB6 time and equinox conventions: the periastron time T0 from its unit code, and the
first-order precession of a node or position angle to J2000.

Conventions of the ORB6 / USNO ephemeris:
* T0 codes: y = Besselian year, j = Besselian year (L-10), d = JD - 2400000,
  m = MJD, c = Besselian year / 100.
* Node: for the orbit's equinox (blank = 2000). Precessed to J2000 to first order,
  Omega_2000 = Omega_eq + n sin(ra) sec(dec) (2000 - eq), n = 20.04"/yr; the USNO
  ephemeris applies the same to its dates (theta for the equinox of date).
"""
from __future__ import annotations

import numpy as np
from astropy.time import Time

T0_CODES = ("y", "j", "d", "m", "c")
JD_OFFSET = {"d": 2_400_000.0, "m": 2_400_000.5}
# General precession in right ascension n (arcsec/yr): a position angle at (ra, dec)
# changes by n sin(ra) sec(dec) per year of equinox (L-10).
PRECESSION_N_ARCSEC_PER_YR = 20.04
PRECESSION_PA_DEG_PER_YR = PRECESSION_N_ARCSEC_PER_YR / 3600.0
NODE_EQUINOX_DEFAULT = 2000.0     # blank equinox (L-10)


def _float(x) -> np.ndarray:
    """Float64 array with masked entries as NaN."""
    return np.asarray(np.ma.filled(np.ma.asarray(x, dtype=float), np.nan), dtype=float)


def _codes(code, shape) -> np.ndarray:
    c = np.ma.filled(np.ma.asarray(code, dtype=str), "")
    return np.broadcast_to(np.strings.strip(np.asarray(c, dtype=str)), shape)


def t0_julian_year(value, code) -> tuple[np.ndarray, np.ndarray]:
    """T0 in Julian years and an ok flag. y and j (L-10): Besselian year; d: JD - 2400000;
    m: MJD; c: Besselian year / 100 (orb6format.txt: "centuries"). Blank or unknown code,
    or a missing value: NaN, ok False. Converted with astropy.time.Time (scale TT, so
    that far dates raise no UTC warnings; the scale cancels in t - T0)."""
    v = _float(value)
    v, c = np.broadcast_arrays(v, _codes(code, np.shape(v)))
    out = np.full(v.shape, np.nan)
    for codes, fmt in ((("y", "j"), "byear"), (("c",), "byear"), (("d", "m"), "jd")):
        sel = np.isin(c, codes) & np.isfinite(v)
        if not sel.any():
            continue
        x = v[sel]
        if codes == ("c",):
            x = x * 100.0
        elif fmt == "jd":
            x = x + np.vectorize(JD_OFFSET.get)(c[sel])
        out[sel] = Time(x, format=fmt, scale="tt").jyear
    return out, np.isfinite(out)


def t0_error_years(error, value, code) -> np.ndarray:
    """T0's error in years (d, m: days / 365.25; y, j: as given; c: x100). NaN where the
    error is missing or the code is blank or unknown. ``value`` is not needed by these
    linear conversions; it is kept for the interface."""
    err = _float(error)
    err, _, c = np.broadcast_arrays(err, _float(value), _codes(code, np.shape(err)))
    factor = np.select([np.isin(c, ("y", "j")), np.isin(c, ("d", "m")), c == "c"],
                       [1.0, 1 / 365.25, 100.0], np.nan)
    return err * factor


def precess_position_angle(angle_deg, from_year, to_year, ra_deg, dec_deg) -> np.ndarray:
    """A position angle (or node) for equinox ``from_year`` carried to equinox
    ``to_year``, first order: + n sin(ra) sec(dec) (to - from), n = 20.04"/yr (deg).
    Enough here: the largest ORB6 change, 1900 -> 2000 at dec 69 deg, is about 1.4 deg."""
    ra, dec = np.radians(_float(ra_deg)), np.radians(_float(dec_deg))
    dt = _float(to_year) - _float(from_year)
    return _float(angle_deg) + PRECESSION_PA_DEG_PER_YR * np.sin(ra) / np.cos(dec) * dt


def precess_node(node_deg, equinox, ra_deg, dec_deg) -> np.ndarray:
    """Omega (deg) for J2000 from Omega for the orbit's equinox, with ra, dec the ORB6
    J2000 position (deg). A blank (NaN or masked) equinox is taken as 2000, as the USNO
    ephemeris does (L-10); the node is then unchanged, as for equinox 2000, and
    the position is not needed. Not wrapped."""
    node = _float(node_deg)
    eq = _float(equinox)
    eq = np.where(np.isfinite(eq), eq, NODE_EQUINOX_DEFAULT)
    node, eq, ra, dec = np.broadcast_arrays(node, eq, _float(ra_deg), _float(dec_deg))
    out = node.copy()
    move = eq != NODE_EQUINOX_DEFAULT
    out[move] = precess_position_angle(node[move], eq[move], NODE_EQUINOX_DEFAULT,
                                       ra[move], dec[move])
    return out
