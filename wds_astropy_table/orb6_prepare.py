"""Prepare the Sixth Catalog of Orbits of Visual Binary Stars (ORB6, ``orb6orbits.txt``)
as a typed, unit-carrying table.

Column meanings and unit codes follow the ORB6 format document ``orb6format.txt``
("format of text version"); see also ``docs/conventions.md`` in this repository.
The join to the WDS summary is in :mod:`wds_astropy_table.orb6_join`, the T0 and
equinox conventions in :mod:`wds_astropy_table.orb6_conventions`.

Conventions
-----------
* **Designation** (cols 31-44) holds the discoverer (first 7 characters, same layout as
  WDS cols 11-17) followed by the components. Rows that use another catalogue's name
  (``LTT 9831``, ``alp Phe``, ``107 Psc``, ``BD+36  212``) are split the same way, which
  gives meaningless parts (``LTT983`` / ``1``); they are kept as they are and the join
  does not trust them (tier 3, :mod:`wds_astropy_table.orb6_join`). Components are normalised with
  :func:`wds_astropy_table.wds_prepare.normalise_components`, so a blank field becomes ``AB`` (also for
  non-WDS names, where blank really means "not stated"; see ``components_raw``).
* **Unit codes** (``orb6format.txt`` columns 9, 11 and 17). Period: y, d, c, h, m ->
  converted to years (``PERIOD_UNITS``). Semi-major axis: a, m, M, u -> converted to arcsec
  (``SEMI_MAJOR_UNITS``). Errors are in the units of their value. A blank or unknown code
  gives a masked value, never a guessed one. The periastron time T0 is *not* converted
  here (:func:`wds_astropy_table.orb6_conventions.t0_julian_year` converts it); its codes are y
  (Besselian year), d (JD - 2400000), m (MJD), c (centuries) and an undocumented ``j``
  (6 rows, values 2006-2027), read as a Besselian year like ``y``, as the USNO ephemeris
  does (L-10).
* **Node / omega flags** (``orb6format.txt`` columns 15 and 21): ``node_flag`` is ``*``
  (ascending node identified), ``q`` (node flipped by 180 deg) or blank;
  ``lon_periastron_flag`` is ``q`` (omega quadrant corrected) or blank. The values in
  ``node`` / ``lon_periastron`` are as listed (already flipped where flagged).
* **Grades** (``orb6format.txt`` column 25): 1 "definitive" to 5 "indeterminate"; 8 =
  interferometric orbit from visibilities and 9 = astrometric binary, both "not gradable
  by the present scheme". Grade 7 occurs (41 rows) but is not defined in the format
  document or on the USNO grading page; the rows are mostly eclipsing/spectroscopic
  binaries with orbits from other techniques, so we *infer* it is another not-gradable
  class and rank it last together with 8 and 9 (L-08).
* **Preferred orbit** (L-08): one ``orbit_preferred`` per (wds_id, discoverer, components)
  group: lowest grade (7, 8 and 9 tied last), then latest ``last_date`` (missing = oldest),
  then file order.
"""
from __future__ import annotations

import astropy.units as u
import numpy as np
from astropy.table import Column, MaskedColumn, Table

from .sixth_orbital import parse_sixth_orbital
from .wds_prepare import normalise_components, parse_arcsec_coords

PERIOD_UNITS = {'y': 1.0, 'd': 1/365.25, 'c': 100.0, 'h': 1/(365.25*24), 'm': 1/(365.25*24*60)}  # -> yr
SEMI_MAJOR_UNITS = {'a': 1.0, 'm': 1e-3, 'M': 60.0, 'u': 1e-6}                                    # -> arcsec

_UNGRADED_RANK = 6  # grades 7, 8, 9 (not gradable) rank after 5, tied with each other


def load_orb6(path) -> Table:
    """parse_sixth_orbital + prepare_orb6. ``path`` is the ORB6 file (``orb6orbits.txt``)."""
    return prepare_orb6(parse_sixth_orbital(str(path)))


def split_designation(dd: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Cols 31-44 -> (discoverer = first 7 chars with spaces removed, components = rest with spaces removed)."""
    dd = np.asarray(dd, dtype=str)
    disc = np.strings.replace(np.strings.slice(dd, 0, 7), " ", "")
    comp = np.strings.replace(np.strings.slice(dd, 7, None), " ", "")
    return disc.astype(str), comp.astype(str)


def convert_units(value: np.ndarray, code: np.ndarray, table: dict[str, float]) -> np.ndarray:
    """Masked where the code is blank or unknown. Used for the period, its error, a and its error.

    Returns a float masked array; missing values (NaN or masked input) are masked too."""
    val = np.ma.filled(np.ma.asarray(value, dtype=float), np.nan)
    code = np.strings.strip(np.asarray(code, dtype=str))
    factor = np.array([table.get(c, np.nan) for c in code.tolist()], dtype=float).reshape(code.shape)
    out = val * factor
    return np.ma.masked_invalid(out)


def _masked(values, unit=None, dtype=float) -> MaskedColumn:
    data = np.ma.masked_invalid(np.ma.asarray(values, dtype=float))
    mask = np.ma.getmaskarray(data)
    fill = np.nan if np.dtype(dtype).kind == "f" else 0
    return MaskedColumn(np.where(mask, fill, np.ma.getdata(data)).astype(dtype), mask=mask, unit=unit)


def _group_codes(*keys: np.ndarray) -> np.ndarray:
    """Integer group code for the combination of several string keys."""
    combined = np.asarray(keys[0], dtype=str)
    for k in keys[1:]:
        combined = np.strings.add(np.strings.add(combined, "|"), np.asarray(k, dtype=str))
    return np.unique(combined, return_inverse=True)[1].reshape(-1)


def flag_preferred(orb: Table) -> np.ndarray:
    """One True per (wds_id, discoverer, components) group, using the rule in L-08."""
    n = len(orb)
    group = _group_codes(orb["wds_id"], orb["discoverer"], orb["components"])
    grade = np.asarray(np.ma.filled(np.ma.asarray(orb["grade"], dtype=float), np.nan))
    rank = np.where((grade >= 1) & (grade <= 5), grade, _UNGRADED_RANK)
    last = np.ma.filled(np.ma.masked_invalid(np.ma.asarray(orb["last_date"], dtype=float)), -np.inf)
    order = np.arange(n)
    # lexsort: last key is primary. Within a group: lowest rank, latest date, earliest row.
    idx = np.lexsort((order, -last, rank, group))
    first = np.ones(n, dtype=bool)
    first[1:] = group[idx][1:] != group[idx][:-1]
    out = np.zeros(n, dtype=bool)
    out[idx[first]] = True
    return out


def prepare_orb6(raw: Table) -> Table:
    """Split the designation into discoverer and components; normalise the components
    (with wds_prepare.normalise_components); convert the units; parse j2000 (with
    wds_prepare.parse_arcsec_coords);
    flag orbit_preferred.

    Returns a new table with the columns listed in docs/conventions.md ("Column reference:
    prepare_orb6"; the join columns are added by :func:`orb6_join.join_to_wds`); ``raw`` is not modified."""
    n = len(raw)
    out = Table(meta=dict(raw.meta))
    out["orb6_row"] = Column(np.arange(n, dtype=np.int64))
    out["wds_id"] = np.asarray(raw["id"], dtype=str)
    dd = np.asarray(raw["discoverer"], dtype=str)
    out["designation_raw"] = dd
    disc, comp_raw = split_designation(dd)
    out["discoverer"] = disc
    out["components_raw"] = comp_raw
    out["components"] = normalise_components(comp_raw)
    for col in ("ads_id", "hd_id", "hip_id"):
        out[col] = _masked(raw[col], dtype=np.int64)
    out["pri_mag"] = _masked(raw["pri_mag"], u.mag)
    out["pri_mag_flag"] = np.asarray(raw["pri_mag_flag"], dtype=str)
    out["sec_mag"] = _masked(raw["sec_mag"], u.mag)
    out["sec_mag_flag"] = np.asarray(raw["sec_mag_flag"], dtype=str)

    out["period_units_raw"] = np.asarray(raw["period_units"], dtype=str)
    for name in ("period", "period_error"):
        out[name] = _masked(convert_units(raw[name], raw["period_units"], PERIOD_UNITS), u.yr)
    out["semi_major_units_raw"] = np.asarray(raw["semi_major_units"], dtype=str)
    for name in ("semi_major", "semi_major_error"):
        out[name] = _masked(convert_units(raw[name], raw["semi_major_units"], SEMI_MAJOR_UNITS),
                            u.arcsec)
    out["inclination"] = _masked(raw["inclination"], u.deg)
    out["inclination_error"] = _masked(raw["inclination_error"], u.deg)
    out["node"] = _masked(raw["node"], u.deg)
    out["node_flag"] = np.asarray(raw["node_flag"], dtype=str)
    out["node_error"] = _masked(raw["node_error"], u.deg)
    out["lon_periastron"] = _masked(raw["lon_periastron"], u.deg)
    out["lon_periastron_flag"] = np.asarray(raw["lon_periastron_flag"], dtype=str)
    out["lon_periastron_error"] = _masked(raw["lon_periastron_error"], u.deg)
    for name in ("eccentricity", "eccentricity_error"):
        out[name] = _masked(raw[name])
    out["time_periastron"] = _masked(raw["time_periastron"])
    out["time_periastron_units"] = np.asarray(raw["time_periastron_units"], dtype=str)
    out["time_periastron_error"] = _masked(raw["time_periastron_error"])
    out["equinox"] = _masked(raw["equinox"], dtype=np.int64)
    out["last_date"] = _masked(raw["last_date"], u.yr)
    out["grade"] = _masked(raw["grade"], dtype=np.int64)
    out["reference"] = np.asarray(raw["reference"], dtype=str)
    out["notes"] = np.asarray(raw["notes"], dtype=str)

    j2000 = np.asarray(raw["j2000"], dtype=str)
    out["j2000_str"] = j2000
    ra, dec, ok, prec = parse_arcsec_coords(j2000)
    out["ra"] = MaskedColumn(ra, mask=~ok, unit=u.deg)
    out["dec"] = MaskedColumn(dec, mask=~ok, unit=u.deg)
    out["coord_ok"] = ok
    out["coord_precision"] = prec
    out["orbit_preferred"] = flag_preferred(out)
    return out
