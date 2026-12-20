"""Prepare the WDS summary catalogue (``wdsweb_summ2.txt``) as a typed, unit-carrying table.

Column meanings and units follow the WDS format document ``wdsweb_format.txt``
("WDS Bible"); see also ``docs/conventions.md`` in this repository.

Conventions
-----------
* Missing values are masked, never guessed. The catalogue writes ``-1`` as a placeholder
  for the dates, position angles and separations of pairs with no measures
  (``num_obs == 0``); negative values of those fields are therefore masked as well.
* Proper motions (cols 81-97) are "seconds of arc per 1000 years", i.e. mas/yr, with
  RA already reduced to a great circle (``pmra`` includes cos dec). Rows with note
  code **P** give a "100-year proper motion" (arcsec per century = 10 mas/yr per unit),
  so their values are multiplied by 10 (L-03).

  The format document does not say whether P also applies to the *secondary* columns
  (90-97). We apply the factor to all four columns. Evidence from the catalogue
  (172 P rows with both primary and secondary motions): 53 have a secondary motion
  equal to the primary within 20 %, i.e. co-moving physical pairs whose secondary is
  clearly on the same ×10 scale (Sirius AB -055-122 / -055-122; 40 Eri BC
  -224-334 / -225-341; GX And AB +289+041 / +286+034), and in 14157+1911 HDS2003 the
  only motion given is in the secondary columns (-109-200), which is Arcturus' motion
  (-1093, -1999 mas/yr) in centennial units. 108 rows have a small secondary motion
  (|mu| < 10 % of the primary, e.g. +003-002) belonging to an unrelated field star,
  for which the unit cannot be decided from the data; the remaining 11 are mixed.
* The arcsecond coordinates (cols 113-130) are those of the primary of the
  *subsystem* (the B position for a BC pair). They come in full precision
  (``HHMMSS.ss±DDMMSS.s``), reduced precision (fewer decimals, e.g. ``062206.  +242648. ``)
  or blank (``       .         . ``), which is recorded in ``coord_precision``.
* Component labels: blank means AB; the shorthand ``Aa1,2`` means ``Aa1,Aa2`` (ORB6
  writes the full form). Note codes (cols 108-111) may appear in any of the four columns.
"""
from __future__ import annotations

import astropy.units as u
import numpy as np
from astropy.table import Column, MaskedColumn, Table
from astropy.utils.masked import Masked

from .wdsweb import parse_wdsweb

# code -> column name, from wdsweb_format.txt "Columns 108-111".
NOTE_CODES: dict[str, str] = {
    "N": "note_N",  # notes in the WDS Notes table
    "B": "note_B",  # blue magnitudes
    "C": "note_C",  # orbit and linear solution
    "I": "note_I",  # identification uncertain
    "K": "note_K",  # infrared magnitudes
    "L": "note_L",  # linear solution
    "M": "note_M",  # magnitudes modified to the Tycho-V scale
    "O": "note_O",  # orbit
    "P": "note_P",  # 100-year proper motion
    "R": "note_R",  # red magnitudes
    "S": "note_S",  # different parallax and proper motion: non-physical
    "T": "note_T",  # same parallax and similar proper motion: physical
    "U": "note_U",  # proper motion or other technique: non-physical
    "V": "note_V",  # proper motion or other technique: physical
    "W": "note_W",  # additional data in the WDS Supplement
    "X": "note_X",  # dubious double
    "Y": "note_Y",  # different parallax: non-physical
    "Z": "note_Z",  # same parallax: physical
}

P_FACTOR = 10.0  # arcsec per century -> mas/yr

_COORD_WIDTH = 18


def load_wds(path) -> Table:
    """parse_wdsweb + prepare_wds. ``path`` is the WDS summary file (``wdsweb_summ2.txt``)."""
    return prepare_wds(parse_wdsweb(str(path)))


# --------------------------------------------------------------------------- coordinates

def _digits(b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """uint8 character codes -> (digit values, is_digit)."""
    is_digit = (b >= ord("0")) & (b <= ord("9"))
    return np.where(is_digit, b.astype(np.int64) - ord("0"), 0), is_digit


def parse_arcsec_coords(s: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Vectorised 'HHMMSS.ss±DDMMSS.s' -> (ra_deg, dec_deg, ok, precision_flag).
    Works on whole arrays (no per-row loop). Accepts reduced precision ('062206.  +242648. ').
    Blank or malformed -> NaN and ok=False. precision_flag: 'full' | 'reduced' | 'none'.

    Fractional digits may be absent (blank) in either coordinate; a trailing space
    lost to rstrip counts as blank. Out-of-range fields
    (hours >= 24, minutes or seconds >= 60, degrees > 90) count as malformed.
    """
    arr = np.asarray(s, dtype=str)
    flat = arr.reshape(-1)
    # strings longer than 18 characters are malformed
    too_long = np.strings.str_len(flat) > _COORD_WIDTH
    fixed = np.where(too_long, "", flat).astype(f"U{_COORD_WIDTH}")
    # view the fixed-width unicode array as an (n, 18) array of code points; numpy pads
    # short strings with NUL, which (like a space lost to rstrip) counts as blank
    b = fixed.view(np.uint32).reshape(flat.size, _COORD_WIDTH)
    d, isd = _digits(b)
    space = (b == ord(" ")) | (b == 0)

    int_pos = [0, 1, 2, 3, 4, 5, 10, 11, 12, 13, 14, 15]
    frac_pos = [7, 8, 17]
    sign = b[:, 9]
    structure = (isd[:, int_pos].all(axis=1) & (b[:, 6] == ord(".")) & (b[:, 16] == ord("."))
                 & ((sign == ord("+")) | (sign == ord("-"))))
    # each fractional digit is a digit or blank, and a blank RA decimal is not followed by a digit
    frac_ok = (isd[:, frac_pos] | space[:, frac_pos]).all(axis=1) & ~(space[:, 7] & isd[:, 8])
    full = isd[:, frac_pos].all(axis=1)

    hh = 10 * d[:, 0] + d[:, 1]
    rm = 10 * d[:, 2] + d[:, 3]
    rs = 10 * d[:, 4] + d[:, 5] + 0.1 * d[:, 7] + 0.01 * d[:, 8]
    dd = 10 * d[:, 10] + d[:, 11]
    dm = 10 * d[:, 12] + d[:, 13]
    ds = 10 * d[:, 14] + d[:, 15] + 0.1 * d[:, 17]
    in_range = (hh < 24) & (rm < 60) & (rs < 60) & (dd <= 90) & (dm < 60) & (ds < 60)

    ok = structure & frac_ok & in_range & ~too_long
    sgn = np.where(sign == ord("-"), -1.0, 1.0)
    ra = np.where(ok, 15.0 * (hh + rm / 60.0 + rs / 3600.0), np.nan)
    dec = np.where(ok, sgn * (dd + dm / 60.0 + ds / 3600.0), np.nan)
    precision = np.where(ok, np.where(full, "full", "reduced"), "none").astype("U7")
    shape = arr.shape
    return ra.reshape(shape), dec.reshape(shape), ok.reshape(shape), precision.reshape(shape)


# --------------------------------------------------------------------------- components

def _map_unique(values: np.ndarray, func, dtype=None) -> np.ndarray:
    """Apply a scalar function to each unique value and broadcast back (labels have few
    distinct values, so this is fast)."""
    values = np.asarray(values, dtype=str)
    uniq, inv = np.unique(values, return_inverse=True)
    mapped = np.array([func(v) for v in uniq], dtype=dtype)
    return mapped[inv].reshape(values.shape)


def _normalise_one(c: str) -> str:
    c = c.replace(" ", "")
    if not c:
        return "AB"
    left, sep, right = c.partition(",")
    # shorthand 'Aa1,2' -> 'Aa1,Aa2'
    if sep and right.isdigit() and len(left) >= 2 and left[-1].isdigit():
        stem = left.rstrip("0123456789")
        return f"{left},{stem}{right}"
    return c


def normalise_components(comp: np.ndarray) -> np.ndarray:
    """Blank -> 'AB'; expand shorthand 'Aa1,2' -> 'Aa1,Aa2'; strip spaces."""
    out = _map_unique(comp, _normalise_one)
    return out.astype(str)


def _split_one(c: str) -> tuple[str, str]:
    if "," in c:
        left, _, right = c.partition(",")
        return left, right
    if len(c) == 2:
        return c[0], c[1]
    # Unexpected form (not seen in the catalogue): keep it whole as the primary.
    return c, ""


def split_components(comp_norm: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """'AB' -> ('A','B'); 'AB,C' -> ('AB','C'); 'Aa,Ab' -> ('Aa','Ab'); 'A,BC' -> ('A','BC').
    The input must already be normalised."""
    comp_norm = np.asarray(comp_norm, dtype=str)
    uniq, inv = np.unique(comp_norm, return_inverse=True)
    parts = [_split_one(c) for c in uniq]
    pri = np.array([p for p, _ in parts], dtype=str)[inv].reshape(comp_norm.shape)
    sec = np.array([s for _, s in parts], dtype=str)[inv].reshape(comp_norm.shape)
    return pri, sec


def is_multiple_label(label: np.ndarray) -> np.ndarray:
    """True when a label stands for more than one star: two or more upper-case letters
    ('AB', 'BC'). 'Aa', 'Aa1' and 'B' are single stars."""
    return _map_unique(label, lambda s: sum(ch.isupper() for ch in s) >= 2, dtype=bool)


# --------------------------------------------------------------------------- notes, PM

def note_flags(notes: np.ndarray) -> dict[str, np.ndarray]:
    """One boolean array per code in NOTE_CODES. Codes may be in any of cols 108-111."""
    notes = np.asarray(notes, dtype=str)
    return {name: np.strings.find(notes, code) >= 0 for code, name in NOTE_CODES.items()}


def proper_motions(pm_raw: np.ndarray, p_code: np.ndarray) -> u.Quantity:
    """Catalogue integers -> mas/yr. Multiply by 10 where note code P is set (arcsec per century).
    NaN stays masked: the result is an astropy ``Masked`` Quantity (masked values are NaN)."""
    raw = np.asarray(np.ma.filled(np.ma.asarray(pm_raw, dtype=float), np.nan), dtype=float)
    factor = np.where(np.asarray(p_code, dtype=bool), P_FACTOR, 1.0)
    return Masked(raw * factor * (u.mas / u.yr), mask=np.isnan(raw))


# --------------------------------------------------------------------------- table

def _masked(values, unit=None, negative_missing: bool = False, dtype=float) -> MaskedColumn:
    data = np.ma.masked_invalid(np.ma.asarray(values, dtype=float))
    mask = np.ma.getmaskarray(data)
    if negative_missing:
        mask = mask | (np.ma.getdata(data) < 0)
    filled = np.where(mask, np.nan if np.dtype(dtype).kind == "f" else 0, np.ma.getdata(data))
    return MaskedColumn(filled.astype(dtype), mask=mask, unit=unit)


def prepare_wds(raw: Table) -> Table:
    """Add every derived column listed in 'Data model' below. Does not drop rows.

    Returns a new table with the columns listed in docs/conventions.md ("Column
    reference: prepare_wds"); ``raw`` is not modified.
    """
    n = len(raw)
    out = Table(meta=dict(raw.meta))
    out["wds_row"] = Column(np.arange(n, dtype=np.int64))
    wds_id = np.asarray(raw["id"], dtype=str)
    out["wds_id"] = wds_id
    disc = np.strings.replace(np.asarray(raw["discoverer"], dtype=str), " ", "")
    out["discoverer"] = disc
    comp_raw = np.asarray(raw["components"], dtype=str)
    out["components_raw"] = comp_raw
    comp = normalise_components(comp_raw)
    out["components"] = comp
    pri, sec = split_components(comp)
    out["primary_label"] = pri
    out["secondary_label"] = sec
    out["primary_is_multiple"] = is_multiple_label(pri)
    out["secondary_is_multiple"] = is_multiple_label(sec)
    out["involves_multiple"] = out["primary_is_multiple"] | out["secondary_is_multiple"]

    key = np.strings.add(np.strings.add(wds_id, disc), comp)
    out["pair_key"] = key
    _, key_inv, key_counts = np.unique(key, return_inverse=True, return_counts=True)
    out["key_duplicate"] = key_counts[key_inv] > 1
    _, id_inv, id_counts = np.unique(wds_id, return_inverse=True, return_counts=True)
    out["n_pairs_in_system"] = Column(id_counts[id_inv].astype(np.int64))

    out["first_date"] = _masked(raw["first_date"], u.yr, negative_missing=True)
    out["last_date"] = _masked(raw["last_date"], u.yr, negative_missing=True)
    out["num_obs"] = _masked(raw["num_obs"], dtype=np.int64)
    out["first_pa"] = _masked(raw["first_pa"], u.deg, negative_missing=True)
    out["last_pa"] = _masked(raw["last_pa"], u.deg, negative_missing=True)
    out["first_sep"] = _masked(raw["first_sep"], u.arcsec, negative_missing=True)
    out["last_sep"] = _masked(raw["last_sep"], u.arcsec, negative_missing=True)
    out["pri_mag"] = _masked(raw["pri_mag"], u.mag)
    out["sec_mag"] = _masked(raw["sec_mag"], u.mag)
    out["spectral"] = np.asarray(raw["spectral"], dtype=str)

    notes = np.asarray(raw["notes"], dtype=str)
    flags = note_flags(notes)
    p = flags["note_P"]
    for name, col in [("pri_pmra", "pri_pm_ra"), ("pri_pmdec", "pri_pm_dec"),
                      ("sec_pmra", "sec_pm_ra"), ("sec_pmdec", "sec_pm_dec")]:
        q = proper_motions(np.asarray(raw[col], dtype=float), p)
        out[name] = MaskedColumn(q.unmasked.value, mask=q.mask, unit=q.unit)
    out["dm"] = np.asarray(raw["dm"], dtype=str)
    out["notes"] = notes
    for name, flag in flags.items():
        out[name] = flag

    j2000 = np.asarray(raw["j2000"], dtype=str)
    out["j2000_str"] = j2000
    ra, dec, ok, prec = parse_arcsec_coords(j2000)
    out["ra"] = MaskedColumn(ra, mask=~ok, unit=u.deg)
    out["dec"] = MaskedColumn(dec, mask=~ok, unit=u.deg)
    out["coord_ok"] = ok
    out["coord_precision"] = prec
    return out
