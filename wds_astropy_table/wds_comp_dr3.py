"""Parser for ``wds_comp_dr3.txt``: WDS components cross-matched to Gaia DR3.

The file has no header and one line per component of each WDS pair: the pair's WDS
summary fields, the component's own J2000 position and its Gaia DR3 source id. A pair
gives two lines, its primary (role ``p``) and its secondary (role ``s``); a component
that belongs to several pairs appears once per pair (STT 547D appears in AD and BD).

No format document for this file could be retrieved, so the column boundaries are read
from the file itself (all 287,699 lines of the copy at hand, see docs/conventions.md,
L-12). Cols 1-37 and 59-130 are those of ``wdsweb_summ2.txt``; the position angle and
separation are a single F6.2 / F8.3 pair, matching the summary's last measure to more
decimals.
"""
import re
import warnings

import numpy as np
from astropy.table import MaskedColumn

from .parser import parse_file

wds_comp_dr3_columns = [
    (1,10,'s','id'),             # WDS identifier (2000 coordinates)
    (11,17,'s','discoverer'),    # Discoverer & number
    (18,22,'s','component'),     # This component's label (A, B, Ca, ...), not the pair
    (24,27,'i','first_date'),    # Date of first observation of the pair
    (29,32,'i','last_date'),     # Date of last observation of the pair
    (34,37,'i','num_obs'),       # Number of observations of the pair (up to 9999)
    (39,44,'f','last_pa'),       # Position angle of the pair, last (F6.2; -1.00 = none)
    (46,53,'f','last_sep'),      # Separation of the pair, last (F8.3 arcsec; not capped
                                 #   at 999.9 like the summary's F5.1)
    (59,63,'f','pri_mag'),       # Magnitude of the pair's primary
    (65,69,'f','sec_mag'),       # Magnitude of the pair's secondary
    (71,79,'s','spectral'),      # Spectral type (primary/secondary)
    (81,84,'i','pri_pm_ra'),     # Primary proper motion (RA)
    (85,88,'i','pri_pm_dec'),    # Primary proper motion (Dec)
    (90,93,'i','sec_pm_ra'),     # Secondary proper motion (RA)
    (94,97,'i','sec_pm_dec'),    # Secondary proper motion (Dec)
    (99,106,'s','dm'),           # Durchmusterung number
    (108,111,'s','notes'),       # Note codes
    (113,130,'s','j2000'),       # This component's J2000 arcsecond coordinates
    (132,133,'s','type_code'),   # Always '**' in the copy at hand (meaning undocumented)
    (134,134,'s','role'),        # 'p' = primary of the pair, 's' = secondary (inferred)
    (135,None,'s','gaia_raw'),   # ' DR3 <source_id>', or '.' when there is none;
                                 #   variable width, decoded into the two columns below
]
wds_comp_dr3_header_lines = 0

# The tail after col 134: 'DR3 <id>' (three lines have '<TAB>Gaia DR3 <id>'), or '.'.
_GAIA_RE = re.compile(r'^(?:Gaia\s+)?(DR\d+)\s+(\d+)$')


def parse_gaia_tail(values):
    """Decode the tail fields into (release, source_id).

    ``release`` is a str array ('DR3', or '' when there is no source); ``source_id`` is
    an int64 MaskedColumn, masked when there is no source. Gaia source ids need all 64
    bits: as float64 (the parser's 'i' format with NaN) they would lose their last digits.
    A tail that is neither '.' nor a recognised id is masked, with a warning.
    """
    n = len(values)
    release = np.full(n, '', dtype='U4')
    source_id = np.zeros(n, dtype=np.int64)
    mask = np.ones(n, dtype=bool)
    unreadable = []
    for i, value in enumerate(values):
        value = str(value).strip()
        if value == '.':
            continue
        match = _GAIA_RE.match(value)
        if match:
            release[i] = match.group(1)
            source_id[i] = int(match.group(2))
            mask[i] = False
        else:
            unreadable.append(i)
    if unreadable:
        warnings.warn(f"{len(unreadable)} unreadable Gaia fields masked "
                      f"(first at data line {unreadable[0] + 1}: {values[unreadable[0]]!r})")
    return release, MaskedColumn(source_id, mask=mask, dtype=np.int64)


def parse_wds_comp_dr3(filename):
    table = parse_file(filename, wds_comp_dr3_columns, wds_comp_dr3_header_lines)
    release, source_id = parse_gaia_tail(table['gaia_raw'])
    table['gaia_release'] = release
    table['gaia_source_id'] = source_id
    table.remove_column('gaia_raw')
    table['discoverer_normalized'] = np.strings.replace(table['discoverer'], ' ', '')
    return table
