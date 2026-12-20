"""Tests for the WDS component / Gaia DR3 parser (wds_comp_dr3.txt).

The fixture ``data/wds_comp_dr3_sample.txt`` holds 25 byte-exact lines in catalogue order:
the first ten lines of the file (with '.' rows and OCC 622, PA -1.00), WIS 1 (separation
above 999.9"), PAL 2Ca/Cb (two-letter components), the two STT 547D lines (one component
in two pairs), HDS 20A (an 18-digit source id), AMM 1C (no trailing blank), AGC 1A/B
(4-digit observation count, negative magnitude), FOX 138C, TOK 271C and STF1819B (tail
'<TAB>Gaia DR3 <id>'), and the last line of the file.
"""
from pathlib import Path

import numpy as np
import pytest

from wds_astropy_table import parse_wds_comp_dr3
from wds_astropy_table.wds_comp_dr3 import parse_gaia_tail

SAMPLE = Path(__file__).parent / "data" / "wds_comp_dr3_sample.txt"


@pytest.fixture(scope="module")
def comp():
    return parse_wds_comp_dr3(SAMPLE)


def _rows(t, discoverer, component):
    return t[(t["discoverer"] == discoverer) & (t["component"] == component)]


def test_one_row_per_line_no_header(comp):
    assert len(comp) == 25
    assert comp["id"][0] == "00000+0044"
    assert comp["id"][-1] == "23599-3112"


def test_summary_fields(comp):
    r = comp[2]  # BU 860A
    assert (r["id"], r["discoverer"], r["component"]) == ("00000+3852", "BU  860", "A")
    assert (r["first_date"], r["last_date"], r["num_obs"]) == (1881, 2016, 15)
    assert r["last_pa"] == 107.30 and r["last_sep"] == 6.594
    assert (r["pri_mag"], r["sec_mag"]) == (6.62, 11.4)
    assert r["spectral"] == "B9"
    assert (r["pri_pm_ra"], r["pri_pm_dec"]) == (3, -6)
    assert np.isnan(r["sec_pm_ra"])
    assert r["dm"] == "+38 5108"
    assert r["discoverer_normalized"] == "BU860"


def test_component_position_and_role(comp):
    a, b = comp[2], comp[3]
    assert (a["j2000"], a["role"]) == ("000001.20+385133.4", "p")
    assert (b["j2000"], b["role"]) == ("000001.74+385131.4", "s")
    assert set(comp["type_code"]) == {"**"}


def test_two_letter_component(comp):
    assert list(comp["component"][12:14]) == ["Ca", "Cb"]


def test_wide_columns(comp):
    # PA -1.00 placeholder (OCC 622), separation above the summary's 999.9 cap (WIS 1),
    # 4-digit observation count and negative magnitude (AGC 1 = Sirius)
    assert _rows(comp, "OCC 622", "A")["last_pa"][0] == -1.0
    assert _rows(comp, "WIS   1", "A")["last_sep"][0] == 1135.2
    agc = _rows(comp, "AGC   1", "A")[0]
    assert agc["num_obs"] == 2064 and agc["pri_mag"] == -1.47
    assert agc["notes"] == "NO P"


def test_component_in_several_pairs(comp):
    d = _rows(comp, "STT 547", "D")
    assert len(d) == 2
    assert list(d["pri_mag"]) == [9.15, 8.98]


def test_gaia_source_ids_are_exact_int64(comp):
    ids = comp["gaia_source_id"]
    assert ids.dtype == np.int64
    assert ids[0] == 2738296192437006848  # needs all 64 bits; float64 would round it
    assert _rows(comp, "HDS  20", "A")["gaia_source_id"][0] == 422911861845340416
    assert _rows(comp, "AMM   1", "C")["gaia_source_id"][0] == 2461045814278696448


def test_missing_source_is_masked(comp):
    ids = comp["gaia_source_id"]
    missing = ids.mask
    assert missing.sum() == 6
    assert list(comp["gaia_release"][missing]) == [""] * 6
    assert set(comp["gaia_release"][~missing]) == {"DR3"}
    assert missing[8] and missing[-1]  # A 1248B, TDT4315B


def test_tab_gaia_variant(comp):
    for disc, comp_label, expected in [("FOX 138", "C", 3191901432464914048),
                                       ("TOK 271", "C", 799487786826198144),
                                       ("STF1819", "B", 3667727974284854144)]:
        r = _rows(comp, disc, comp_label)[0]
        assert r["gaia_release"] == "DR3"
        assert r["gaia_source_id"] == expected


def test_no_raw_tail_column(comp):
    assert "gaia_raw" not in comp.colnames


def test_unreadable_tail_is_masked_with_warning():
    with pytest.warns(UserWarning, match="1 unreadable"):
        release, ids = parse_gaia_tail([" DR3 12", " .", " DR3 ?"])
    assert list(release) == ["DR3", "", ""]
    assert list(ids.mask) == [False, True, True]
    assert ids[0] == 12
