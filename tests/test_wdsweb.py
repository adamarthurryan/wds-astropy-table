"""Tests for the header handling of the WDS summary parser (L-13).

Some downloads of ``wdsweb_summ2.txt`` start with an extra ``<pre>`` line, so a fixed
count of four header lines read a header line as data. parse_wdsweb skips every line
before the first one that starts with a WDS identifier.
"""
import numpy as np
import pytest

from wds_astropy_table import load_wds, parse_wdsweb


@pytest.fixture(scope="module")
def sample_lines(wds_sample_path):
    return wds_sample_path.read_text().splitlines(keepends=True)


def _write(tmp_path, name, lines):
    path = tmp_path / name
    path.write_text("".join(lines))
    return path


def test_standard_header(wds_raw, sample_lines):
    assert wds_raw.meta["header_lines"] == 4
    assert wds_raw.meta["header"] == [line.rstrip("\r\n") for line in sample_lines[:4]]
    assert wds_raw["id"][0] == "00000+7530"


def test_pre_line_is_skipped(tmp_path, sample_lines, wds_raw):
    raw = parse_wdsweb(_write(tmp_path, "pre.txt", ["<pre>\n"] + sample_lines))
    assert raw.meta["header_lines"] == 5
    assert raw.meta["header"] == ["<pre>"] + wds_raw.meta["header"]
    assert len(raw) == len(wds_raw)
    for name in wds_raw.colnames:
        a, b = np.asarray(raw[name]), np.asarray(wds_raw[name])
        assert np.array_equal(a, b, equal_nan=a.dtype.kind == "f"), name


def test_no_header(tmp_path, sample_lines, wds_raw):
    raw = parse_wdsweb(_write(tmp_path, "bare.txt", sample_lines[4:]))
    assert raw.meta["header_lines"] == 0
    assert raw.meta["header"] == []
    assert len(raw) == len(wds_raw)
    assert raw["id"][0] == "00000+7530"


def test_lines_after_the_first_data_line_are_kept(tmp_path, sample_lines, wds_raw):
    # only the header is skipped by pattern: a malformed line inside the data still
    # gives a row, so it cannot vanish unnoticed
    lines = sample_lines[:6] + ["not a data line" + " " * 120 + "\n"] + sample_lines[6:]
    raw = parse_wdsweb(_write(tmp_path, "inner.txt", lines))
    assert len(raw) == len(wds_raw) + 1
    assert raw["id"][2] == "not a data"


def test_load_wds_keeps_meta(tmp_path, sample_lines):
    lines = ["<pre>\n"] + sample_lines
    wds = load_wds(_write(tmp_path, "pre.txt", lines))
    skipped = wds.meta["header_lines"]
    assert skipped == 5
    assert wds.meta["header"][0] == "<pre>"
    # wds_row n is catalogue line skipped + n + 1 (1-based), i.e. lines[skipped + n]
    for n in (0, len(wds) - 1):
        assert lines[skipped + n].startswith(wds["wds_id"][n])


def test_header_survives_ecsv(tmp_path, wds_raw):
    from astropy.table import Table

    path = tmp_path / "raw.ecsv"
    wds_raw.write(path, format="ascii.ecsv")
    assert Table.read(path, format="ascii.ecsv").meta["header"] == wds_raw.meta["header"]
