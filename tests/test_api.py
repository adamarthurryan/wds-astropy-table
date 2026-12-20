"""The public interface of 0.3.1: names and required paths."""
import inspect

import pytest

import wds_astropy_table

PUBLIC_NAMES = [
    "parse_wdsweb", "parse_sixth_orbital", "parse_wds_comp_dr3",
    # wds_prepare
    "load_wds", "prepare_wds", "parse_arcsec_coords", "normalise_components",
    "split_components", "is_multiple_label", "note_flags", "proper_motions",
    "NOTE_CODES", "P_FACTOR",
    # orb6_prepare
    "load_orb6", "prepare_orb6", "split_designation", "convert_units", "flag_preferred",
    "PERIOD_UNITS", "SEMI_MAJOR_UNITS",
    # orb6_join
    "join_to_wds", "join_summary", "JOIN_METHODS",
    # orb6_conventions
    "t0_julian_year", "t0_error_years", "precess_position_angle", "precess_node",
    "JD_OFFSET", "PRECESSION_N_ARCSEC_PER_YR", "PRECESSION_PA_DEG_PER_YR",
    "NODE_EQUINOX_DEFAULT",
]


@pytest.mark.parametrize("name", PUBLIC_NAMES)
def test_public_names(name):
    assert hasattr(wds_astropy_table, name), name


@pytest.mark.parametrize("func", [wds_astropy_table.load_wds, wds_astropy_table.load_orb6])
def test_no_default_paths(func):
    path = inspect.signature(func).parameters["path"]
    assert path.default is inspect.Parameter.empty
    with pytest.raises(TypeError):
        func()


def test_version():
    from importlib.metadata import version

    assert wds_astropy_table.__version__ == version("wds-astropy-table") == "0.3.1"
