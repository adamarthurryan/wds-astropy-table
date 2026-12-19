"""Shared fixtures: small samples of real catalogue lines in tests/data/."""
from pathlib import Path

import pytest
from astropy.table import Table

TEST_DATA = Path(__file__).parent / "data"
WDS_SAMPLE = TEST_DATA / "wds_sample.txt"


@pytest.fixture(scope="session")
def wds_sample_path() -> Path:
    return WDS_SAMPLE


@pytest.fixture(scope="session")
def wds_raw(wds_sample_path: Path) -> Table:
    """The WDS sample as parsed by the library (parse_wdsweb)."""
    from wds_astropy_table import parse_wdsweb

    return parse_wdsweb(str(wds_sample_path))


@pytest.fixture(scope="session")
def wds_table(wds_sample_path: Path) -> Table:
    """The WDS sample after prepare_wds (via load_wds)."""
    from wds_astropy_table import load_wds

    return load_wds(wds_sample_path)


ORB6_SAMPLE = TEST_DATA / "orb6_sample.txt"


@pytest.fixture(scope="session")
def orb6_sample_path() -> Path:
    return ORB6_SAMPLE


@pytest.fixture(scope="session")
def orb6_raw(orb6_sample_path: Path) -> Table:
    """The ORB6 sample as parsed by the library (parse_sixth_orbital)."""
    from wds_astropy_table import parse_sixth_orbital

    return parse_sixth_orbital(str(orb6_sample_path))


@pytest.fixture(scope="session")
def orb6_table(orb6_sample_path: Path) -> Table:
    """The ORB6 sample after prepare_orb6 (via load_orb6)."""
    from wds_astropy_table import load_orb6

    return load_orb6(orb6_sample_path)


@pytest.fixture(scope="session")
def orb6_joined(orb6_table: Table, wds_table: Table) -> Table:
    """The ORB6 sample joined to the WDS sample."""
    from wds_astropy_table import join_to_wds

    return join_to_wds(orb6_table, wds_table)


# Byte-exact orb6orbits.txt lines (cols 1-264) that exercise the ORB6 column boundaries
# fixed in the library (L-11): 4-digit period error from col 94 (STF 295), node and omega
# 'q' flags (LSC 10Aa,Ab), 5-digit period from col 81 (STF 73AB), node '*' flag (STT 73A).
_BOUNDARY_LINES = [
    '004640.53-042537.4 00467-0426 LSC  10Aa,Ab   .       4449   3645   7.9    9.1       4.188   y   0.010      0.0967 a  0.0014   97.6      1.7    134.0   q   0.7     2020.563   y   0.026    0.240    0.012    356.3   q  1.7              2 n Tok2023b wds00467-0426a.png',
    '005458.02+233742.4 00550+2338 STF  73AB        755   5286   4288   6.12   6.54  61183.      d  69.         0.9837 a  0.0011   44.57     0.11   173.66      0.13   35543.      m  21.       0.30603  0.00078  358.62     0.21   2000 2008 2 n Mut2010b wds00550+2338b.png',
    '024114.00-004144.4 02412-0042 STF 295         2046  16765  12530   5.82   9.68   3193.9628  y1775.8156    13.91356a  7.37013 102.627    8.955  169.625    62.518   1648.7972  y 547.2949   0.80099  0.14736  117.242   41.718       2012 5 n Izm2019  wds02412-0042a.png',
    '041453.86+482433.5 04149+4825 STT  73A        3071  26630  19812   4.18    .        0.778   y    .         0.0188 a   .       74.        .     296.    *    .      1913.802   y    .       0.062     .       302.        .               9 n Ald1925  wds04149+4825r.png',
]


@pytest.fixture
def boundary_table(tmp_path) -> Table:
    """The boundary lines above, prepared (via load_orb6) from a temporary file."""
    from wds_astropy_table import load_orb6

    path = tmp_path / "orb6_boundary.txt"
    path.write_text("\n" * 7 + "\n".join(_BOUNDARY_LINES) + "\n")
    return load_orb6(path)
