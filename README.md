# wds-astropy-table

Parse and condition the Washington Double Star catalogue (WDS) summary and the Sixth Catalog of Orbits of Visual Binary Stars (ORB6) as astropy tables, and read the WDS component list with its Gaia DR3 cross-references.

Retrieve `wdsweb_summ2.txt` and `wds_comp_dr3.txt` from https://crf.usno.navy.mil/wdstext, and `orb6orbits.txt` from https://crf.usno.navy.mil/wds-orb6.

## Install

```         
pip install "wds-astropy-table @ git+https://github.com/adamarthurryan/wds-astropy-table@v0.3.1"
```

Requires Python ≥ 3.11, numpy ≥ 2.0 and astropy. For the tests: `pip install -e ".[test]"`, then `python -m pytest -q`.

## Raw parsers

`parse_wdsweb(filename)`, `parse_sixth_orbital(filename)` and `parse_wds_comp_dr3(filename)` return the fixed-width fields of the catalogues as they are, one table row per catalogue line.

``` python
from wds_astropy_table import parse_wdsweb, parse_sixth_orbital, parse_wds_comp_dr3

wds_raw = parse_wdsweb("wdsweb_summ2.txt")
orb_raw = parse_sixth_orbital("orb6orbits.txt")
comp_raw = parse_wds_comp_dr3("wds_comp_dr3.txt")
```

`wds_comp_dr3.txt` has one line per component of each WDS pair, with the component's own J2000 position and its Gaia DR3 source ID (`gaia_source_id`, a masked int64 column; masked where the file has no source). Its layout is described in [docs/conventions.md](docs/conventions.md) (L-12).

`parse_wdsweb` finds the end of the file's header by content: it skips every line before the first one that starts with a WDS identifier, so downloads with extra header lines parse the same (L-13). The number of lines skipped is in `table.meta['header_lines']`, and the conditioned tables keep it, so `wds_row` n is catalogue line `header_lines + n + 1`.

## Conditioned tables (since 0.3.0)

The conditioning functions turn the raw tables into typed, masked, unit-carrying tables. No row is dropped, and missing values are masked, never guessed.

``` python
from wds_astropy_table import load_wds, load_orb6, join_to_wds, join_summary

wds = load_wds("wdsweb_summ2.txt")      # parse_wdsweb + prepare_wds
orb = load_orb6("orb6orbits.txt")       # parse_sixth_orbital + prepare_orb6
joined = join_to_wds(orb, wds)          # adds wds_row, join_method, wds_system_exists
print(join_summary(joined))
```

- **`wds_prepare`**: `prepare_wds` (normalised component labels, primary / secondary labels and multiplicity flags, `pair_key`, masked −1 placeholders, proper motions in mas/yr with the P-code factor, `note_*` flags, J2000 `ra` / `dec` with their precision), and the helpers `parse_arcsec_coords`, `normalise_components`, `split_components`, `is_multiple_label`, `note_flags`, `proper_motions`.
- **`orb6_prepare`**: `prepare_orb6` (designation split into discoverer and components, period in years and semi-major axis in arcsec from their unit codes, node and omega flags, J2000 position, `orbit_preferred`), and `split_designation`, `convert_units`, `flag_preferred`.
- **`orb6_join`**: `join_to_wds`, the tiered ORB6 → WDS join, and `join_summary`.
- **`orb6_conventions`**: `t0_julian_year` and `t0_error_years` (periastron time from its unit code), `precess_node` and `precess_position_angle` (first-order precession to J2000).

The conventions behind each choice, the open issues and the full column reference are in [docs/conventions.md](docs/conventions.md); the join is explained in [docs/orb6-wds-join.md](docs/orb6-wds-join.md). Changes: [CHANGELOG.md](CHANGELOG.md).

## Example notebooks

In [example/](example/), run on the full catalogues in `data/raw/`:

- [wds_summary.ipynb](example/wds_summary.ipynb): the WDS summary table: component labels and multiple systems, units and masked values, proper motions and the P code, note codes, positions and a cone search.
- [orb6_orbits.ipynb](example/orb6_orbits.ipynb): the ORB6 table: unit codes, grades and the preferred orbit, T0 and node conventions, an ephemeris, apparent orbits.
- [orb6_wds_join.ipynb](example/orb6_wds_join.ipynb): the ORB6 → WDS join: its tiers, the orbits that do not join, WDS columns in the orbit table, and a check of each orbit against the WDS last measure.
- [gaia_cross_reference.ipynb](example/gaia_cross_reference.ipynb): WDS ↔ Gaia DR3 look-ups with `wds_comp_dr3.txt`.

## Licence

MIT.