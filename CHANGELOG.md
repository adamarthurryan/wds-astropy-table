# Changelog

## 0.3.2 

Non-breaking. 

- Examples: `example/gaia_cross_reference.ipynb` (WDS ↔ Gaia DR3 look-ups with
  `parse_wds_comp_dr3`), `example/wds_summary.ipynb`, `example/orb6_orbits.ipynb` and
  `example/orb6_wds_join.ipynb` (the conditioned WDS and ORB6 tables and their join).


## 0.3.1 (2026-12-19, not yet tagged)

Non-breaking.

- New raw parser `parse_wds_comp_dr3(filename)` (module `wds_comp_dr3`) for
  `wds_comp_dr3.txt`, the WDS components with their J2000 positions and Gaia DR3 source
  IDs: one row per line, the summary fields of the pair plus `component`, `j2000`,
  `role`, `gaia_release` and `gaia_source_id` (masked int64). Layout in
  `docs/conventions.md`, L-12.
- `parser.parse_file`: a column may end at `None`, reading to the end of the line.
- `parse_wdsweb` finds the end of the header by content: it skips every line before the
  first one that starts with a WDS identifier (L-13). Downloads that start with an extra
  `<pre>` line gave a junk first row before. `parse_file` takes this as `data_start`,
  and records the lines skipped in `table.meta['header_lines']`; `prepare_wds` and
  `prepare_orb6` keep the raw table's `meta`.
- Tests: `tests/test_wds_comp_dr3.py`, `tests/data/wds_comp_dr3_sample.txt`,
  `tests/test_wdsweb.py`.
- `__version__` is 0.3.1.

## 0.3.0 (unreleased)

Non-breaking: `parse_wdsweb` and `parse_sixth_orbital` are unchanged.

- New module `wds_prepare`: `prepare_wds`, `load_wds(path)` and the helpers
  `parse_arcsec_coords`, `normalise_components`, `split_components`, `is_multiple_label`,
  `note_flags`, `proper_motions`; constants `NOTE_CODES`, `P_FACTOR`.
- New module `orb6_prepare`: `prepare_orb6`, `load_orb6(path)`, `split_designation`,
  `convert_units`, `flag_preferred`; constants `PERIOD_UNITS`, `SEMI_MAJOR_UNITS`.
- New module `orb6_join`: `join_to_wds`, `join_summary`; `JOIN_METHODS`.
- New module `orb6_conventions`: `t0_julian_year`, `t0_error_years`,
  `precess_position_angle`, `precess_node`; constants `T0_CODES`, `JD_OFFSET`,
  `PRECESSION_N_ARCSEC_PER_YR`, `PRECESSION_PA_DEG_PER_YR`, `NODE_EQUINOX_DEFAULT`.
- All of the above are exported from `wds_astropy_table`; `__version__` added.
- The code comes from the analysis project wds-gaia-binding-energy (commit f83c587),
  unchanged except that `load_wds` and `load_orb6` require a path. On the full catalogues
  it gives the same tables as that project.
- Requirements: `numpy >= 2.0`, `python >= 3.11`; `pytest` as the `test` extra.
- Docs: `docs/conventions.md` (conventions L-01 to L-11, open issues, column reference),
  `docs/orb6-wds-join.md`.
- Tests for the new modules; `tests/data/wds_sample.txt` added and
  `tests/data/orb6_sample.txt` extended to 31 catalogue lines.

## 0.2.x (2026-12-03, on master after 0.2.0; no version bump)

ORB6 column-boundary fixes (L-11):

- `j2000` is read from cols 1–18 (it ran into the WDS ID).
- `period` starts at col 81, `period_error` at col 94 (to col 105), `semi_major_error` at
  col 116, `time_periastron_error` at col 176.
- `node_flag` and `lon_periastron_flag` are separate columns; `node` and
  `lon_periastron` no longer include the flag.
- Other fields trimmed to the format document's widths; `sec_mag` starts at col 73.

## 0.2.0

- Breaking: `discoverer_normalized` no longer includes the components;
  `discoverer_component_normalized` added.

## 0.1.x

- `parse_wdsweb`; `parse_sixth_orbital` (0.1.0); packaging fixes (0.1.1).
