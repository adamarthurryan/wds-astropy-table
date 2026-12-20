# Conventions of wds-astropy-table

The library's design choices (`L-nn`), its open issues and the columns of the conditioned
tables. Each entry gives the choice, the reason and the key numbers. Counts are from
`wdsweb_summ2.txt` of 2025-09-24 (157,237 lines, 131,441 systems) and `orb6orbits.txt` of
2025-11-18 (4,051 orbits, 3,938 distinct pairs) unless stated otherwise. The format
documents are the WDS format document `wdsweb_format.txt` ("WDS Bible") and the ORB6
format document `orb6format.txt` ("format of text version"), both from the USNO.

## Decisions

### L-01 Conditioning beside the raw parsers
- **Choice:** the raw parsers `parse_wdsweb`, `parse_sixth_orbital` and (since 0.3.1) `parse_wds_comp_dr3` (L-12) return the fixed-width fields as they are; their columns do not change (0.3.1 changed only where `parse_wdsweb` finds the first data line, L-13). Four modules sit beside them: `wds_prepare` (typed, masked, unit-carrying WDS table), `orb6_prepare` (the same for ORB6), `orb6_join` (ORB6 → WDS) and `orb6_conventions` (T0 unit codes, node equinox). `load_wds(path)` and `load_orb6(path)` are parse + prepare; the path is required.
- **Why:** existing users of the raw parsers are not affected (0.3.0 is non-breaking), and the conditioning has one home that every analysis can share.
- **Requirements:** numpy ≥ 2.0 (vectorised `np.strings`), Python ≥ 3.11.

### L-02 Missing values are masked, never guessed
- **Choice:** blank or unreadable fields become masked values. The WDS writes −1 as a placeholder in the date, position-angle and separation fields of pairs with no measures (`num_obs` = 0); negative values of `first_date`, `last_date`, `first_pa`, `last_pa`, `first_sep` and `last_sep` are therefore masked too. In ORB6, a blank or unknown unit code masks the value (L-07).
- **Why:** read literally, −1 would pass as a real date, angle or separation.
- **Numbers:** 1,548 `first_pa` values and 58 dates are masked as placeholders on the full catalogue.

### L-03 P-coded proper motions × 10
- **Choice:** WDS proper motions (cols 81–97) are in arcsec per 1000 yr, i.e. mas/yr, with RA already reduced to a great circle (`pmra` includes cos δ). Rows with note code P give a "100-year proper motion" (arcsec per century = 10 mas/yr per unit), so all four columns (`pri_pmra`, `pri_pmdec`, `sec_pmra`, `sec_pmdec`) are multiplied by 10 (`P_FACTOR`) in those rows.
- **Why:** checked against known stars: Procyon −071 −102 → −710, −1020 (true ≈ −714, −1036); μ Cas +342 −160 → +3420, −1600; 40 Eri −224 −342 → −2240, −3420.
- **Residual ambiguity:** the format document does not say whether P applies to the secondary's columns (90–97). Of the 172 P rows with both motions, 53 have a secondary motion within 20 % of the primary's (co-moving pairs such as Sirius AB, 40 Eri BC), and 14157+1911 HDS2003 gives Arcturus' motion only in the secondary columns, correct only after × 10. 108 rows have a small secondary motion belonging to an unrelated field star, for which the unit cannot be decided; 11 are mixed. 327 rows carry code P.

### L-04 Component labels
- **Choice:** a blank WDS components field means AB; the shorthand `Aa1,2` is expanded to `Aa1,Aa2` (the form ORB6 writes); spaces are removed (`normalise_components`). The raw field is kept as `components_raw`. `split_components` gives the primary and secondary labels (`AB` → A / B, `AB,C` → AB / C, `Aa,Ab` → Aa / Ab, `A,BC` → A / BC). A label of two or more upper-case letters (`AB`, `BC`) stands for more than one star (`is_multiple_label`); `Aa`, `Aa1` and `B` are single. Every component pair is kept; `primary_is_multiple`, `secondary_is_multiple` and `involves_multiple` let an analysis exclude or separate hierarchical pairs.
- **Why:** the WDS and ORB6 labels must be comparable for the join (L-09), and no pair is dropped at the conditioning stage.
- **Numbers:** 114,916 of 157,237 WDS component fields are blank.

### L-05 Note codes as boolean columns
- **Choice:** each WDS note code (cols 108–111) becomes a boolean column `note_<code>` (`NOTE_CODES`: N, B, C, I, K, L, M, O, P, R, S, T, U, V, W, X, Y, Z). A code may stand in any of the four columns, so the whole field is searched. The flags are recorded for diagnostics; the library selects nothing on them.
- **Why:** S, T, Y and Z are parallax-based physical / optical assessments and U and V are based on proper motion, so they may themselves come from Gaia; selecting on them would be circular for a Gaia-based analysis. That choice is left to the user.

### L-06 Arcsecond coordinates and their precision
- **Choice:** the J2000 arcsecond coordinates (WDS cols 113–130, ORB6 cols 1–18) are parsed in a vectorised way (`parse_arcsec_coords`) into `ra`, `dec` (deg), `coord_ok` and `coord_precision`: `full` (`HHMMSS.ss±DDMMSS.s`), `reduced` (fewer decimals, e.g. `062206.  +242648. `) or `none` (blank or malformed; `ra`, `dec` masked). Out-of-range fields (hours ≥ 24, minutes or seconds ≥ 60, degrees > 90) count as malformed. In the WDS the position is that of the primary of the *subsystem* (the B position for a BC pair).
- **Why:** reduced-precision positions are still usable for matching, but a user should be able to tell them apart.

### L-07 ORB6 unit codes
- **Choice:** the period is converted to years from its code (`PERIOD_UNITS`: y, d, c, h, m) and the semi-major axis to arcsec (`SEMI_MAJOR_UNITS`: a, m = mas, M = arcmin, u = μas). Errors are in the unit of their value and are converted with it. A blank or unknown code masks the value. The raw codes are kept (`period_units_raw`, `semi_major_units_raw`). T0 is not converted by `prepare_orb6` (see L-10).
- **Numbers:** period codes y 3,359, d 648, c 35, h 6, m 1, blank 2; semi-major codes a 3,208, m 827, M 2 (alp Cen + Proxima), u 0, blank 14. The format document calls h and m "not yet used", but they are.

### L-08 Duplicate orbits: `orbit_preferred`
- **Choice:** every ORB6 orbit is kept, and `orbit_preferred` marks exactly one per pair, grouped by (`wds_id`, `discoverer`, `components`): lowest grade first (grades 7, 8 and 9 tie for last), then the latest `last_date` (missing counts as oldest), then the earliest position in the file.
- **Why:** an analysis usually needs one orbit per pair, but the others stay available. Grade 7 is not defined in the format document or on the USNO grading page; its 41 rows are mostly eclipsing or spectroscopic orbits from other techniques, so it is *inferred* to be another not-gradable class like 8 (interferometric) and 9 (astrometric).
- **Numbers:** 4,051 orbits, 3,938 pairs, one preferred orbit each.

### L-09 Tiered ORB6 → WDS join
- **Choice:** `join_to_wds` joins each orbit to a WDS row in tiers and records the tier in `join_method`: (1) `exact` on WDS ID + discoverer + components; (2) `id+components` on WDS ID + components, only for orbits whose raw components field is not blank and only when the candidates share one `pair_key`; (3) `id_only_single_pair` on the WDS ID alone, only when the system has exactly one WDS pair **and** the ORB6 discoverer is not a WDS discoverer code anywhere in the full catalogue (pass the full set as `wds_discoverers` when the WDS table has been reduced). A lower tier never takes a row joined at a higher tier. Unjoined rows have `join_method = 'none'` and a masked `wds_row`; `wds_system_exists` separates "no WDS system" from "not matched".
- **Why:** many ORB6 designations differ from the WDS ones (other catalogue names, inner subsystems), but a wrong join is worse than a missing one. Without the discoverer check, inner-subsystem orbits joined the outer pair (HO 3 Aa,Ab and Aa1,Aa2 joined HO 3 AB); without the blank-components rule, 107 Psc, an astrometric orbit with a = 4.55 mas, joined HJ 2071 AB, a 54″ pair.
- **Numbers (full catalogues):** exact 3,465; id+components 0; id_only_single_pair 77; none 509 (318 no WDS system, 191 not matched, 5.1 % of the 3,733 rows whose system exists). Exact joins cover 3,383 of the 3,938 pairs. Details: [orb6-wds-join.md](orb6-wds-join.md).

### L-10 T0 unit codes and the node equinox
- **Choice:** `t0_julian_year` converts the periastron time to Julian years from its code: `y` fractional Besselian year; `d` JD − 2,400,000; `m` MJD; `c` Besselian year / 100; and the undocumented `j` as a Besselian year, like `y`. `t0_error_years` converts its error (d, m: days / 365.25; y, j: as given; c: × 100). The node is for the orbit's equinox, a blank equinox being taken as 2000; `precess_node` carries it to J2000 to first order, Ω₂₀₀₀ = Ω_eq + n sin α sec δ (2000 − eq), n = 20.04″/yr, with α, δ the ORB6 J2000 position. `precess_position_angle` does the same for any position angle between two equinoxes.
- **Why:** neither ORB6 document says how the node is to be precessed or what a blank equinox means, and `j` is in neither. The USNO ORB6 ephemeris is reproduced (3,399 complete grade 1–5 orbits, to the rounding of θ) only with Besselian dates, θ for the equinox of date with blank = 2000, and `j` read as Besselian: CHR 240 (P = 1.42 yr) matches to 0.06° that way and misses by up to 1.0° with T0 as a Julian year; HDS1895 and HO 276AB agree likewise. The first-order formula is enough: the largest change in the file, 1900 → 2000 at δ ≈ 69°, is about 1.4°.
- **Numbers:** T0 codes y 3,223, d 642, m 111, c 5 (all P > 20,000 yr, although the format document says c is used only for alp Cen + Proxima), j 6 (references of 2023–2025, T0 2006–2027), blank 64. Equinoxes: 2000 (2,111), blank (1,920), 1900 (13), 2010 (3), 1950 (2), 2006 (1), 2020 (1).

### L-11 Column boundaries of the ORB6 parser
- **Choice:** the ORB6 column boundaries follow `orb6format.txt`, with two fields deliberately wider to read real rows that overflow it: `period_error` extends to col 105 (MKT 11Aa,Ab) and `sec_mag` starts at col 73 (HDS2502AB). `node_flag` (col 152: `*` node identified, `q` flipped) and `lon_periastron_flag` (col 214: `q` quadrant corrected) are separate columns; the values in `node` and `lon_periastron` are as listed.
- **History (0.2.x):** `j2000` was read from cols 1–20 and picked up the first digit of the WDS ID; `period` started at col 82 (33 periods ≥ 10,000 lost their first digit); `period_error` at col 95 (54 rows), `semi_major_error` at col 117 (7 rows), `time_periastron_error` at col 177 (32 rows); `node` and `lon_periastron` included the flag column, so 30 and 52 values were masked. All fixed.
- **Remaining:** four catalogue rows are misaligned beyond any layout fix (13088+0513 VSP2021a, 17457−2900 PkO2022, two rows of 17563−1549 WAI2023), and 22479−5705 B 2059 has `--.` in its eccentricity error; their unreadable fields are masked.

### L-12 Layout of `wds_comp_dr3.txt`
- **Choice:** `parse_wds_comp_dr3` is a raw parser like the other two: one row per line, fields as they are. No format document for the file could be found, so its column boundaries were read from the file itself (all 287,699 lines of the copy downloaded 2026-12-19, which has no header). Cols 1–37 and 59–130 match `wdsweb_summ2.txt`. Col 18–22 holds one component (`A`, `Ca`), not a pair. The position angle and separation are a single F6.2 / F8.3 pair (cols 39–44, 46–53) and are named `last_pa`, `last_sep`: they agree with the summary's last measure (BU 860: 107.30 / 6.594 against 107 / 6.6), and they are not capped at 999.9″ (WIS 1: 1135.200). Col 113–130 is this component's own position. `type_code` (cols 132–133) is always `**`, and its meaning is not documented. `role` (col 134) is `p` or `s` and is taken to mark the pair's primary or secondary: a primary has a `p` line with its first pair, and each secondary an `s` line with the same pair fields; later pairs of the same primary have only the `s` line (ES 2543 AC). The component positions agree with the pair's `last_pa` and `last_sep` (pairs wider than 5″: median PA difference 0.08°), but 85% of those last measures are dated 2015 or 2016, Gaia's epoch, so this does not show how the positions were obtained.
- **Gaia tail:** after col 134, the line ends in ` DR3 <source_id>` (234,552 lines; 15–19 digits), or `.` with no source (53,147), or, on three lines (FOX 138C, TOK 271C, STF1819B), `<TAB>Gaia DR3 <source_id>`. Because the width varies, the field runs to the end of the line (`end=None` in the column list, new in `parser.py`), and it is decoded into `gaia_release` (`DR3`, or empty) and `gaia_source_id`. `gaia_source_id` is a masked int64 column: the generic `'i'` format turns a missing value into a float NaN, and as float64 a 19-digit source ID loses its last digits. A tail that cannot be decoded is masked with a warning; none occur in the copy at hand.
- **Note:** a component in several pairs has one line per pair (STT 547D in AD and BD), so (`id`, `discoverer`, `component`) is not unique.

### L-13 Header of the WDS summary found by content
- **Choice:** `parse_wdsweb` skips every line before the first one that starts with a WDS identifier (`ddddd±dddd`), not a fixed four lines. The number of lines skipped is in `table.meta['header_lines']`, and `prepare_wds` and `prepare_orb6` keep the raw table's `meta`, so `wds_row` n is catalogue line `header_lines + n + 1`. Lines after the first data line are never skipped: a malformed line inside the data still gives a row. `wdsweb_header_lines = 4` stays as the documented count. `parse_file` takes the pattern as `data_start`; `parse_sixth_orbital` and `parse_wds_comp_dr3` still skip a fixed count (7 and 0).
- **Why:** the download of 2026-12-19 starts with an extra `<pre>` line, so the fourth line skipped was a header line and the fifth (blank) became a junk first row (`wds_id` `0.0`, 157,995 rows instead of 157,994).

## Open issues

- **Unjoined ORB6 orbits.** 509 of 4,051 orbits have `join_method = 'none'`: 318 have a WDS ID with no row in the WDS summary (305 grade 9, 10 grade 7, 3 grade 8; mostly astrometric binaries such as LTT 9831 and alp Phe), and 191 have a WDS system but no matching pair (114 WDS designations whose components are not in the WDS summary, mostly inner subsystems, and 77 non-WDS names in systems with more than one pair). The 114 inner-subsystem rows could be reviewed by hand. Also noted: LTT 9831 has a = 14.31 with unit `a` (arcsec), probably mas mislabelled; it is kept as stated.
- **WDS separations capped at 999.9″.** The separation fields are F5.1, so 999.9 is their maximum: 527 rows have `last_sep` = 999.9 exactly (e.g. 00016-0102 WIS 1, 00059+1805 LEP 1AE). The true separation is ≥ 999.9″ and unknown, but the value is kept as if measured. Whether to mask it (with a flag) is undecided; `first_sep` has the same limit.

## Column reference

### `prepare_wds` (one row per WDS pair; nothing is dropped)

| Column | Type / unit | Notes |
|---|---|---|
| `wds_row` | int64 | Row index in the source file (0-based); primary key |
| `wds_id` | str | Cols 1–10 |
| `discoverer` | str | Cols 11–17, spaces removed |
| `components_raw` | str | As printed, possibly blank |
| `components` | str | Normalised (L-04) |
| `primary_label`, `secondary_label` | str | From `split_components` |
| `primary_is_multiple`, `secondary_is_multiple`, `involves_multiple` | bool | L-04 |
| `pair_key` | str | `wds_id + discoverer + components`, the join key |
| `key_duplicate` | bool | More than one row has this `pair_key` |
| `n_pairs_in_system` | int64 | Rows with the same `wds_id` |
| `first_date`, `last_date` | float, yr | Masked if missing or negative (L-02) |
| `num_obs` | int64 | |
| `first_pa`, `last_pa` | float, deg | Masked if missing or negative |
| `first_sep`, `last_sep` | float, arcsec | Masked if missing or negative; capped at 999.9 (open issue) |
| `pri_mag`, `sec_mag` | float, mag | Band set by `note_B` / `note_K` / `note_R`; V or mixed otherwise |
| `spectral` | str | |
| `pri_pmra`, `pri_pmdec`, `sec_pmra`, `sec_pmdec` | float, mas/yr | P factor applied (L-03); masked if missing |
| `dm` | str | Durchmusterung number |
| `notes` | str | The four raw characters |
| `note_N` … `note_Z` | bool | One per code in `NOTE_CODES` (L-05) |
| `j2000_str` | str | Cols 113–130 |
| `ra`, `dec` | float, deg | Masked where unparsed (L-06) |
| `coord_ok` | bool | |
| `coord_precision` | str | `full` / `reduced` / `none` |

### `prepare_orb6` (one row per orbit; nothing is dropped)

| Column | Type / unit | Notes |
|---|---|---|
| `orb6_row` | int64 | Row index in the source file; primary key |
| `wds_id` | str | Cols 20–29 |
| `designation_raw` | str | Cols 31–44 |
| `discoverer`, `components_raw` | str | From `split_designation` (first 7 characters / the rest, spaces removed) |
| `components` | str | Normalised as in the WDS (L-04) |
| `ads_id`, `hd_id`, `hip_id` | int64, masked | |
| `pri_mag`, `sec_mag` | float, mag | |
| `pri_mag_flag`, `sec_mag_flag` | str | `>`, `<`, `v`, `k`, `?` or blank |
| `period_units_raw`, `semi_major_units_raw` | str | The unit codes |
| `period`, `period_error` | float, yr | L-07 |
| `semi_major`, `semi_major_error` | float, arcsec | L-07 |
| `inclination`, `inclination_error` | float, deg | |
| `node`, `node_error` | float, deg | For the orbit's equinox (L-10) |
| `node_flag` | str | `*`, `q` or blank (L-11) |
| `lon_periastron`, `lon_periastron_error` | float, deg | |
| `lon_periastron_flag` | str | `q` or blank (L-11) |
| `eccentricity`, `eccentricity_error` | float | |
| `time_periastron`, `time_periastron_error` | float | As in the catalogue; convert with `t0_julian_year`, `t0_error_years` (L-10) |
| `time_periastron_units` | str | y, d, m, c, j or blank |
| `equinox` | int64, masked | Blank = 2000 (L-10) |
| `last_date` | float, yr | |
| `grade` | int64 | 1–5, 7, 8 or 9 (L-08) |
| `reference`, `notes` | str | |
| `j2000_str` | str | Cols 1–18 |
| `ra`, `dec`, `coord_ok`, `coord_precision` | deg / bool / str | As for the WDS (L-06) |
| `orbit_preferred` | bool | L-08 |

### `join_to_wds` (adds three columns to the prepared ORB6 table)

| Column | Type | Notes |
|---|---|---|
| `wds_row` | int64, masked | Foreign key into the `prepare_wds` table; masked if unjoined |
| `join_method` | str | `exact`, `id+components`, `id_only_single_pair` or `none` (L-09) |
| `wds_system_exists` | bool | The orbit's `wds_id` occurs in the WDS table |

`join_summary(joined)` returns the row count of each `join_method`, plus `none_no_wds_system`, `none_not_matched` and `system_exists`.

### `parse_wds_comp_dr3` (raw; one row per line of `wds_comp_dr3.txt`)

| Column | Type | Notes |
|---|---|---|
| `id`, `discoverer` | str | As in `parse_wdsweb` |
| `component` | str | This component's label (cols 18–22) |
| `first_date`, `last_date`, `num_obs` | int | Of the pair |
| `last_pa`, `last_sep` | float | Of the pair; deg (−1.00 = none) and arcsec |
| `pri_mag`, `sec_mag`, `spectral`, `pri_pm_ra`, `pri_pm_dec`, `sec_pm_ra`, `sec_pm_dec`, `dm`, `notes` | | Of the pair, as in `parse_wdsweb` (NaN where blank) |
| `j2000` | str | This component's J2000 arcsecond coordinates |
| `type_code` | str | `**` |
| `role` | str | `p` primary, `s` secondary of the pair |
| `gaia_release` | str | `DR3`, or empty when there is no source |
| `gaia_source_id` | int64, masked | Gaia source ID; masked when there is none (L-12) |
| `discoverer_normalized` | str | `discoverer` without blanks |
