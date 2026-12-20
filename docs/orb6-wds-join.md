# The ORB6 → WDS join

This guide explains how `join_to_wds` links each orbit in the Sixth Catalog of Orbits of Visual Binary Stars (ORB6) to a pair in the Washington Double Star catalogue (WDS). It covers what the two catalogues contain, how each is prepared so that their identifiers can be compared, the three-tier join and why it is built that way, what the output records, and the known limits.

The join is a match on catalogue identifiers. It uses no coordinates, magnitudes or orbital elements.

Related conventions in [conventions.md](conventions.md): L-04 (component labels), L-08 (`orbit_preferred`), L-09 (the join), L-11 (ORB6 column boundaries), and the open issue on unjoined orbits.

![Data and decision flow of the join: both catalogues are parsed and their identifiers normalised, then each ORB6 row passes through the three join tiers to exact, id+components, id_only_single_pair or none.](figures/orb6-wds-join.svg)

*Figure: data and decision flow. Grey: inputs; blue: processing; yellow: decisions; green: joined rows and outputs; red: unjoined rows. Counts are from the full catalogues. Source: [figures/orb6-wds-join.dot](figures/orb6-wds-join.dot).*

```python
from wds_astropy_table import load_wds, load_orb6, join_to_wds, join_summary

wds = load_wds("wdsweb_summ2.txt")
orb = load_orb6("orb6orbits.txt")
joined = join_to_wds(orb, wds)
print(join_summary(joined))
```

---

## 1. Why the join is conservative

An orbit that cannot be joined to a WDS pair cannot be linked to anything the WDS knows about the pair (its measures, magnitudes, proper motions, or a cross-match built on the WDS). A *wrong* join is worse: it would attach an orbit to a different pair. The join therefore prefers leaving an orbit unjoined to guessing (L-09).

---

## 2. The two catalogues and their identifiers

### 2.1 WDS summary (`wdsweb_summ2.txt`)

There is one line per *pair*, and a system with several components has several lines. The 2025-09-24 version has 157,237 lines in 131,441 systems. Three fields identify a pair:

| Field | Columns | Example | Meaning |
|---|---|---|---|
| WDS ID | 1–10 | `00014+3937` | The system, from its J2000 position (HHMMm±DDMM). Shared by every pair of the system. |
| Discoverer code | 11–17 | `HLD  60` | Who first measured the pair, plus a running number. |
| Components | 18–22 | `AB`, `AB,C`, `Aa,Ab`, blank | Which members of the system make up the pair. |

The combination (WDS ID, discoverer, components) identifies a pair uniquely in all but a few cases (see `key_duplicate` below).

### 2.2 ORB6 (`orb6orbits.txt`)

There is one line per *orbit*, and a pair can have several published orbits. The 2025-11-18 version has 4,051 rows describing 3,938 distinct pairs. ORB6 gives:

| Field | Columns | Example | Notes |
|---|---|---|---|
| WDS ID | 20–29 | `00014+3937` | Same scheme as the WDS. |
| Designation | 31–44 | `HLD  60` + components | Usually the WDS discoverer code followed by the components, but sometimes another catalogue's name (`LTT 9831`, `alp Phe`, `107 Psc`, `BD+36  212`). |
| J2000 coordinates | 1–18 | `000000.91-192955.8` | Not used by the join. |

ORB6 has no separate components field. The components are the part of the designation after the first seven characters.

---

## 3. Parsing and preparation

Both files are read by `parse_wdsweb` and `parse_sixth_orbital` (the ORB6 column boundaries are those of L-11), then prepared by `prepare_wds` and `prepare_orb6`. Neither drops any rows. The preparation that matters for the join is described below; the other derived columns are listed in the column reference of [conventions.md](conventions.md).

### 3.1 Discoverer codes

- **WDS:** the discoverer field (cols 11–17) with every space removed, so `HLD  60` becomes `HLD60`.
- **ORB6:** `split_designation` takes the first 7 characters of the designation as the discoverer and removes the spaces in the same way. The rest of the designation, with its spaces removed, becomes the raw components.

When the designation is another catalogue's name, the split gives meaningless parts. For example, `LTT 9831` splits into discoverer `LTT983` and components `1`. These rows are kept as they are. The join treats such a "discoverer" as untrusted (tier 3, §4.3).

### 3.2 Component labels

Both catalogues pass their components through the same function, `normalise_components`, so that the labels can be compared (L-04):

| Raw | Normalised | Rule |
|---|---|---|
| *(blank)* | `AB` | A blank field means the pair is AB (WDS convention). |
| `Aa1,2` | `Aa1,Aa2` | WDS shorthand expanded to the full form that ORB6 writes. |
| `A B` | `AB` | Spaces removed. |

The raw field is kept as `components_raw`, because a blank that was normalised to `AB` is weaker evidence than an explicit `AB` (tier 2, §4.2). In the WDS, 114,916 of 157,237 component fields are blank.

### 3.3 The WDS pair key

`prepare_wds` builds

```
pair_key = wds_id + discoverer + components        e.g. "00014+3937HLD60AB"
```

It also adds:

- `key_duplicate`: true where more than one WDS row has the same key. The join always takes the first such row.
- `n_pairs_in_system`: the number of WDS rows that share the WDS ID.
- `wds_row`: the 0-based row number in the WDS file, counted from the first data line (catalogue line `meta['header_lines'] + wds_row + 1`, L-13), the stable identifier of a WDS pair. The join's output points to WDS pairs by `wds_row`.

### 3.4 Preferred orbit (L-08)

`prepare_orb6` marks exactly one orbit per ORB6 pair as `orbit_preferred` (`flag_preferred`), grouping by (`wds_id`, `discoverer`, `components`). The orbits of a group are ranked by:

1. **Grade**, lowest first. ORB6 grades run from 1 ("definitive") to 5 ("indeterminate"). Grades 8 (interferometric) and 9 (astrometric) are "not gradable". Grade 7 occurs in 41 rows but is not defined in the format document; it is inferred to be another not-gradable class (the rows are mostly eclipsing or spectroscopic orbits). Grades 7, 8 and 9 tie for last place.
2. **Latest `last_date`** (the date of the last observation used). A missing date counts as the oldest.
3. **Earliest position in the file.**

Every orbit is kept. The flag only says which orbit to use by default.

---

## 4. The three-tier join (L-09)

`join_to_wds` tries three tiers for each ORB6 row, in order, and stops at the first that succeeds. It records the tier in `join_method` and the target pair in `wds_row`. A lower tier never takes a row that a higher tier has already joined. Several orbits may join the same WDS pair, since a pair can have several published orbits.

```
for each ORB6 row (wds_id i, discoverer d, components c):
    tier 1  exact               i+d+c is a WDS pair_key                    → join
    tier 2  id+components       raw components not blank, and the WDS rows
                                with (i, c) share one pair_key             → join
    tier 3  id_only_single_pair system i has exactly one WDS pair, and
                                d is not a WDS discoverer code anywhere    → join
    else    none                wds_row masked
```

### 4.1 Tier 1: `exact`

This tier requires the WDS ID, the discoverer code and the normalised components to all be equal, i.e. the ORB6 key equals a WDS `pair_key`. It is the normal case: 3,465 of 4,051 rows join here, covering 3,383 of the 3,938 distinct ORB6 pairs.

### 4.2 Tier 2: `id+components`

This tier matches on WDS ID and components and ignores the designation. It is meant for orbits whose discoverer code is written differently from the WDS's. It applies only when both of these hold:

- **The raw ORB6 components field is not blank.** A blank field normalised to `AB` does not say which pair is meant. (Without this condition, `107 Psc`, an astrometric orbit with a = 4.55 mas, joined `HJ 2071 AB`, a 54″ visual pair in the same system.)
- **All the WDS rows that match (WDS ID, components) share one `pair_key`.** If two different WDS pairs in the system have the same component label (for example two discoverers' `AB`), the tier gives up rather than choose one.

On the current catalogues this tier joins 0 rows. It is kept as a safety net, because it costs nothing and is still correct.

### 4.3 Tier 3: `id_only_single_pair`

This tier matches on WDS ID alone, and only when both of these hold:

- **The WDS system has exactly one pair**, so there is only one possible target.
- **The ORB6 "discoverer" is not a WDS discoverer code anywhere in the full catalogue.** This tells a foreign name (`alp Phe`, `LTT 9831`), which carries no component information, from a real WDS designation whose components simply differ.

Without the second condition, inner-subsystem orbits joined the outer pair: `HO 3 Aa,Ab` and `HO 3 Aa1,Aa2` joined `HO 3 AB`, the only WDS line in that system. A real WDS designation that fails tiers 1–2 names a pair that is not in the WDS summary, so it stays `none`.

The set of WDS discoverer codes should come from the **full** WDS. It defaults to the discoverers of the `wds` table passed in; when that table has been reduced to a subset, pass the full catalogue's set as `wds_discoverers`, otherwise a code would seem "foreign" just because its rows were outside the subset. On the full catalogues, 77 rows join at this tier.

### 4.4 Unjoined rows: `none`

Rows that fail all three tiers get `join_method = 'none'` and a masked `wds_row`. The column `wds_system_exists` separates them into two groups:

| Group | `wds_system_exists` | Count (full catalogues) | Typical cause |
|---|---|---|---|
| No WDS system | False | 318 | The WDS ID is not in the WDS summary at all. Mostly astrometric binaries (305 of grade 9) such as LTT 9831 and alp Phe. |
| Not matched | True | 191 | The system exists but no tier applied: 114 WDS designations whose components are not in the WDS summary (mostly inner subsystems), and 77 foreign names in systems with more than one pair. |

The 191 "not matched" rows are 5.1 % of the 3,733 rows whose system exists.

---

## 5. Output

`join_to_wds` returns a copy of the prepared ORB6 table with three more columns: `wds_row` (masked if unjoined), `join_method` and `wds_system_exists`. Its input is not modified.

To bring the WDS columns into the orbit table, join on `wds_row`. To restrict to one orbit per pair, filter on `orbit_preferred`. `join_summary` counts the rows per tier and the two kinds of `none`.

### 5.1 Expected counts (full catalogues)

| Quantity | Count |
|---|---|
| WDS rows / systems | 157,237 / 131,441 |
| Blank components normalised to AB | 114,916 |
| ORB6 rows / distinct pairs (one `orbit_preferred` each) | 4,051 / 3,938 |
| Join `exact` / `id+components` / `id_only_single_pair` / `none` | 3,465 / 0 / 77 / 509 |
| `none`: no WDS system / not matched | 318 / 191 |
| Distinct ORB6 pairs joined exactly | 3,383 of 3,938 |

---

## 6. Known limits

- **Unjoined orbits** (open issue in [conventions.md](conventions.md)). 509 orbits do not join. The 114 inner-subsystem rows could be reviewed by hand.
- **Inner subsystems are absent from the WDS summary.** An orbit of `Aa,Ab` cannot join while the WDS lists only `AB`. Mapping such an orbit onto the outer pair would be wrong, so this is not a bug in the join.
- **Tier 3 trusts the WDS ID alone.** For a foreign-named orbit in a single-pair system, the orbit is assumed to describe that pair. This is sound when the system has only one known pair, but an astrometric orbit of an unseen companion could still be attached to a wide visual pair in this way. Comparing the ORB6 semi-major axis with the WDS separation is a useful sanity check.
- **Duplicate WDS keys.** Where `key_duplicate` is true, the join targets the first row with that key.
- **The join does not check consistency.** It does not compare ORB6 coordinates, magnitudes or the orbit's predicted separation with the WDS.
