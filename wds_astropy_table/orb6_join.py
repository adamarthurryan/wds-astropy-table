"""Join the prepared ORB6 table to the prepared WDS summary table.

Conventions
-----------
* **Join to WDS** (L-09): tier 1 ``exact`` on wds_id + discoverer + components;
  tier 2 ``id+components`` on wds_id + components, ignoring the designation, accepted only
  when it identifies one WDS pair and only for rows whose *raw* components field is not
  blank (a blank field, normalised to ``AB``, does not say which pair is meant: e.g.
  ``107 Psc``, an astrometric orbit, would otherwise join the 54" pair HJ 2071 AB); tier 3 ``id_only_single_pair`` on wds_id alone when the
  system has exactly one WDS pair **and** the ORB6 discoverer is not a WDS discoverer code
  anywhere in the catalogue. A real WDS designation whose components fail tiers 1-2
  (e.g. ``HO 3Aa,Ab`` in a system whose only WDS pair is ``HO 3AB``) is a different pair
  and stays ``none``. Lower tiers never take a row that joined at a higher tier.
  The output column ``wds_system_exists`` tells the two kinds of ``none`` apart: the
  ORB6 wds_id has no WDS row at all ("no WDS system") or it has but no tier matched
  ("not matched").
"""
from __future__ import annotations

import numpy as np
from astropy.table import MaskedColumn, Table

JOIN_METHODS = ("exact", "id+components", "id_only_single_pair", "none")


def join_to_wds(orb: Table, wds: Table, wds_discoverers: set[str] | None = None) -> Table:
    """Tiered join (L-09). Adds wds_row (masked if unjoined) and
    join_method in {'exact', 'id+components', 'id_only_single_pair', 'none'}.
    A WDS row can be the target of several orbits. Tier 2 and tier 3 never take
    an ORB6 row that already joined at a higher tier.

    ``wds_discoverers`` is the set of known WDS discoverer codes (spaces removed) used to
    decide whether an ORB6 designation is a WDS designation (tier 3 applies only when it is
    not). It defaults to the unique ``discoverer`` values of ``wds``; pass the full
    catalogue's set when ``wds`` has been reduced to a subset of systems.

    Tier 2 is skipped for rows whose raw components (``components_raw``, required) are
    blank. It accepts a match only if all candidate WDS rows share one ``pair_key`` (the
    first row of a duplicated key is taken); otherwise the row is left for tier 3 / ``none``.

    Also adds ``wds_system_exists`` (bool): the row's wds_id occurs in ``wds``. Unjoined
    rows with False are "no WDS system", with True "not matched".
    """
    if wds_discoverers is None:
        wds_discoverers = set(np.unique(np.asarray(wds["discoverer"], dtype=str)).tolist())
    w_row = np.asarray(wds["wds_row"], dtype=np.int64)
    w_id = np.asarray(wds["wds_id"], dtype=str).tolist()
    w_comp = np.asarray(wds["components"], dtype=str).tolist()
    w_key = np.asarray(wds["pair_key"], dtype=str).tolist()

    exact: dict[str, int] = {}
    by_id_comp: dict[tuple[str, str], dict[str, int]] = {}
    by_id: dict[str, list[int]] = {}
    for r, i, c, k in zip(w_row.tolist(), w_id, w_comp, w_key):
        exact.setdefault(k, r)
        by_id_comp.setdefault((i, c), {}).setdefault(k, r)
        by_id.setdefault(i, []).append(r)

    o_id = np.asarray(orb["wds_id"], dtype=str).tolist()
    o_disc = np.asarray(orb["discoverer"], dtype=str).tolist()
    o_comp = np.asarray(orb["components"], dtype=str).tolist()
    o_blank = (np.strings.strip(np.asarray(orb["components_raw"], dtype=str)) == "").tolist()

    n = len(orb)
    row = np.zeros(n, dtype=np.int64)
    method = np.full(n, "none", dtype="U19")
    for j in range(n):
        i, d, c = o_id[j], o_disc[j], o_comp[j]
        r = exact.get(i + d + c)
        if r is not None:
            row[j], method[j] = r, "exact"
            continue
        cand = None if o_blank[j] else by_id_comp.get((i, c))
        if cand is not None and len(cand) == 1:
            row[j], method[j] = next(iter(cand.values())), "id+components"
            continue
        system = by_id.get(i)
        if system is not None and len(system) == 1 and d not in wds_discoverers:
            row[j], method[j] = system[0], "id_only_single_pair"

    out = orb.copy(copy_data=True)
    out["wds_row"] = MaskedColumn(row, mask=method == "none")
    out["join_method"] = method
    out["wds_system_exists"] = np.array([i in by_id for i in o_id], dtype=bool)
    return out


def join_summary(joined: Table) -> dict[str, int]:
    """Row counts of a joined ORB6 table: one per ``join_method``, plus the two kinds of
    ``none``: ``none_no_wds_system`` and ``none_not_matched``, and ``system_exists``
    (rows whose wds_id is in WDS; the base for the not-matched fraction)."""
    method = np.asarray(joined["join_method"], dtype=str)
    exists = np.asarray(joined["wds_system_exists"], dtype=bool)
    out = {m: int((method == m).sum()) for m in JOIN_METHODS}
    out["none_no_wds_system"] = int(((method == "none") & ~exists).sum())
    out["none_not_matched"] = int(((method == "none") & exists).sum())
    out["system_exists"] = int(exists.sum())
    return out
