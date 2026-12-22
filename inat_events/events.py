"""Observation events: count visits, not photos.

A *visit* is one observer, in one grid cell, on one date. An *event* for a
species is a visit that recorded it at least once. Counting events instead of
observations keeps one person logging 40 lizards on one hike from counting 40
times. The approach follows Giovanni Rapacciuolo's California coastal
biodiversity work:
https://github.com/giorap/calcoast.dob-analyses (get-data/code/process-iNat-observations.R)
"""

import pandas as pd

# Effort cutoffs from Rapacciuolo et al. (Oikos): high-effort visits recorded
# 20 or more species, low-effort visits 10 or fewer. Visits in between are
# "medium" and fall in neither group.
HIGH_EFFORT_MIN_SPECIES = 20
LOW_EFFORT_MAX_SPECIES = 10


def add_visit_ids(df, observer="recordedBy", cell="cell_id", date="eventDate"):
    """Add a ``visit_id`` column: cell, observer and full date.

    Observations with no observer can't be grouped into visits and are dropped.
    """
    df = df.dropna(subset=[observer]).copy()
    dates = pd.to_datetime(df[date]).dt.strftime("%Y-%m-%d")
    df["visit_id"] = df[cell].astype(str) + "_" + df[observer].astype(str) + "_" + dates
    return df


def visit_species(df, keep=("class", "common_name"), observer="recordedBy", cell="cell_id", date="eventDate"):
    """Collapse observations to one row per visit and species: the event table.

    ``n_observations`` is how many observations of that species the visit
    logged. Columns in ``keep`` that exist are carried along (first value).
    Everything else in this module that counts events starts from this table.
    """
    keep = [c for c in keep if c in df.columns]
    group = ["visit_id", "species"]
    agg = {
        cell: "first",
        observer: "first",
        date: "first",
        "year": "first",
        **{c: "first" for c in keep},
    }
    events = df.groupby(group, sort=False).agg(agg)
    events["n_observations"] = df.groupby(group, sort=False).size()
    return events.reset_index()


def visit_effort(events, high_min=HIGH_EFFORT_MIN_SPECIES, low_max=LOW_EFFORT_MAX_SPECIES):
    """Summarize each visit: distinct species, observations and an effort label.

    Effort is based on distinct species, per the Oikos paper: ``high`` for
    ``high_min`` or more species, ``low`` for ``low_max`` or fewer, ``medium``
    for anything in between.
    """
    visits = events.groupby("visit_id").agg(
        n_species=("species", "nunique"),
        n_observations=("n_observations", "sum"),
    )
    visits["effort"] = "medium"
    visits.loc[visits["n_species"] >= high_min, "effort"] = "high"
    visits.loc[visits["n_species"] <= low_max, "effort"] = "low"
    return visits.reset_index()


def filter_effort(events, effort, **cutoffs):
    """Keep only events from visits with the given effort label(s)."""
    if isinstance(effort, str):
        effort = [effort]
    visits = visit_effort(events, **cutoffs)
    keep = visits.loc[visits["effort"].isin(effort), "visit_id"]
    return events[events["visit_id"].isin(keep)]


def species_events(events, by=None):
    """Count events per species, and each species' share of all visits.

    ``by`` optionally names extra columns (e.g. ``"common_name"`` or
    ``"year"``) to group on. With ``"year"``, shares are of that year's visits.
    """
    by = [by] if isinstance(by, str) else list(by or [])
    counts = events.groupby(["species", *by]).size().rename("events").reset_index()
    if "year" in by:
        visits = events.groupby("year")["visit_id"].nunique().rename("total_visits")
        counts = counts.merge(visits, on="year")
    else:
        counts["total_visits"] = events["visit_id"].nunique()
    counts["share_of_visits"] = counts["events"] / counts["total_visits"]
    return counts.sort_values("events", ascending=False, ignore_index=True)


def cell_events(events, species, reference=None, by_year=False, cell="cell_id"):
    """Count a species' events per grid cell and divide by the cell's totals.

    ``species`` is one species name or a list (a visit recording any of them
    counts once). ``reference`` is an optional list of species forming the
    comparison group, e.g. all lizards and snakes.

    Each share is calculated within the cell (or cell and year, with
    ``by_year=True``):

    - ``n``: visits in the cell that recorded the species
    - ``n_visits``: all visits in the cell
    - ``n_events``: all species events in the cell (a visit recording 12
      species is 12 events)
    - ``n_reference``: events for reference-group species in the cell
    - ``reporting_rate``: ``n / n_visits``, the share of visits that recorded it
    - ``share_of_events``: ``n / n_events``
    - ``share_of_reference``: ``n / n_reference``
    """
    species = [species] if isinstance(species, str) else list(species)
    keys = [cell, "year"] if by_year else [cell]

    out = events.groupby(keys).agg(n_visits=("visit_id", "nunique"), n_events=("species", "size"))
    focal = events[events["species"].isin(species)]
    out["n"] = focal.groupby(keys)["visit_id"].nunique()
    if reference is not None:
        ref = events[events["species"].isin(list(reference))]
        out["n_reference"] = ref.groupby(keys).size()
    out = out.fillna(0)
    out = out.astype({c: int for c in out.columns})

    out["reporting_rate"] = out["n"] / out["n_visits"]
    out["share_of_events"] = out["n"] / out["n_events"]
    if reference is not None:
        out["share_of_reference"] = out["n"] / out["n_reference"].where(out["n_reference"] > 0)
    return out.reset_index()


def to_grid(table, grid, cell="cell_id", keep_empty=False):
    """Join a per-cell table onto grid geometry for mapping or export."""
    how = "left" if keep_empty else "inner"
    return grid[[cell, "geometry"]].merge(table, on=cell, how=how)


def top_species_by_cell(events, group=None, cell="cell_id"):
    """Find the most recorded species (or group) in each cell.

    ``group`` optionally rolls species up first: a column name (e.g.
    ``"common_name"``) or a dict mapping species to a category. Species missing
    from the dict keep their own name. Returns each cell's top entry, its
    event count and its share of the cell's events.
    """
    events = events.copy()
    if group is None:
        events["group"] = events["species"]
    elif isinstance(group, str):
        events["group"] = events[group]
    else:
        events["group"] = events["species"].map(group).fillna(events["species"])

    totals = events.groupby(cell).size().rename("n_events")
    counts = events.groupby([cell, "group"]).size().rename("events").reset_index()
    counts = counts.sort_values([cell, "events"], ascending=[True, False])
    top = counts.drop_duplicates(cell).merge(totals, on=cell)
    top["share_of_events"] = top["events"] / top["n_events"]
    return top.reset_index(drop=True)


def co_observed(events, species, effort=None, **cutoffs):
    """Rank the species most often recorded on the same visits as ``species``.

    ``share`` is the fraction of the focal species' visits that also recorded
    each species. ``effort`` optionally limits it to ``"high"``, ``"low"`` or
    ``"medium"`` visits (see ``visit_effort``).
    """
    if effort is not None:
        events = filter_effort(events, effort, **cutoffs)
    focal_visits = events.loc[events["species"] == species, "visit_id"].unique()
    with_focal = events[events["visit_id"].isin(focal_visits) & (events["species"] != species)]
    counts = with_focal.groupby("species").size().rename("visits").reset_index()
    counts["share"] = counts["visits"] / len(focal_visits)
    return counts.sort_values("visits", ascending=False, ignore_index=True)


def dominant_observers(events, by, min_share, observer="recordedBy"):
    """Flag observers who account for at least ``min_share`` of the visits in a group.

    ``by`` is the column(s) defining the group, e.g. ``["cell_id"]`` or
    ``["cell_id", "impervious"]``. One person visiting the same backyard every
    day can dominate a small group even after counting by visit. There's no
    default threshold: pick one, write it down, and pass the returned
    ``visit_id`` values to ``exclude_visits``.

    Returns one row per flagged observer and group, with their visit IDs.
    """
    by = [by] if isinstance(by, str) else list(by)
    visits = events.drop_duplicates(["visit_id", *by])
    totals = visits.groupby(by).size().rename("group_visits")
    per = visits.groupby([*by, observer]).agg(
        visits=("visit_id", "size"), visit_ids=("visit_id", list)
    )
    per = per.join(totals, on=by)
    per["share"] = per["visits"] / per["group_visits"]
    return per[per["share"] >= min_share].reset_index()


def exclude_visits(df, visit_ids):
    """Drop every row belonging to the given visits."""
    return df[~df["visit_id"].isin(set(visit_ids))]
