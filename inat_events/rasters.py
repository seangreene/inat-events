"""Sample rasters (e.g. Annual NLCD) under observations and count visits by value."""

import warnings

import numpy as np
import pandas as pd
import rasterio

# NLCD land cover classes rolled into broader types, as in the lizard story.
NLCD_TYPES = {
    11: "Open water",
    12: "Perennial ice/snow",
    21: "Developed", 22: "Developed", 23: "Developed", 24: "Developed",
    31: "Barren",
    41: "Forest", 42: "Forest", 43: "Forest",
    51: "Shrubland", 52: "Shrubland",
    71: "Herbaceous", 72: "Herbaceous", 73: "Herbaceous", 74: "Herbaceous",
    81: "Planted/cultivated", 82: "Planted/cultivated",
    90: "Wetlands", 95: "Wetlands",
}


def _pick_year(year, available, match):
    if year in available:
        return year
    if match == "exact":
        return None
    earlier = [y for y in available if y < year]
    if match == "previous":
        return max(earlier) if earlier else None
    if match == "nearest":
        # Ties go to the earlier raster.
        return min(available, key=lambda y: (abs(y - year), y))
    raise ValueError(f"match must be 'exact', 'previous' or 'nearest', not {match!r}")


def sample_raster(
    gdf,
    rasters,
    column="value",
    year_col="year",
    max_uncertainty_m=10,
    match="exact",
):
    """Add the raster value under each observation.

    - ``rasters``: a dict of ``{year: path}``, or one path to use for every year.
    - ``max_uncertainty_m``: keep only observations more precise than this. The
      default, 10 m, fits NLCD's 30 m pixels. ``None`` keeps everything.
    - ``match``: how to pair an observation year with a raster year when there's
      no raster for that year: ``"exact"`` (drop it), ``"previous"`` (latest
      earlier raster) or ``"nearest"``.

    Points are reprojected to each raster's CRS. Points off the raster or on
    no-data pixels are dropped. Adds ``column`` and ``raster_year``; returns
    the points in their original CRS.
    """
    if max_uncertainty_m is not None:
        gdf = gdf[gdf["coordinateUncertaintyInMeters"] < max_uncertainty_m]
    if not isinstance(rasters, dict):
        rasters = {None: rasters}
        gdf = gdf.assign(raster_year=pd.NA)
    else:
        available = sorted(rasters)
        lookup = {y: _pick_year(y, available, match) for y in gdf[year_col].unique()}
        gdf = gdf.assign(raster_year=gdf[year_col].map(lookup))
        unmatched = gdf["raster_year"].isna()
        if unmatched.any():
            years = sorted(int(y) for y in gdf.loc[unmatched, year_col].unique())
            warnings.warn(f"Dropped {unmatched.sum():,} observations with no raster for years {years}.")
            gdf = gdf[~unmatched]

    parts = []
    for raster_year, path in rasters.items():
        part = gdf if raster_year is None else gdf[gdf["raster_year"] == raster_year]
        if part.empty:
            continue
        with rasterio.open(path) as src:
            projected = part.geometry.to_crs(src.crs)
            coords = list(zip(projected.x, projected.y))
            values = np.ma.concatenate([v for v in src.sample(coords, masked=True)])
        part = part.copy()
        part[column] = values.filled(np.nan) if np.ma.is_masked(values) else np.asarray(values, dtype=float)
        parts.append(part)

    if not parts:
        return gdf.iloc[0:0].assign(**{column: []})
    out = pd.concat(parts)
    missing = out[column].isna()
    if missing.any():
        warnings.warn(f"Dropped {missing.sum():,} observations off the raster or on no-data pixels.")
    out = out[~missing].copy()
    out[column] = out[column].astype(int)
    return out


def count_visits_by_value(df, column="value", labels=None):
    """Count distinct visits per raster value, and each value's share.

    A visit whose observations land on two different values counts once for
    each. ``labels`` is an optional dict (e.g. ``NLCD_TYPES``) or a DataFrame
    with ``Value`` and ``Legend`` columns, like geodata's ``nlcd-legend.csv``.
    """
    counts = (
        df.drop_duplicates(["visit_id", column])
        .groupby(column)
        .size()
        .rename("visits")
        .reset_index()
        .sort_values(column, ignore_index=True)
    )
    counts["share"] = counts["visits"] / counts["visits"].sum()
    if isinstance(labels, pd.DataFrame):
        labels = labels.dropna(subset=["Legend"]).set_index("Value")["Legend"].to_dict()
    if labels is not None:
        counts["label"] = counts[column].map(labels)
    return counts


def bin_counts(counts, bins, column="value", labels=None):
    """Roll value counts (e.g. percent impervious, 0–100) into bins.

    ``bins`` and ``labels`` go to ``pandas.cut`` (right-inclusive), so
    ``bins=range(0, 101, 10)`` gives (0, 10], (10, 20] … and leaves out 0.
    Shares are recalculated over the binned values.
    """
    binned = counts.assign(bin=pd.cut(counts[column], bins=bins, labels=labels))
    binned = binned.dropna(subset=["bin"]).groupby("bin", observed=False)["visits"].sum().reset_index()
    binned["share"] = binned["visits"] / binned["visits"].sum()
    return binned
