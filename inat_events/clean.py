"""Load and clean iNaturalist research-grade records from a GBIF download."""

import geopandas as gpd
import pandas as pd

# Columns the rest of the module needs. `class` is kept so a reference
# group (e.g. Squamata) can be picked out later.
GBIF_COLUMNS = [
    "gbifID",
    "occurrenceID",
    "class",
    "species",
    "scientificName",
    "stateProvince",
    "decimalLatitude",
    "decimalLongitude",
    "coordinateUncertaintyInMeters",
    "day",
    "month",
    "year",
    "recordedBy",
]


def read_gbif(path, columns=GBIF_COLUMNS, chunksize=10**6, **kwargs):
    """Read a GBIF occurrence download (tab-separated, optionally zipped).

    Reads in chunks so multi-gigabyte downloads fit in memory. Extra keyword
    arguments go to ``pandas.read_csv``.
    """
    chunks = pd.read_csv(
        path,
        sep="\t",
        usecols=columns,
        chunksize=chunksize,
        low_memory=False,
        **kwargs,
    )
    return pd.concat(chunks, ignore_index=True)


def rebuild_dates(df):
    """Rebuild ``eventDate`` as a plain date from the year, month and day columns.

    GBIF's ``eventDate`` mixes formats and time zones; the separate columns
    don't. Rows missing any of the three are dropped.
    """
    df = df.dropna(subset=["year", "month", "day"]).copy()
    df["eventDate"] = pd.to_datetime(
        dict(
            year=df["year"].astype(int),
            month=df["month"].astype(int),
            day=df["day"].astype(int),
        ),
        errors="coerce",
    )
    df = df.dropna(subset=["eventDate"])
    df["year"] = df["eventDate"].dt.year
    return df


def clean_observations(
    df,
    state=None,
    start_date="2016-01-01",
    end_date=None,
    max_uncertainty_m=1000,
    dedupe=True,
    require_species=False,
):
    """Filter raw GBIF records down to the ones the analysis uses.

    - ``state``: keep only this ``stateProvince`` (e.g. "California").
    - ``start_date``/``end_date``: inclusive date range. 2016 was the first year
      California topped 100,000 observations and the first City Nature Challenge.
    - ``max_uncertainty_m``: drop records whose location uncertainty is this or
      more (records with no uncertainty value are dropped too).
    - ``dedupe``: drop records with the same scientific name, date and
      coordinates, which are likely the same individual.

    - ``require_species``: drop records identified only to genus or higher.
      Off by default, matching the lizard notebooks, where those records get
      their ``scientificName`` (e.g. "Otospermophilus Brandt, 1844") in
      ``species`` and count as a species of their own. Turn it on when effort
      (species per visit) matters.
    """
    if "eventDate" not in df or not pd.api.types.is_datetime64_any_dtype(df["eventDate"]):
        df = rebuild_dates(df)
    else:
        df = df.copy()

    keep = df["decimalLatitude"].notna() & df["decimalLongitude"].notna()
    if state is not None:
        keep &= df["stateProvince"] == state
    if start_date is not None:
        keep &= df["eventDate"] >= pd.Timestamp(start_date)
    if end_date is not None:
        keep &= df["eventDate"] <= pd.Timestamp(end_date)
    if max_uncertainty_m is not None:
        keep &= df["coordinateUncertaintyInMeters"] < max_uncertainty_m
    if require_species:
        keep &= df["species"].notna()
    df = df[keep]

    if dedupe:
        df = df.drop_duplicates(
            subset=["scientificName", "eventDate", "decimalLatitude", "decimalLongitude"],
            keep="first",
        )

    df = df.copy()
    df["species"] = df["species"].fillna(df["scientificName"])
    return df


def to_geodataframe(df, study_area=None):
    """Turn cleaned records into points (EPSG:4326), optionally clipped to a study area."""
    gdf = gpd.GeoDataFrame(
        df.drop(columns=["decimalLatitude", "decimalLongitude"]),
        geometry=gpd.points_from_xy(df["decimalLongitude"], df["decimalLatitude"]),
        crs="EPSG:4326",
    )
    if study_area is not None:
        gdf = gdf.clip(study_area.to_crs(gdf.crs))
    return gdf
