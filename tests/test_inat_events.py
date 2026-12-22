import warnings

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import rasterio
from rasterio.transform import from_origin

import inat_events as ie


def raw_records():
    rows = [
        # observer, species, lon, lat, y, m, d, uncertainty, class
        ("ann", "Sceloporus occidentalis", -118.01, 34.01, 2020, 5, 1, 5, "Squamata"),
        ("ann", "Sceloporus occidentalis", -118.02, 34.02, 2020, 5, 1, 5, "Squamata"),  # same visit
        ("ann", "Sceloporus occidentalis", -118.02, 34.02, 2020, 5, 1, 5, "Squamata"),  # duplicate
        ("ann", "Elgaria multicarinata", -118.03, 34.03, 2020, 5, 1, 5, "Squamata"),
        ("ann", "Quercus agrifolia", -118.03, 34.03, 2020, 5, 1, 5, "Magnoliopsida"),
        ("bob", "Quercus agrifolia", -118.04, 34.04, 2020, 5, 1, 5, "Magnoliopsida"),
        ("bob", "Sceloporus occidentalis", -118.04, 34.04, 2021, 5, 2, 5, "Squamata"),
        ("cat", "Uta stansburiana", -117.95, 34.01, 2020, 6, 1, 5, "Squamata"),  # other cell
        ("cat", "Uta stansburiana", -117.95, 34.01, 2015, 6, 1, 5, "Squamata"),  # too early
        ("cat", "Uta stansburiana", -117.95, 34.01, 2020, 6, 2, 5000, "Squamata"),  # imprecise
        (None, "Uta stansburiana", -117.95, 34.01, 2020, 6, 3, 5, "Squamata"),  # no observer
    ]
    df = pd.DataFrame(
        rows,
        columns=["recordedBy", "species", "decimalLongitude", "decimalLatitude",
                 "year", "month", "day", "coordinateUncertaintyInMeters", "class"],
    )
    df["scientificName"] = df["species"]
    df["stateProvince"] = "California"
    return df


@pytest.fixture
def pipeline():
    obs = ie.clean_observations(raw_records(), state="California")
    points = ie.to_geodataframe(obs)
    # two 0.05-degree cells side by side
    grid = ie.make_grid(
        gpd.GeoSeries(gpd.points_from_xy([-118.05, -117.9501], [34.0, 34.0499]), crs=4326),
        cell_size=0.05,
    )
    points = ie.assign_cells(points, grid)
    points = ie.add_visit_ids(points)
    events = ie.visit_species(points)
    return obs, points, grid, events


def test_cleaning(pipeline):
    obs, *_ = pipeline
    assert len(obs) == 8  # drops duplicate, pre-2016 and imprecise
    assert obs["eventDate"].min() >= pd.Timestamp("2016-01-01")


def test_visits_and_events(pipeline):
    _, points, grid, events = pipeline
    assert len(grid) == 2
    assert points["visit_id"].nunique() == 4  # ann, bob 2020, bob 2021, cat
    fence_ann = events[(events.recordedBy == "ann") & (events.species == "Sceloporus occidentalis")]
    assert len(fence_ann) == 1 and fence_ann["n_observations"].item() == 2
    assert set(events.columns) >= {"visit_id", "species", "cell_id", "class", "n_observations"}


def test_species_events(pipeline):
    *_, events = pipeline
    se = ie.species_events(events)
    row = se[se.species == "Sceloporus occidentalis"].iloc[0]
    assert row.events == 2 and row.total_visits == 4
    assert row.share_of_visits == 0.5


def test_effort_counts_species_not_observations():
    events = pd.DataFrame({
        "visit_id": ["a"] * 25 + [f"b{i}" for i in range(1)] + ["c"] * 15,
        "species": ["same"] * 25 + ["x"] + [f"s{i}" for i in range(15)],
        "n_observations": 1,
    })
    # visit a: 25 observations but one species -> low effort
    events.loc[:24, "species"] = [f"t{i}" for i in range(20)] + ["t0"] * 5
    eff = ie.visit_effort(events).set_index("visit_id")
    assert eff.loc["a", "n_species"] == 20 and eff.loc["a", "effort"] == "high"
    assert eff.loc["b0", "effort"] == "low"
    assert eff.loc["c", "effort"] == "medium"

    one_species = pd.DataFrame({"visit_id": "z", "species": "only", "n_observations": [30]})
    assert ie.visit_effort(one_species)["effort"].item() == "low"

    edge = pd.DataFrame({"visit_id": "e", "species": [f"s{i}" for i in range(10)], "n_observations": 1})
    assert ie.visit_effort(edge)["effort"].item() == "low"


def test_cell_events_divide_within_cell(pipeline):
    *_, events = pipeline
    squamata = events.loc[events["class"] == "Squamata", "species"].unique()
    cells = ie.cell_events(events, "Sceloporus occidentalis", reference=squamata).set_index("cell_id")
    west = cells.loc[cells["n"] > 0].iloc[0]
    # west cell: visits ann-2020, bob-2020, bob-2021; fence lizard on ann and bob-2021
    assert west.n == 2 and west.n_visits == 3
    assert west.n_reference == 3  # ann fence, ann alligator, bob-2021 fence
    assert west.share_of_reference == pytest.approx(2 / 3)
    assert west.n_events == 5
    east = cells.loc[cells["n"] == 0].iloc[0]
    assert east.reporting_rate == 0 and east.share_of_reference == 0

    by_year = ie.cell_events(events, "Sceloporus occidentalis", by_year=True)
    assert set(by_year["year"]) == {2020, 2021}

    gridded = ie.to_grid(cells.reset_index(), pipeline[2])
    assert isinstance(gridded, gpd.GeoDataFrame) and len(gridded) == 2


def test_top_and_co_observed(pipeline):
    *_, events = pipeline
    top = ie.top_species_by_cell(events, group={"Sceloporus occidentalis": "Fence lizard"})
    assert "Fence lizard" in set(top["group"])
    co = ie.co_observed(events, "Sceloporus occidentalis")
    assert set(co["species"]) == {"Elgaria multicarinata", "Quercus agrifolia"}
    assert co["share"].max() == 0.5


def test_dominant_observers(pipeline):
    *_, events = pipeline
    flagged = ie.dominant_observers(events, by="cell_id", min_share=0.6)
    assert list(flagged["recordedBy"]) == ["bob", "cat"]
    remaining = ie.exclude_visits(events, flagged.loc[flagged.recordedBy == "bob", "visit_ids"].item())
    assert "bob" not in set(remaining["recordedBy"])


def make_raster(path, value, crs="EPSG:4326"):
    data = np.full((20, 20), value, dtype="uint8")
    data[0, 0] = 250
    with rasterio.open(
        path, "w", driver="GTiff", height=20, width=20, count=1, dtype="uint8",
        crs=crs, transform=from_origin(-118.1, 34.1, 0.01, 0.01), nodata=250,
    ) as dst:
        dst.write(data, 1)


def test_sample_raster(tmp_path, pipeline):
    _, points, *_ = pipeline
    make_raster(tmp_path / "2020.tif", 21)
    make_raster(tmp_path / "2021.tif", 52)
    rasters = {2020: tmp_path / "2020.tif", 2021: tmp_path / "2021.tif"}
    sampled = ie.sample_raster(points, rasters, column="land_cover")
    assert set(sampled.loc[sampled.year == 2020, "land_cover"]) == {21}
    assert set(sampled.loc[sampled.year == 2021, "land_cover"]) == {52}

    with pytest.warns(UserWarning, match="no raster"):
        exact = ie.sample_raster(points, {2021: tmp_path / "2021.tif"}, column="lc")
    assert set(exact["year"]) == {2021}
    nearest = ie.sample_raster(points, {2021: tmp_path / "2021.tif"}, column="lc", match="nearest")
    assert len(nearest) == len(points)

    counts = ie.count_visits_by_value(sampled, "land_cover", labels=ie.NLCD_TYPES)
    assert counts["visits"].sum() == 4  # four visits, each on one value
    assert set(counts["label"]) == {"Developed", "Shrubland"}

    binned = ie.bin_counts(counts, bins=[0, 30, 60], column="land_cover")
    assert list(binned["visits"]) == [3, 1]
    assert binned["share"].sum() == pytest.approx(1)


def test_rebuild_dates_drops_bad():
    df = pd.DataFrame({"year": [2020, 2020, None], "month": [2, 2, 1], "day": [29, 30, 1]})
    out = ie.rebuild_dates(df)
    assert len(out) == 1 and out["eventDate"].iloc[0] == pd.Timestamp("2020-02-29")


def test_require_species():
    df = raw_records()
    df.loc[0, "species"] = None
    df.loc[0, "scientificName"] = "Sceloporus Wiegmann, 1828"
    assert "Sceloporus Wiegmann, 1828" in set(ie.clean_observations(df)["species"])
    assert len(ie.clean_observations(df, require_species=True)) == 7
