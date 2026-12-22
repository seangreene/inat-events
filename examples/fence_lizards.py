"""Rerun the LA Times fence lizard analysis (April 2025) with inat_events.

Needs an all-taxa GBIF download of iNaturalist research-grade records for
California (the story used https://doi.org/10.15468/dl.ftdx7j) and a county
boundary file with a COUNTY_NAM column:

    python examples/fence_lizards.py gbif-download.zip \\
        --counties calif-counties.geojson \\
        --nlcd-dir ~/projects/geodata/nlcd/annual-land-cover/data/california \\
        --nlcd-legend ~/projects/geodata/nlcd/annual-land-cover/nlcd-legend.csv \\
        --out output/inat-events

Land cover sampling runs only if --nlcd-dir is given, and only for years that
have a raster there (files named like nlcd_lndcov_2023_c1v1_california.tif).
"""

import argparse
from pathlib import Path

import geopandas as gpd
import pandas as pd

import inat_events as ie

FOCAL = {
    "western-fence-lizard": "Sceloporus occidentalis",
    "southern-alligator-lizard": "Elgaria multicarinata",
    "common-side-blotched-lizard": "Uta stansburiana",
}
LAND_COVER_COUNTIES = ["Los Angeles", "Orange", "Ventura"]


def main(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    counties = gpd.read_file(args.counties).to_crs(4326)

    # 1. Clean
    raw = ie.read_gbif(args.gbif)
    obs = ie.clean_observations(raw, state="California", start_date="2016-01-01", max_uncertainty_m=1000)
    points = ie.to_geodataframe(obs, study_area=counties)

    # 2. Grid and visits
    grid = ie.make_grid(counties)
    points = ie.assign_cells(points, grid)
    points = ie.add_visit_ids(points)
    events = ie.visit_species(points)

    # 3. Event counts
    ie.species_events(events).to_csv(out / "events-by-species.csv", index=False)
    ie.visit_effort(events)["effort"].value_counts().to_csv(out / "visits-by-effort.csv")

    squamata = events.loc[events["class"] == "Squamata", "species"].unique()
    for slug, species in FOCAL.items():
        cells = ie.cell_events(events, species, reference=squamata)
        ie.to_grid(cells, grid).to_file(out / f"{slug}-grid.geojson", driver="GeoJSON")

    for effort in ["high", "low"]:
        ie.co_observed(events, FOCAL["western-fence-lizard"], effort=effort).head(20).to_csv(
            out / f"co-observed-with-fence-lizard-{effort}-effort.csv", index=False
        )

    # 4. Land cover under precise observations in LA, Orange and Ventura counties
    if not args.nlcd_dir:
        return
    rasters = {
        int(p.name.split("_")[2]): p
        for p in sorted(Path(args.nlcd_dir).expanduser().glob("nlcd_lndcov_*.tif"))
    }
    socal = counties[counties["COUNTY_NAM"].isin(LAND_COVER_COUNTIES)]
    sampled = ie.sample_raster(points.clip(socal), rasters, column="land_cover", max_uncertainty_m=10)
    labels = pd.read_csv(Path(args.nlcd_legend).expanduser()) if args.nlcd_legend else ie.NLCD_TYPES
    groups = {
        **{name: sampled["species"] == sp for name, sp in FOCAL.items()},
        "other-squamata": sampled["species"].isin(squamata) & ~sampled["species"].isin(FOCAL.values()),
        "all-observations": pd.Series(True, index=sampled.index),
    }
    for name, mask in groups.items():
        ie.count_visits_by_value(sampled[mask], "land_cover", labels=labels).to_csv(
            out / f"land-cover-{name}.csv", index=False
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("gbif", help="GBIF occurrence download (tab-separated, zipped or not)")
    parser.add_argument("--counties", required=True, help="California counties with a COUNTY_NAM column")
    parser.add_argument("--out", default="output/inat-events")
    parser.add_argument("--nlcd-dir", help="folder of Annual NLCD land cover clips")
    parser.add_argument("--nlcd-legend", help="CSV with Value and Legend columns")
    main(parser.parse_args())
