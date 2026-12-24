# inat-events

Count iNaturalist observations by **observation event** instead of by photo.

Raw iNaturalist observations mostly reflect where people are and what they're interested in. One person logging 40 lizards on a single hike shouldn't necessarily count 40 times. This module is one way to adjust for this bias. It groups observations into "visits" — one observer in one area (grid cell) on one date — and counts how many visits recorded a species. This allows us to turn raw counts into a rate by dividing the number of visits that recorded, say, a western fence lizard, by the total number of visits in that place. For example, one could compare a grid cell covering busy Griffith Park with another over a residential neighborhood. Say 400 out of 2,000 visits to Griffith Park recorded a fence lizard, compared with 25 out of 50 visits to the neighborhood. While Griffith has more records, the neighborhood's rate is higher — 50% to 20% — suggesting the reptiles may be more common in the neighborhood. This rate still includes some observer bias, but it does put the two places on the same scale.

The approach is based on Giovanni Rapacciuolo's work on California coastal biodiversity ([R code](https://github.com/giorap/calcoast.dob-analyses), specifically `get-data/code/process-iNat-observations.R`), and Rapacciuolo, Young and Johnson, ["Deriving indicators of biodiversity change from unstructured community-contributed data," Oikos (2021)](https://doi.org/10.1111/oik.08215). It was first used for the Los Angeles Times story ["Our friendly neighborhood fence lizard: Why Californians love this reptile"](https://www.latimes.com/environment/story/2025-04-25/western-fence-lizard-most-observed-species-inaturalist-california) (April 25, 2025).

## Install

```sh
pip install -e path/to/inat-events
```

Requires Python 3.9 or newer, pandas, NumPy, Shapely 2, GeoPandas and rasterio.

## Get the right data

**Download every taxon or a broad set of them.** The code builds "visits" from all the observations in your dataset — forming the denominator for your target species — so it must include visits by people who *could have* recorded your species but did not. If you only download lizard observations, every visit will have recorded a lizard, so you can't adjust for observer effort or a place's popularity among iNaturalist users.

Request a GBIF occurrence download with:

- **Dataset:** iNaturalist research-grade observations
- **Location:** your state or study area
- **Years:** whatever you need (the lizard story used 2016 on, the first year California topped 100,000 iNaturalist observations and the first [City Nature Challenge](https://www.citynaturechallenge.org/))
- **Format:** simple (tab-separated)

Cite the download's DOI.

## Quick start

```python
import geopandas as gpd
import inat_events as ie

counties = gpd.read_file("calif-counties.geojson").to_crs(4326)

# 1. Clean
raw = ie.read_gbif("gbif-download.zip")
obs = ie.clean_observations(raw, state="California", start_date="2016-01-01")
points = ie.to_geodataframe(obs, study_area=counties)

# 2. Grid and visits
grid = ie.make_grid(counties)               # 0.0833° cells, about 6 miles
points = ie.assign_cells(points, grid)
points = ie.add_visit_ids(points)
events = ie.visit_species(points)           # one row per visit and species

# 3. Count
ie.species_events(events)                   # visits recording each species, statewide
squamata = events.loc[events["class"] == "Squamata", "species"].unique()
cells = ie.cell_events(events, "Sceloporus occidentalis", reference=squamata)
ie.to_grid(cells, grid).to_file("fence-lizard-grid.geojson")
```

`examples/fence_lizards.py` reruns the whole lizard analysis, including land cover.

## What's in it

**Cleaning** (`clean.py`)
- `read_gbif()` reads a GBIF download in chunks.
- `clean_observations()` rebuilds dates from the year, month and day columns, filters by state, date range and location uncertainty (under 1,000 m by default), and drops records with the same species, date and coordinates, which are likely the same individual. `require_species=True` drops records identified only to genus or higher.
- `to_geodataframe()` makes points and optionally clips them to a study area.

**Grid** (`grid.py`)
- `make_grid()` covers the study area with square cells.
- `read_grid()` reuses a saved grid, so cell numbers match earlier work.
- `assign_cells()` puts each observation in a cell.

**Visits and events** (`events.py`)
- `add_visit_ids()`: a visit is a cell, an observer and a date.
- `visit_species()` collapses observations to one row per visit and species. Everything else counts from this table.
- `species_events()`: how many visits recorded each species, and its share of all visits.
- `cell_events()`: a species' visits per cell, divided by that cell's totals. It returns `reporting_rate` (share of the cell's visits that recorded the species), `share_of_events` (share of all species recorded on those visits) and, if you pass a reference group, `share_of_reference`. Use `by_year=True` to calculate within each cell and year.
- `top_species_by_cell()`: the most recorded species, or species group, in each cell.
- `to_grid()` joins a per-cell table to the grid for mapping.
- `co_observed()` ranks the species most often recorded on the same visits as a focal species.

**Outliers** (`events.py`)
- `dominant_observers()` flags observers who account for at least a given share of a group's visits, such as someone who photographs the same backyard every day. There's no default threshold. Pick one and pass the flagged visits to `exclude_visits()`.

**Rasters** (`rasters.py`)
- `sample_raster()` adds the raster value (e.g. NLCD land cover class or percent impervious surface) under each observation. By default it keeps only observations more precise than 10 meters, to fit NLCD's 30-meter pixels, and matches each observation to the raster for its own year. `match="previous"` or `"nearest"` handles years without a raster.
- `count_visits_by_value()` counts distinct visits per raster value.
- `bin_counts()` rolls values such as percent impervious into bins.
- `NLCD_TYPES` groups NLCD classes into broad types (developed, shrubland, forest and so on).

## Things to watch for

- **Obscured coordinates.** When an observer hides their locations, or the species is sensitive, iNaturalist puts the public point somewhere random inside a 0.2° box. That means thousands of sightings from one home could fill a square on the map. These records would have a large `coordinateUncertaintyInMeters`. The default under-1,000-meter filter removes them.
- **Dominant observers.** Even after counting by visit, one dedicated person can make up most of the visits in a cell. Check `dominant_observers()` before reporting on any single cell.
- **Genus-level records.** By default, records identified only to genus keep their `scientificName` (e.g. "Otospermophilus Brandt, 1844") in `species` and show up as a species of their own in counts. Use `require_species=True` to drop them.
- **GBIF and iNaturalist names differ** for some groups. For example, GBIF lists chipmunks under *Tamias* and iNaturalist uses *Neotamias*, so check before mapping common names onto GBIF data.
- **Collections.** Don't mix NLCD collections across years in one analysis.

## Tests

```sh
pip install -e ".[test]"
pytest tests
```

The tests use small made-up records and rasters.
