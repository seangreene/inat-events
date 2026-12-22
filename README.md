# inat-events

Count iNaturalist observations by **observation event** instead of by photo.

Raw iNaturalist counts mostly measure where people go and how much they photograph. One person logging 40 lizards on a single hike shouldn't count 40 times, and a park full of photographers isn't necessarily full of wildlife. This module groups observations into *visits*, one observer in one grid cell on one date, and counts how many visits recorded each species. Dividing by all the visits in a place gives a rate that's comparable from place to place.

The approach follows Giovanni Rapacciuolo's work on California coastal biodiversity ([R code](https://github.com/giorap/calcoast.dob-analyses), specifically `get-data/code/process-iNat-observations.R`). It was first used for the Los Angeles Times story ["Our friendly neighborhood fence lizard: Why Californians love this reptile"](https://www.latimes.com/environment/story/2025-04-25/western-fence-lizard-most-observed-species-inaturalist-california) (April 25, 2025). The story's original notebooks are in the `lizards-2024` repo, in `_workspace/data/`.

## Install

```sh
pip install -e path/to/inat-events
```

Requires Python 3.9 or newer, pandas, NumPy, Shapely 2, GeoPandas and rasterio.

## Get the right data

**Download every taxon, not just the group you're writing about.** A visit only exists in the data if the observer recorded something in your download. The method works by asking what share of *all* visits in a place recorded a species. With a lizards-only or squirrels-only download, the visits where someone saw a towhee and no lizard are missing, so there's nothing to compare against. (A squirrels-only test in December 2026 found 95% of visits recorded a single species.)

Request a GBIF occurrence download with:

- **Dataset:** iNaturalist research-grade observations
- **Location:** your state or study area
- **Years:** whatever you need (the lizard story used 2016 on, the first year California topped 100,000 observations and the first City Nature Challenge)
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

**Effort** (`events.py`)
- `visit_effort()` labels each visit by how many distinct species it recorded: **high** for 20 or more, **low** for 10 or fewer, **medium** in between. These cutoffs come from Rapacciuolo et al. in *Oikos*. The idea is that an observer who logs everything they see is the most informative kind of visit: if they didn't record a fence lizard, there probably wasn't one to see.
- `filter_effort()` keeps events from visits with a given label.
- `co_observed()` ranks the species most often recorded on the same visits as a focal species, optionally by effort.

**Outliers** (`events.py`)
- `dominant_observers()` flags observers who account for at least a given share of a group's visits, such as someone who photographs the same backyard every day. There's no default threshold. Pick one, write it down, and pass the flagged visits to `exclude_visits()`.

**Rasters** (`rasters.py`)
- `sample_raster()` adds the raster value (e.g. NLCD land cover class or percent impervious surface) under each observation. By default it keeps only observations more precise than 10 m, to fit NLCD's 30 m pixels, and matches each observation to the raster for its own year. `match="previous"` or `"nearest"` handles years without a raster.
- `count_visits_by_value()` counts distinct visits per raster value.
- `bin_counts()` rolls values such as percent impervious into bins.
- `NLCD_TYPES` groups NLCD classes into broad types (developed, shrubland, forest and so on).

## Things to watch for

- **Obscured coordinates.** When an observer hides their locations, or the species is sensitive, iNaturalist puts the public point somewhere random inside a 0.2° box. Thousands of sightings from one home then fill a square on the map. These records have a large `coordinateUncertaintyInMeters` (about 28 km in central California), so the default under-1,000 m filter removes them.
- **Dominant observers.** Even after counting by visit, one dedicated person can make up most of the visits in a cell. Check `dominant_observers()` before reporting on any single cell.
- **Genus-level records.** By default, records identified only to genus keep their `scientificName` (e.g. "Otospermophilus Brandt, 1844") in `species` and count as a species of their own. That inflates species-per-visit slightly. Use `require_species=True` when effort matters.
- **GBIF and iNaturalist names differ** for some groups. For example, GBIF lists chipmunks under *Tamias* and iNaturalist uses *Neotamias*, so check before mapping common names onto GBIF data.
- **Collections.** Don't mix NLCD collections across years in one analysis.

## Tests

```sh
pip install -e ".[test]"
pytest tests
```

The tests use small made-up records and rasters.
