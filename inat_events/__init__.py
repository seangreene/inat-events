"""Count iNaturalist observations by observation event instead of by photo.

Typical run::

    import inat_events as ie

    raw = ie.read_gbif("raw/gbif-download.zip")
    obs = ie.clean_observations(raw, state="California")
    points = ie.to_geodataframe(obs, study_area=counties)
    grid = ie.make_grid(counties)
    points = ie.assign_cells(points, grid)
    points = ie.add_visit_ids(points)
    events = ie.visit_species(points)

    squamata = events.loc[events["class"] == "Squamata", "species"].unique()
    fence = ie.cell_events(events, "Sceloporus occidentalis", reference=squamata)
    ie.to_grid(fence, grid).to_file("fence-lizard-grid.geojson")
"""

from .clean import GBIF_COLUMNS, clean_observations, read_gbif, rebuild_dates, to_geodataframe
from .events import (
    HIGH_EFFORT_MIN_SPECIES,
    LOW_EFFORT_MAX_SPECIES,
    add_visit_ids,
    cell_events,
    co_observed,
    dominant_observers,
    exclude_visits,
    filter_effort,
    species_events,
    to_grid,
    top_species_by_cell,
    visit_effort,
    visit_species,
)
from .grid import DEFAULT_CELL_SIZE, assign_cells, make_grid, read_grid
from .rasters import NLCD_TYPES, bin_counts, count_visits_by_value, sample_raster

__version__ = "0.1.0"
