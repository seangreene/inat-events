"""Grid cells for grouping observations into places."""

import warnings

import geopandas as gpd
import numpy as np
import shapely

# 0.0833 degrees (1/12) is about 6 miles. The lizard story used this size.
DEFAULT_CELL_SIZE = 0.0833


def make_grid(area, cell_size=DEFAULT_CELL_SIZE):
    """Make a grid of square cells covering ``area``'s bounds.

    ``area`` is any GeoDataFrame or GeoSeries; the grid is built in its CRS, so
    ``cell_size`` is in that CRS's units (degrees for EPSG:4326). Returns a
    GeoDataFrame with a ``cell_id`` column numbered from 0.
    """
    xmin, ymin, xmax, ymax = area.total_bounds
    xs = np.arange(xmin, xmax, cell_size)
    ys = np.arange(ymin, ymax, cell_size)
    cells = [shapely.box(x, y, x + cell_size, y + cell_size) for x in xs for y in ys]
    grid = gpd.GeoDataFrame(geometry=cells, crs=area.crs)
    grid["cell_id"] = np.arange(len(grid))
    return grid


def read_grid(path):
    """Read a saved grid. A grid without a ``cell_id`` gets one from its row order.

    Use this to reuse an existing grid (e.g. ``geo/calif-6-mile-grid.shp.zip``)
    so cell numbers match earlier output.
    """
    grid = gpd.read_file(path)
    if "cell_id" not in grid:
        grid["cell_id"] = np.arange(len(grid))
    return grid[["cell_id", "geometry"]]


def assign_cells(gdf, grid):
    """Add a ``cell_id`` column to point observations.

    A point exactly on a shared cell edge goes to the lower-numbered cell.
    Points outside the grid are dropped, with a warning saying how many.
    """
    points = gdf.to_crs(grid.crs) if gdf.crs != grid.crs else gdf
    joined = gpd.sjoin(points, grid[["cell_id", "geometry"]], how="left", predicate="intersects")
    joined = joined.drop(columns="index_right")
    # A point on a shared edge matches two cells; keep the lower cell_id.
    joined = joined.sort_values("cell_id", kind="stable")
    joined = joined[~joined.index.duplicated(keep="first")]
    missing = joined["cell_id"].isna()
    if missing.any():
        warnings.warn(f"Dropped {missing.sum():,} observations that fell outside the grid.")
    joined = joined[~missing].copy()
    joined["cell_id"] = joined["cell_id"].astype(int)
    joined = joined.loc[gdf.index.intersection(joined.index)]
    if joined.crs != gdf.crs:
        joined = joined.to_crs(gdf.crs)
    return joined
