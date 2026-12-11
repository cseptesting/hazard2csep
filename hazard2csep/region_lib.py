import os
import geopandas as gpd
import pandas as pd
from scipy.stats import mode
from openquake.hazardlib.source.complex_fault import ComplexFaultSource
from openquake.hazardlib.source.simple_fault import SimpleFaultSource
from openquake.hazardlib.source.area import AreaSource
from openquake.hazardlib.source.point import PointSource
from openquake.hazardlib.source.multi_point import MultiPointSource
import numpy as np
import matplotlib.pyplot as plt
import shapely.geometry
import csep
import cartopy
from csep.core.regions import CartesianGrid2D
import logging
from multiprocessing import Pool
from hazard2csep.sm_lib import cleaner_range, parse_fault_source_buffer

log = logging.getLogger("hazard2csepLogger")


def fill_holes(
    coords,
    # final_region=None,
    dh=0.1,
):

    log.info(f"Filling holes in the region")
    bounds = np.array([180, 90, -180, -90])

    bounds = np.array(
        [
            *np.min([bounds[:2], coords.min(axis=0)], axis=0),
            *np.max([bounds[2:], coords.max(axis=0)], axis=0),
        ]
    )
    x = cleaner_range(np.round(bounds[0], 1) - dh, np.round(bounds[2], 1) + dh, h=dh)
    y = cleaner_range(np.round(bounds[1], 1) - dh, np.round(bounds[3], 1) + dh, h=dh)

    initial_grid = np.vstack([i.ravel() for i in np.meshgrid(x, y)]).T
    initial_cells = [
        shapely.geometry.Polygon(
            [(i[0], i[1]), (i[0] + dh, i[1]), (i[0] + dh, i[1] + dh), (i[0], i[1] + dh)]
        )
        for i in initial_grid
    ]
    initial_region = gpd.GeoSeries(initial_cells)

    # if final_region is None:
    final_cells = [
        shapely.geometry.Polygon(
            [(i[0], i[1]), (i[0] + dh, i[1]), (i[0] + dh, i[1] + dh), (i[0], i[1] + dh)]
        )
        for i in coords
    ]
    final_region = gpd.GeoSeries(final_cells)

    tag_from_holes = np.zeros(len(initial_cells))

    # Buffing the region by 1/10 of the cell size
    buff_geodf = gpd.GeoDataFrame(geometry=final_region).buffer(dh / 10.0)
    # Dissolving the buffered region
    diss_geodf = gpd.GeoDataFrame(geometry=buff_geodf).dissolve()

    # Getting any hole in the region

    inner_polygons = []
    for elem in diss_geodf.geometry:

        int_rings = []
        if isinstance(elem, shapely.geometry.MultiPolygon):
            for poly in elem.geoms:
                int_rings.append(poly.interiors)
        else:
            int_rings.append(elem.interiors)

        for ring in int_rings:
            if ring:
                for j in ring:
                    xy = np.array(j.coords.xy).T
                    poly = shapely.geometry.Polygon(xy)
                    inner_polygons.append(poly)

    for poly in inner_polygons:
        tag_from_holes = np.logical_or(tag_from_holes, initial_region.intersects(poly))

    if tag_from_holes.any():
        hole_region = initial_region[tag_from_holes]
        hole_coords = np.array([i.exterior.coords[0] for i in hole_region.geometry])
        coords = np.unique(np.vstack((coords, hole_coords)), axis=0)
        coords = coords[np.lexsort((coords[:, 0], coords[:, 1]))]

    return coords


def make_region(
    sources,
    dh=0.1,
    fault_buffer=0,
    fill=False,
    shapefile: str = False,
    max_depth=np.inf,
    point_cell=0,
):
    """Creates a CSEP region with the cells that receive rate from a source model.

    The cells are found from the same geometries used to project the rates (see
    ``forecast_lib.return_rates``), so sources below ``max_depth`` add no cells.

    Args:
        sources (list): OpenQuake sources.
        dh (float): Cell size (degrees).
        fault_buffer (float, str): Buffer (degrees) around simple faults, or shapefile with
            fault buffer polygons.
        fill (bool): Fill holes in the region.
        shapefile (str): If given, writes the region cells to this shapefile.
        max_depth (float): Depth cut-off (km).
        point_cell (float): Side (degrees) of the cell point sources are spread over.

    Returns:
        tuple: Cell origins and the ``CartesianGrid2D``.
    """
    from hazard2csep import forecast_lib as fl

    log.info("Computing region")
    sf_srcs = [src for src in sources if isinstance(src, SimpleFaultSource)]
    if isinstance(fault_buffer, str):
        sf_srcs = parse_fault_source_buffer(sf_srcs, buffer_shp=fault_buffer)
    funcs = (
        (sf_srcs, fl.get_rate_simple_fault),
        ([s for s in sources if isinstance(s, ComplexFaultSource)], fl.get_rate_complex_fault),
        ([s for s in sources if isinstance(s, AreaSource)], fl.get_rate_area_source),
        ([s for s in sources if isinstance(s, PointSource)], fl.get_rate_point_source),
        ([s for s in sources if isinstance(s, MultiPointSource)], fl.get_rate_mpoint_source),
    )
    geoms = []
    for srcs, func in funcs:
        if srcs:
            geoms.extend(func(srcs, max_depth=max_depth, buffer=fault_buffer)[0])
    points = np.array([(g.x, g.y) for g in geoms if isinstance(g, shapely.geometry.Point)])
    if point_cell and points.size:
        geoms = [g for g in geoms if not isinstance(g, shapely.geometry.Point)] + [
            shapely.geometry.box(*(p - point_cell / 2), *(p + point_cell / 2)) for p in points
        ]
        points = np.zeros((0, 2))
    polygons = [g for g in geoms if not isinstance(g, shapely.geometry.Point)]
    if not geoms:
        raise ValueError("No source geometries above max_depth to build a region from")

    bounds = np.array(gpd.GeoSeries(geoms).total_bounds)
    log.info("Geographic bounds [lon_min, lat_min, lon_max, lat_max]:")
    log.info(f"\t> {bounds}")

    # Create CSEP Grid from the Source Model's bounds and grid size
    x = cleaner_range(np.round(bounds[0], 1) - dh, np.round(bounds[2], 1) + dh, h=dh)
    y = cleaner_range(np.round(bounds[1], 1) - dh, np.round(bounds[3], 1) + dh, h=dh)
    grid = np.vstack([i.ravel() for i in np.meshgrid(x, y)]).T
    initial_region = gpd.GeoSeries([shapely.geometry.box(*i, *(i + dh)) for i in grid])
    tag_cells = np.zeros(len(grid), dtype=bool)

    # Cells sharing area (or length, for vertical faults) with the source geometries
    if polygons:
        log.info(f"Intersecting region polygons with CSEP region")
    for poly in polygons:
        hit = initial_region.intersects(poly) & ~initial_region.touches(poly)
        tag_cells |= hit.to_numpy()

    # Cells containing point sources (left/lower edges inclusive, as pyCSEP)
    if points.size > 0:
        log.info(f"Intersecting region points with CSEP region")
        ix = np.floor((points[:, 0] - x[0]) / dh + 1e-6).astype(int)
        iy = np.floor((points[:, 1] - y[0]) / dh + 1e-6).astype(int)
        tag_cells[iy * len(x) + ix] = True

    # Crops CSEP grid to those cells that were touched by sources
    coords = grid[tag_cells] if tag_cells.any() else grid

    # Fill holes in the region
    if fill:
        coords = fill_holes(coords, dh)

    csep_region = CartesianGrid2D.from_origins(coords, dh=dh)

    if shapefile:
        log.info(f"Writing region to {shapefile}")
        final_polygons = [
            shapely.geometry.Polygon(
                [(i[0], i[1]), (i[0] + dh, i[1]), (i[0] + dh, i[1] + dh), (i[0], i[1] + dh)]
            )
            for i in coords
        ]
        final_shp = gpd.GeoDataFrame(geometry=final_polygons)
        final_shp.to_file(shapefile, driver="ESRI Shapefile")

    return coords, csep_region


def intersect_region(region1, *args, **kwargs):
    """
    Intersects multiple regions to get the common cells between them.

    :param region1: (str, CartesianGrid2D) path to region file or
     CartesianGrid2D object
    :param args: (list, str, CartesianGrid2D) paths to region files or
     CartesianGrid2D objects
    """
    regions = args
    other_ = []

    if isinstance(region1, str):
        origins = np.loadtxt(region1)
        dh1 = mode(np.diff(np.unique(origins[:, 0]))).mode
        dh2 = mode(np.diff(np.unique(origins[:, 1]))).mode
        dh = np.nanmin([dh1, dh2])

        region1 = CartesianGrid2D.from_origins(origins, dh=dh)

    for reg in regions:
        if isinstance(reg, str):
            origins = np.loadtxt(reg)
            dh1 = mode(np.diff(np.unique(origins[:, 0]))).mode
            dh2 = mode(np.diff(np.unique(origins[:, 1]))).mode
            dh = np.nanmin([dh1, dh2])
            reg = CartesianGrid2D.from_origins(origins, dh=dh)
        other_.append(reg)

    reg1_poly = [
        shapely.geometry.Polygon(
            [i.points[0], i.points[3], i.points[2], i.points[1], i.points[0]]
        )
        for i in region1.polygons
    ]
    reg1_gdf = gpd.GeoSeries(reg1_poly)
    tag_cells = np.ones(len(reg1_poly))
    for i, reg2 in enumerate(other_):

        reg2_points = [shapely.geometry.Point(i) for i in reg2.midpoints()]
        points = gpd.GeoDataFrame(geometry=gpd.GeoSeries(reg2_points))
        points_in_reg = gpd.tools.sjoin(
            points, gpd.GeoDataFrame(geometry=reg1_gdf), predicate="within", how="left"
        )

        idxs = np.unique(points_in_reg.index_right.to_numpy())
        idxs = idxs[~np.isnan(idxs)].astype(int)

        tag_from_points = np.zeros(len(reg1_poly))
        tag_from_points[idxs] = 1
        tag_cells = np.logical_and(tag_cells, tag_from_points)

    origins = region1.origins()[tag_cells]
    dh1 = mode(np.diff(np.unique(origins[:, 0]))).mode
    dh2 = mode(np.diff(np.unique(origins[:, 1]))).mode
    dh = np.nanmin([dh1, dh2])
    csep_region = CartesianGrid2D.from_origins(origins, dh=dh)

    shapefile = kwargs.get("shapefile", None)
    if shapefile:
        log.info(f"Writing region to {shapefile}")
        final_polygons = [
            shapely.geometry.Polygon(
                [(i[0], i[1]), (i[0] + dh, i[1]), (i[0] + dh, i[1] + dh), (i[0], i[1] + dh)]
            )
            for i in origins
        ]
        final_shp = gpd.GeoDataFrame(geometry=final_polygons)
        final_shp.to_file(shapefile, driver="ESRI Shapefile")

    return origins, csep_region


def plot_region(grid, fname):

    fig = plt.figure()
    ax = fig.add_subplot(111, projection=cartopy.crs.PlateCarree())
    coords = np.unique(grid[:, 0])
    if coords.size > 1:
        dh = np.diff(np.sort(coords)).max()
    else:
        dh = np.diff(np.sort(np.unique(grid[:, 1]))).max()

    extent = [
        grid[:, 0].min() - dh,
        grid[:, 0].max() + dh,
        grid[:, 1].min() - dh,
        grid[:, 1].max() + dh,
    ]
    ax = csep.utils.plots.plot_basemap(ax=ax, extent=extent, basemap="ESRI_terrain")
    ax.plot(*grid.T, ".", color="red")
    ax.gridlines(draw_labels=True)
    if fname:
        fig.savefig(fname)
    else:
        plt.show()
