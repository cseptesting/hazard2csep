import csep.models
import pyproj
import shapely
from csep.core.regions import CartesianGrid2D
from csep.core.forecasts import GriddedForecast
from openquake.hazardlib.source.complex_fault import ComplexFaultSource
from openquake.hazardlib.source.simple_fault import SimpleFaultSource
from openquake.hazardlib.source.area import AreaSource
from openquake.hazardlib.source.point import PointSource
from openquake.hazardlib.source.multi_point import MultiPointSource
from openquake.hazardlib.geo.surface import ComplexFaultSurface, SimpleFaultSurface
from openquake.hazardlib.geo.mesh import RectangularMesh

import numpy as np
from hazard2csep import region_lib
from shapely.geometry import Polygon, Point, LineString
import geopandas as gpd
from hazard2csep import sm_lib
import pandas

import logging

log = logging.getLogger("hazard2csepLogger")


def get_rate_simple_fault(sources, max_depth=200, buffer=0, *args, **kwargs):
    """
    Get the rates and polygons from simple fault sources.
    :param sources: list of SimpleFaultSources
    :param buffer_shp: pending
    :return:
    """
    polygons = []
    rates = []
    bin_width = []
    for src in sources:

        # If fault is entirely below max depth, skip
        if src.upper_seismogenic_depth >= max_depth:
            continue

        # Approximation to get the fault spacing from trace resolution
        mesh_spacing = (
            np.min(np.sum(np.diff(src.fault_trace.coo[:, :2], axis=0) ** 2, axis=1) ** 0.5)
            * 110.0
        )

        surf = SimpleFaultSurface.from_fault_data(
            src.fault_trace,
            src.upper_seismogenic_depth,
            src.lower_seismogenic_depth,
            src.dip,
            # minimum resolution of ~ dh/2
            max(mesh_spacing, 5),
        )
        area_factor = 1

        if src.lower_seismogenic_depth >= max_depth:
            area_0 = surf.get_area()
            surf = SimpleFaultSurface.from_fault_data(
                src.fault_trace,
                src.upper_seismogenic_depth,
                # cut by max depth if fault extends
                max_depth,
                src.dip,
                max(mesh_spacing, 5),
            )
            area_factor = surf.get_area() / area_0

        rate = [(i, j * area_factor) for (i, j) in src.get_annual_occurrence_rates()]

        rates.append(rate)

        if hasattr(src, "buffer_polygon"):
            polygons.append(src.buffer_polygon)
        else:
            poly = Polygon([(i, j) for i, j in zip(*surf.get_surface_boundaries())])
            # vertical faults project onto their trace
            if not poly.is_valid or poly.area < 1e-8:
                poly = LineString(src.fault_trace.coo[:, :2])
            polygons.append(poly)
        bin_width.append(getattr(src.mfd, "bin_width", None))
    if isinstance(buffer, (int, float)) and buffer != 0:
        polygons = [i.buffer(buffer) for i in polygons]

    return polygons, rates, bin_width


def get_rate_complex_fault(sources, max_depth=200, *args, **kwargs):

    polygons = []
    rates = []
    bin_width = []
    for src in sources:

        # Select automating spacing according to fault edges resolution
        # rupt_spacing = np.hstack([
        #     np.sum(np.diff(i.coo[:, :2],axis=0)**2, axis=1)**0.5 * 110.
        #     for i in src.edges]).min()
        rupt_spacing = 2.0

        surf_0 = ComplexFaultSurface.from_fault_data(
            src.edges,
            # minimum resolution of ~ dh/2
            max(rupt_spacing, 2),
        )

        depths = np.array([i[0] for i in surf_0.mesh.depths])

        depth_idx = np.flatnonzero(depths <= max_depth)
        if depth_idx.size == 0:
            continue
        if depth_idx.size == 1:
            log.warning(
                f"Complex fault {src.source_id} has a single mesh row above {max_depth} km."
                f" Skipping it"
            )
            continue
        rec_mesh = RectangularMesh(
            surf_0.mesh.lons[depth_idx],
            surf_0.mesh.lats[depth_idx],
            surf_0.mesh.depths[depth_idx],
        )
        surf = ComplexFaultSurface(rec_mesh)
        area_factor = surf.get_area() / surf_0.get_area()
        rates.append([(i, j * area_factor) for (i, j) in src.get_annual_occurrence_rates()])
        polygons.append(
            shapely.geometry.Polygon([(i, j) for i, j in zip(*surf.get_surface_boundaries())])
        )
        bin_width.append(getattr(src.mfd, "bin_width", None))
    return polygons, rates, bin_width


def depth_fraction(src, max_depth):
    """Fraction of a point-type source's rate with hypocentres above ``max_depth``.

    OpenQuake places the hypocentres of point, multi-point and area source ruptures at the
    depths of their ``hypocenter_distribution``, so the fraction is the probability mass at
    or above ``max_depth``. Without a hypocentral distribution, rates are taken as uniform
    between the upper and lower seismogenic depths.

    Args:
        src: OpenQuake point-type source.
        max_depth (float): Depth cut-off (km).

    Returns:
        float: Fraction in [0, 1].
    """
    hdd = getattr(src, "hypocenter_distribution", None)
    if hdd is not None:
        return float(sum(p for p, d in hdd.data if d <= max_depth))
    top, bot = src.upper_seismogenic_depth, src.lower_seismogenic_depth
    if top >= max_depth:
        return 0.0
    if bot <= max_depth or bot <= top:
        return 1.0
    return (max_depth - top) / (bot - top)


def get_rate_area_source(sources, max_depth=200, *args, **kwargs):
    polygons = []
    rates = []
    bin_width = []
    for src in sources:
        factor = depth_fraction(src, max_depth)
        if factor == 0:
            continue
        poly = Polygon([(i, j) for i, j in zip(src.polygon.lons, src.polygon.lats)])
        rates.append([(i, j * factor) for (i, j) in src.get_annual_occurrence_rates()])
        polygons.append(poly)
        bin_width.append(getattr(src.mfd, "bin_width", None))
    return polygons, rates, bin_width


def get_rate_point_source(sources, max_depth=200, *args, **kwargs):

    points = []
    rates = []
    bin_width = []
    for src in sources:
        factor = depth_fraction(src, max_depth)
        if factor == 0:
            continue
        points.append(Point(src.location.longitude, src.location.latitude))
        rates.append([(i, j * factor) for (i, j) in src.get_annual_occurrence_rates()])
        bin_width.append(getattr(src.mfd, "bin_width", None))
    return points, rates, bin_width


def get_rate_mpoint_source(sources, max_depth=200, *args, **kwargs):

    points = []
    rates = []
    bin_width = []
    for src in sources:
        for pt in src:
            factor = depth_fraction(pt, max_depth)
            if factor == 0:
                continue
            points.append(Point(pt.location.longitude, pt.location.latitude))
            rates.append([(i, j * factor) for (i, j) in pt.get_annual_occurrence_rates()])
            bin_width.append(getattr(pt.mfd, "bin_width", None))
    return points, rates, bin_width


def get_rate_ruptures(sources, max_depth=200, *args, **kwargs):
    """Rates of any parametric source, from the hypocentres of its ruptures.

    Used for the source types without a dedicated projection (e.g., characteristic, kite or
    multi-fault sources). Each rupture is a point at its hypocentre, with its magnitude and
    annual rate.

    Args:
        sources (list): OpenQuake sources.
        max_depth (float): Depth cut-off (km) for the hypocentres.

    Returns:
        tuple: Points, ``[(mag, rate)]`` per point, and bin widths (None).
    """
    points = []
    rates = []
    for src in sources:
        for rup in src.iter_ruptures():
            rate = getattr(rup, "occurrence_rate", np.nan)
            if not np.isfinite(rate):
                raise NotImplementedError(
                    f"Source {src.source_id} ({src.__class__.__name__}) has ruptures without"
                    f" an occurrence rate and cannot be projected"
                )
            hc = rup.hypocenter
            if hc.depth > max_depth:
                continue
            points.append(Point(hc.longitude, hc.latitude))
            rates.append([(rup.mag, rate)])
    return points, rates, [None] * len(points)


SOURCE_FUNCS = {
    SimpleFaultSource: get_rate_simple_fault,
    ComplexFaultSource: get_rate_complex_fault,
    AreaSource: get_rate_area_source,
    PointSource: get_rate_point_source,
    MultiPointSource: get_rate_mpoint_source,
}


def group_sources(sources):
    """Groups sources by type, each with the function that gets their rates.

    Types without a dedicated function are projected from their ruptures. Non-parametric
    sources (rupture probabilities instead of rates) raise an error.

    Args:
        sources (list): OpenQuake sources.

    Returns:
        list: ``(type name, sources, function)`` tuples.
    """
    groups = [
        (k.__name__, [s for s in sources if isinstance(s, k)], f)
        for k, f in SOURCE_FUNCS.items()
    ]
    other = {}
    for s in sources:
        if not isinstance(s, tuple(SOURCE_FUNCS)):
            other.setdefault(s.__class__.__name__, []).append(s)
    for name, srcs in other.items():
        if "NonParametric" in name or not hasattr(srcs[0], "iter_ruptures"):
            raise NotImplementedError(
                f"{len(srcs)} sources of type {name} cannot be projected"
                f" (e.g., {getattr(srcs[0], 'source_id', srcs[0])})"
            )
        log.warning(f"{len(srcs)} {name} sources are projected from their rupture hypocentres")
        groups.append((name, srcs, get_rate_ruptures))
    return [g for g in groups if g[1]]


def intersect_geom2grid(geometries, csep_grid, equal_area=True):
    """Maps geometries to grid cells, with the share of each geometry in each cell.

    Polygons are shared by area, lines by length (e.g., vertical faults) and points go
    entirely to the cell containing them.

    Args:
        geometries (list): shapely Polygons, LineStrings or Points.
        csep_grid (geopandas.GeoDataFrame): Grid cells.
        equal_area (bool): Measure areas and lengths in a Lambert azimuthal equal-area
            projection centred on each geometry, instead of in degrees.

    Returns:
        list: ``[indices, fractions]`` per geometry.
    """
    out = []
    pts = [i for i, g in enumerate(geometries) if isinstance(g, Point)]
    if pts:
        gdf = gpd.GeoDataFrame(geometry=[geometries[i] for i in pts])
        joined = gpd.tools.sjoin(gdf, csep_grid, predicate="intersects", how="left")
        # a point on a cell edge goes to the cell it bounds from the lower/left (as pyCSEP)
        bnd = csep_grid.bounds.reindex(joined.index_right)
        joined["x0"] = bnd.minx.to_numpy()
        joined["y0"] = bnd.miny.to_numpy()
        joined = joined.sort_values(["x0", "y0"], ascending=False, na_position="last")
        joined = joined[~joined.index.duplicated(keep="first")].sort_index()
        pt_map = dict(zip(pts, joined.index_right.to_numpy()))

    for n, geom in enumerate(geometries):
        if isinstance(geom, Point):
            i = pt_map[n]
            if np.isnan(i):
                out.append([np.array([], dtype=int), np.array([])])
            else:
                out.append([np.array(int(i)), 1])
        elif isinstance(geom, (Polygon, LineString)) or hasattr(geom, "geoms"):
            idxs = np.flatnonzero(csep_grid.intersects(geom))
            parts = [geom] + [csep_grid.geometry.iloc[i].intersection(geom) for i in idxs]
            if equal_area:
                c = geom.centroid
                tr = pyproj.Transformer.from_crs(
                    "EPSG:4326",
                    f"+proj=laea +lat_0={c.y} +lon_0={c.x} +units=km",
                    always_xy=True,
                )
                xy = lambda a: np.column_stack(tr.transform(a[:, 0], a[:, 1]))  # noqa: E731
                parts = [shapely.transform(shapely.segmentize(g, 0.01), xy) for g in parts]
            meas = np.array([g.area if geom.area > 0 else g.length for g in parts])
            out.append([idxs, meas[1:, None] / meas[0]])
        else:
            raise TypeError(f"Invalid geometry type {type(geom)}")
    return out


def points2grid(points, size, origins, dh):
    """
    Spread point sources over grid cells by the area overlap of a square cell
    of side `size` centred on each point.

    Parameters
    ----------
    points : list of shapely.geometry.Point
    size : float
        Side of the native source cell (degrees).
    origins : numpy.ndarray
        Lower-left corners of the grid cells, shape (N, 2).
    dh : float
        Grid spacing (degrees).

    Returns
    -------
    list of [numpy.ndarray, numpy.ndarray]
        Cell indices and fractions per point (fractions sum to the share of the
        native cell inside the grid).
    """
    key = {(int(i), int(j)): n for n, (i, j) in enumerate(np.rint(origins / dh).astype(int))}
    out = []
    for p in points:
        x0, x1 = p.x - size / 2, p.x + size / 2
        y0, y1 = p.y - size / 2, p.y + size / 2
        ix = range(int(np.floor(x0 / dh + 1e-9)), int(np.ceil(x1 / dh - 1e-9)))
        iy = range(int(np.floor(y0 / dh + 1e-9)), int(np.ceil(y1 / dh - 1e-9)))
        idx, frac = [], []
        for i in ix:
            fx = max(0.0, min(x1, (i + 1) * dh) - max(x0, i * dh))
            for j in iy:
                fy = max(0.0, min(y1, (j + 1) * dh) - max(y0, j * dh))
                n = key.get((i, j))
                if n is not None and fx * fy > 0:
                    idx.append(n)
                    frac.append(fx * fy / size**2)
        out.append([np.array(idx, dtype=int), np.array(frac)[:, None]])
    return out


def project_mfd(rates, magnitudes, bin_width=None, method="center", right_continuous=True):
    """Rebins rates from source bin centers onto target bins given by their left edges.

    Args:
        rates (array-like): ``(center, rate)`` pairs, as from
            ``get_annual_occurrence_rates``.
        magnitudes (array-like): Uniformly spaced left edges of the target bins.
        bin_width (float): Width of the source bins. If None, inferred from the centers.
        method (str): ``"center"`` assigns each source bin to the target bin containing
            its center, which is the magnitude OpenQuake gives to its ruptures.
            ``"overlap"`` shares it among the target bins it overlaps, assuming a uniform
            rate within the bin.
        right_continuous (bool): If True, the rate above the last target bin is added to
            it, as pyCSEP bins catalogs with an open last magnitude bin.

    Returns:
        numpy.ndarray: Rates per target bin.
    """
    rates = np.asarray(rates, dtype=float).reshape(-1, 2)
    centers, values = rates[:, 0], rates[:, 1]
    mags = np.asarray(magnitudes, dtype=float)
    if mags.ndim != 1 or mags.size < 1:
        raise ValueError("magnitudes must be a 1-D array of left edges.")
    if mags.size > 1:
        dt = np.diff(mags)
        if not np.allclose(dt, dt.mean(), atol=1e-9):
            raise ValueError("Target left edges must be uniformly spaced.")
        dt = dt.mean()
    else:
        dt = np.inf
    tl, tr = mags, mags + dt
    tol = 1e-9
    out = np.zeros(mags.size)

    if method == "center":
        idx = np.searchsorted(tl, centers + tol, side="right") - 1
        ok = idx >= 0
        if not right_continuous:
            ok &= centers < tr[-1] - tol
        np.add.at(out, np.minimum(idx[ok], mags.size - 1), values[ok])
        return out

    if method == "overlap":
        if bin_width is None:
            if centers.size < 2:
                raise ValueError("bin_width is needed for a single-bin MFD.")
            bw = np.diff(centers)
            if not np.allclose(bw, bw.mean(), atol=1e-9):
                raise ValueError("Source centers must be uniformly spaced.")
            bin_width = bw.mean()
        sl, sr = centers - bin_width / 2.0, centers + bin_width / 2.0
        for lo, hi, v in zip(sl, sr, values):
            ovl = np.clip(np.minimum(hi, tr) - np.maximum(lo, tl), 0, None)
            out += v * ovl / bin_width
            if right_continuous and hi > tr[-1] + tol:
                out[-1] += v * (hi - max(lo, tr[-1])) / bin_width
        return out

    raise ValueError("method must be 'center' or 'overlap'.")


def return_rates(
    sources,
    region=None,
    min_mag=4.7,
    max_mag=8.1,
    dm=0.2,
    max_depth=200,
    dh=0.1,
    buffer=0,
    return_diag=False,
    point_cell=0,
):
    """Projects the rates of OpenQuake sources onto a pyCSEP gridded forecast.

    Args:
        sources (list): OpenQuake sources.
        region (CartesianGrid2D): Forecast region. If None, built from the sources.
        min_mag (float): Left edge of the first magnitude bin.
        max_mag (float): Left edge of the last magnitude bin (open to the right).
        dm (float): Magnitude bin width.
        max_depth (float): Depth cut-off (km).
        dh (float): Cell size, used when the region is built from the sources.
        buffer (float, str): Buffer (degrees) around simple faults, or shapefile with
            fault buffer polygons.
        return_diag (bool): Also return the total rate per source type.
        point_cell (float): If given, point sources are spread over a square cell of this
            side (degrees) centred on each point.

    Returns:
        GriddedForecast, or ``(GriddedForecast, dict)`` if ``return_diag``.
    """
    mags = sm_lib.cleaner_range(min_mag, max_mag, dm).round(6)

    groups = group_sources(sources)
    if isinstance(buffer, str):
        sm_lib.parse_fault_source_buffer(
            [s for s in sources if isinstance(s, SimpleFaultSource)], buffer_shp=buffer
        )

    if region is None:
        _, region = region_lib.make_region(
            sources,
            dh=dh,
            fault_buffer=buffer,
            max_depth=max_depth,
            point_cell=point_cell,
        )
    csep_grid = gpd.GeoDataFrame(
        geometry=[
            Polygon([i.points[0], i.points[3], i.points[2], i.points[1]])
            for i in region.polygons
        ]
    )
    data = np.zeros((len(csep_grid), len(mags)))
    diag = {}

    log.info(f"Processing {len(sources)} sources")
    for name, grp, func in groups:
        geoms, rates, bws = func(grp, max_depth=max_depth, buffer=buffer)
        log.info(f"Intersecting {len(geoms)} {name} with CSEP grid")
        if point_cell and func in (get_rate_point_source, get_rate_mpoint_source):
            maps = points2grid(geoms, point_cell, region.origins(), region.dh)
        else:
            maps = intersect_geom2grid(geoms, csep_grid)

        total = 0.0
        for (idx, frac), rate, bw in zip(maps, rates, bws):
            if np.size(idx) == 0:
                continue
            mfd = project_mfd(rate, mags, bw, method="center")
            data[idx] += np.squeeze(frac * mfd)
            total += np.sum(frac) * mfd.sum()
        diag[name] = total
        log.debug(f"{name} rate in forecast: {total:.6g}")

    forecast = GriddedForecast(data=data, region=region, magnitudes=mags)
    log.info(f"Forecast total rate: {data.sum():.6g}")
    if return_diag:
        return forecast, diag
    return forecast


def read_forecast(filename):

    def is_mag(num):
        try:
            m = float(num)
            if -1 < m < 12.0:
                return True
            else:
                return False
        except ValueError:
            return False

    with open(filename, "r") as file_:
        line = file_.readline()
        line = file_.readline()
        if len(line.split(",")) > 3:
            sep = ","
        else:
            sep = " "

    data = pandas.read_csv(
        filename,
        sep=sep,
    )
    data.columns = [i.strip() for i in data.columns]
    magnitudes = np.array([float(i) for i in data.columns if is_mag(i)])
    rates = data[[i for i in data.columns if is_mag(i)]].to_numpy()

    all_polys = data[["lon_min", "lon_max", "lat_min", "lat_max"]].to_numpy()
    bboxes = [((i[0], i[2]), (i[0], i[3]), (i[1], i[3]), (i[1], i[2])) for i in all_polys]
    dh = float(all_polys[0, 3] - all_polys[0, 2])

    try:
        poly_mask = data["mask"]
    except KeyError:
        poly_mask = np.ones(len(bboxes))

    region = CartesianGrid2D([csep.models.Polygon(bbox) for bbox in bboxes], dh, mask=poly_mask)

    return GriddedForecast(data=rates, region=region, magnitudes=magnitudes)


def write_forecast(forecast, dest="forecast.csv", fmt="csep", depths=(0, 30), dh=None):

    log.info(f"Writing forecast to {dest}")

    data = forecast.data
    magnitudes = forecast.magnitudes
    points = forecast.region.origins()
    dh = dh or forecast.region.dh

    cells = np.vstack((points[:, 0], points[:, 0] + dh, points[:, 1], points[:, 1] + dh)).T
    depths = np.vstack(
        (depths[0] * np.ones(points.shape[0]), depths[1] * np.ones(points.shape[0]))
    ).T

    if fmt == "csep":
        header = "lon_min, lon_max, lat_min, lat_max, depth_min, depth_max, " + ",".join(
            [f"{i:g}" for i in magnitudes]
        )
        np.savetxt(
            dest,
            np.hstack((cells, depths, data)),
            fmt=6 * ["%.6g"] + len(magnitudes) * ["%.16e"],
            header=header,
            comments="",
            delimiter=",",
        )
    log.info(" > Total events: %.4f" % np.sum(data))
