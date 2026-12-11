import logging
import os

import geopandas as gpd
import numpy as np
from shapely.geometry import LineString, Point, Polygon
from csep.core.regions import CartesianGrid2D

from hazard2csep import forecast_lib, region_lib, sm_lib


def _srcs(path):
    return sm_lib.parse_srcs(sm_lib.parse_source_model(path))


def _rate(src, min_mag):
    w = src.mfd.bin_width
    return sum(
        v * np.clip((c + w / 2 - min_mag) / w, 0, 1)
        for c, v in src.get_annual_occurrence_rates()
    )


def _grid(n=2):
    cells = [
        Polygon([(x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)])
        for y in range(n)
        for x in range(n)
    ]
    return gpd.GeoDataFrame(geometry=cells[::-1])


# depth cut
def test_depth_fraction():
    class Src:
        upper_seismogenic_depth = 10.0
        lower_seismogenic_depth = 30.0

    f = forecast_lib.depth_fraction
    assert f(Src, 10.0) == 0.0
    assert f(Src, 5.0) == 0.0
    assert f(Src, 20.0) == 0.5
    assert f(Src, 30.0) == 1.0
    assert f(Src, 100.0) == 1.0


def test_area_source_at_depth_cut_is_excluded():
    src = _srcs("area_src/test_src.xml")[0]
    top = src.upper_seismogenic_depth
    polys, rates, _ = forecast_lib.get_rate_area_source([src], max_depth=top)
    assert polys == [] and rates == []


def test_multipoint_depth_cut():
    src = _srcs("multipoint_src/test_src.xml")[0]
    pt = next(iter(src))
    top, bot = pt.upper_seismogenic_depth, pt.lower_seismogenic_depth
    _, full, _ = forecast_lib.get_rate_mpoint_source([src], max_depth=200)
    _, half, _ = forecast_lib.get_rate_mpoint_source([src], max_depth=(top + bot) / 2)
    _, none, _ = forecast_lib.get_rate_mpoint_source([src], max_depth=top)
    np.testing.assert_allclose(
        sum(v for r in half for _, v in r), 0.5 * sum(v for r in full for _, v in r)
    )
    assert none == []


# vertical faults
def test_vertical_simple_fault_keeps_rate(tmp_path):
    with open("simplefault_src/test_src.xml") as f:
        xml = f.read().replace("<dip>55.0</dip>", "<dip>90.0</dip>")
    path = os.path.join(tmp_path, "sf90.xml")
    with open(path, "w") as f:
        f.write(xml)
    src = _srcs(path)[0]
    assert src.dip == 90.0
    fc = forecast_lib.return_rates([src], min_mag=5.0, max_mag=8.4, dm=0.1)
    np.testing.assert_allclose(fc.data.sum(), _rate(src, 5.0), rtol=1e-6)
    assert np.isfinite(fc.data).all()


# geometry to grid
def test_points_on_cell_edges():
    maps = forecast_lib.intersect_geom2grid(
        [Point(0.5, 0.5), Point(1, 1), Point(1, 0.5), Point(9, 9)], _grid()
    )
    # grid index is reversed: 3 -> (0, 0), 2 -> (1, 0), 0 -> (1, 1)
    assert [int(m[0]) for m in maps[:3]] == [3, 0, 2]
    assert maps[3][0].size == 0


def test_line_shared_by_length():
    idx, frac = forecast_lib.intersect_geom2grid(
        [LineString([(0.5, 0.5), (1.5, 0.5)])], _grid()
    )[0]
    assert sorted(idx.tolist()) == [2, 3]
    np.testing.assert_allclose(frac.ravel(), [0.5, 0.5])


def test_mixed_geometries():
    maps = forecast_lib.intersect_geom2grid(
        [Polygon([(0, 0), (2, 0), (2, 1), (0, 1)]), Point(0.5, 1.5)], _grid()
    )
    np.testing.assert_allclose(maps[0][1].sum(), 1.0)
    assert int(maps[1][0]) == 1


# magnitude rebinning
def test_project_mfd_open_last_bin():
    rates = [(5.05, 1.0), (5.15, 1.0), (5.25, 1.0), (5.35, 1.0)]
    mags = np.array([5.0, 5.1])
    out = forecast_lib.project_mfd(rates, mags, 0.1)
    np.testing.assert_allclose(out, [1.0, 3.0])
    out = forecast_lib.project_mfd(rates, mags, 0.1, right_continuous=False)
    np.testing.assert_allclose(out, [1.0, 1.0])
    out = forecast_lib.project_mfd(rates, mags, 0.1, method="center")
    np.testing.assert_allclose(out, [1.0, 3.0])


def test_project_mfd_uses_bin_width():
    # one source bin of width 0.2 centred at 5.0 spans [4.9, 5.1)
    out = forecast_lib.project_mfd([(5.0, 1.0)], np.array([4.9, 5.0, 5.1]), 0.2)
    np.testing.assert_allclose(out, [0.5, 0.5, 0.0])


def test_project_mfd_aligned_bins_conserve_rate():
    src = _srcs("point_src/test_src.xml")[0]
    mags = sm_lib.cleaner_range(4.5, 8.5, 0.2)
    out = forecast_lib.project_mfd(src.get_annual_occurrence_rates(), mags, src.mfd.bin_width)
    np.testing.assert_allclose(out.sum(), sum(v for _, v in src.get_annual_occurrence_rates()))


def test_cleaner_range_no_floor_error():
    np.testing.assert_allclose(sm_lib.cleaner_range(4.35, 4.55, 0.1), [4.35, 4.45, 4.55])
    np.testing.assert_allclose(sm_lib.cleaner_range(0.29, 0.49, 0.1), [0.29, 0.39, 0.49])


# io
def test_write_forecast_uses_region_dh(tmp_path):
    origins = np.array([[10.0, 40.0], [10.05, 40.0], [10.0, 40.05]])
    reg = CartesianGrid2D.from_origins(origins, dh=0.05)
    fc = forecast_lib.GriddedForecast(
        data=np.ones((3, 2)), region=reg, magnitudes=np.array([5.0, 5.1])
    )
    dest = os.path.join(tmp_path, "fc.csv")
    forecast_lib.write_forecast(fc, dest, depths=(0, 25))
    arr = np.loadtxt(dest, delimiter=",", skiprows=1)
    np.testing.assert_allclose(arr[:, 1] - arr[:, 0], 0.05)
    np.testing.assert_allclose(arr[:, 5], 25)
    back = forecast_lib.read_forecast(dest)
    np.testing.assert_allclose(back.region.origins(), reg.origins(), atol=1e-9)


# region
def test_region_points_on_cell_edges():
    src = _srcs("point_src/test_src.xml")[0]
    src.location.longitude, src.location.latitude = 27.7, 36.4
    coords, _ = region_lib.make_region([src])
    np.testing.assert_allclose(coords, [[27.7, 36.4]], atol=1e-9)


def test_fill_holes_sorted():
    grid = np.array([[x, y] for y in (0, 0.1, 0.2) for x in (0, 0.1, 0.2)])
    coords = np.delete(grid, 4, axis=0)[::-1]
    out = region_lib.fill_holes(coords)
    np.testing.assert_allclose(out, grid, atol=1e-9)


# unsupported sources
def test_unsupported_sources_warn():
    msgs = []
    handler = logging.Handler()
    handler.emit = lambda rec: msgs.append(rec.getMessage())
    log = logging.getLogger("hazard2csepLogger")
    log.addHandler(handler)
    try:
        src = _srcs("point_src/test_src.xml")[0]
        reg = CartesianGrid2D.from_origins(np.array([[27.7, 36.4]]), dh=0.1)
        forecast_lib.return_rates([src, object()], region=reg, min_mag=5.0, max_mag=6.0, dm=0.1)
    finally:
        log.removeHandler(handler)
    assert any("unsupported" in m for m in msgs)
