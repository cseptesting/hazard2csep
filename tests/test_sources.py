import os

import numpy as np
import matplotlib.pyplot as plt

from openquake.hazardlib.mfd import TruncatedGRMFD, EvenlyDiscretizedMFD

from hazard2csep import region_lib
from hazard2csep import sm_lib
from hazard2csep import forecast_lib
from hazard2csep.cmd import main
from test_forecasts import _rate_above

_SRC_FOLDERS = [
    os.path.join(i)
    for i in [
        "area_src",
        "complexfault_src",
        "simplefault_src",
        "point_src",
        "multipoint_src",
        "simplefault_areasource_src",
        "simplefault_multipoint_src",
        "complexfault_crop_src",
    ]
]
_REGIONS = [
    os.path.join("regions", i)
    for i in [
        "test_simple.txt",
        "test_simple_fill.txt",
        "test_multiregion.txt",
        "test_multiregion_fill.txt",
    ]
]


def test_regions(tmp_path):

    for sm_dir in _SRC_FOLDERS:
        sm_file = os.path.join(sm_dir, "test_src.xml")
        dest = os.path.join(tmp_path, f"{sm_dir}_region.txt")
        main.region(sm_file, dest=dest)
        np.testing.assert_allclose(
            np.loadtxt(dest), np.loadtxt(os.path.join(sm_dir, "region.txt")), atol=1e-3
        )


def test_projection_rates():

    for _DIR in _SRC_FOLDERS:  # instead of _SRC_FOLDERS[-1:] or similar
        _PATH = os.path.join(_DIR, "test_src.xml")
        src_model = sm_lib.parse_source_model(_PATH)

        for src in sm_lib.parse_srcs(src_model):
            min_mag = 5.0
            max_mag = 8.4
            dm = 0.1
            magnitudes = np.arange(min_mag, max_mag + dm / 2, dm)

            forecast = forecast_lib.return_rates([src], min_mag=min_mag, max_mag=max_mag, dm=dm)
            mag_rates = src.get_annual_occurrence_rates()

            used_rates = np.array(_rate_above(src, min_mag))

            # 1) Discrete conservation
            np.testing.assert_allclose(forecast.magnitudes, magnitudes)
            np.testing.assert_allclose(used_rates.sum(), forecast.data.sum())

            # 2) Analytic GR only when we *know* it's TruncatedGRMFD
            if isinstance(src.mfd, TruncatedGRMFD):
                a_val = src.mfd.a_val
                b_val = src.mfd.b_val
                src_mmin = src.mfd.min_mag
                src_mmax = src.mfd.max_mag
                mmin_int = max(min_mag, src_mmin)

                src_total_rate = 10 ** (a_val - b_val * mmin_int) - 10 ** (
                    a_val - b_val * src_mmax
                )

                np.testing.assert_allclose(
                    src_total_rate,
                    forecast.data.sum(),
                    rtol=2e-3,
                    atol=3e-5,
                )


def test_model_projection(tmp_path):

    for sm_dir in _SRC_FOLDERS:
        dest = os.path.join(tmp_path, sm_dir, "forecast.csv")
        fc = main.project(
            os.path.join(sm_dir, "test_src.xml"), min_mag=4.7, max_mag=8.1, dm=0.2, dest=dest
        )
        back = forecast_lib.read_forecast(dest)
        np.testing.assert_allclose(back.data, fc.data, rtol=1e-12)
        np.testing.assert_allclose(back.region.origins(), fc.region.origins(), atol=1e-9)


if __name__ == "__main__":
    pass
