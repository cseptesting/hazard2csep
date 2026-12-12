import os
import sys

# Point proj to the environment's data dir, before any geo library is imported
_proj = os.path.join(os.environ.get("CONDA_PREFIX", sys.prefix), "share", "proj")
if "PROJ_LIB" not in os.environ and os.path.isdir(_proj):
    os.environ["PROJ_LIB"] = _proj

from hazard2csep import region_lib  # noqa: E402
from hazard2csep import forecast_lib  # noqa: E402
from hazard2csep import sm_lib  # noqa: E402
from hazard2csep import logger  # noqa: E402

__version__ = "0.1.1"
