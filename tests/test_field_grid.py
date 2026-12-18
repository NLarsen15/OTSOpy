"""Tests for computation_params fieldmode="grid"."""
import datetime
import glob
import os
import tempfile

import numpy as np
import pytest

import OTSO
from OTSO._core.utils import field_grid_utils as F

DATE = {"year": 2020, "month": 1, "day": 1, "hour": 1}
COARSE = {"fieldmode": "grid", "gridres": 0.5, "corenum": 2, "Verbose": False}


def _grid_folders():
    return set(glob.glob(os.path.join(tempfile.gettempdir(), "otso_fieldgrid_*")))


def test_axes_are_stretched_and_include_earth():
    x = F.axis(-30, 15, 0.1)
    assert x[0] == -30 and x[-1] == 15 and 0.0 in x
    steps = np.diff(x)
    assert np.isclose(steps[np.abs(x[:-1]) < 3.9].max(), 0.1)
    assert steps.max() <= F.MAX_SPACING + 1e-9
    assert np.all(steps > 0)


def test_memory_estimate_scales_with_workers():
    assert F.estimate_memory(1_000_000, 8) > F.estimate_memory(1_000_000, 1)
    with pytest.raises(MemoryError):
        F.check_memory(10_000_000, 8, limit_gb=0.001, verbose=False)


@pytest.mark.parametrize("key, value", [("fieldmode", "gridded"), ("gridres", -1), ("gridres", 2),
                                        ("gridinterp", "cubic"), ("gridextent", (1, 2, 3)),
                                        ("gridmemory", -5)])
def test_invalid_settings_raise(key, value):
    with pytest.raises(ValueError):
        OTSO.magfield([[3, 0, 0]], datetime_params=DATE,
                      magfield_params={"externalmag": "TSY89_refit"},
                      coordinate_params={"inputcoord": "GSM", "coordout": "GSM"},
                      computation_params={**COARSE, key: value})


def test_flight_rejects_grid():
    with pytest.raises(ValueError, match="flight"):
        OTSO.flight(latitudes=[60.0], longitudes=[25.0], dates=[datetime.datetime(2020, 1, 1, 1)], altitudes=[10.0],
                    computation_params={"fieldmode": "grid", "Verbose": False})


def test_flagged_magnetopause_models_store_node_flags(monkeypatch):
    """TSY04 raises SubResult outside its magnetopause: the grid records it per node."""
    if not F.library_has_outside_flags():
        pytest.skip("compiled library predates MHDsetOutside")
    saved = {}
    orig = F.build_grid

    def spy(Data, folder, workers, verbose=True):
        orig(Data, folder, workers, verbose)
        saved["outside"] = F.load_outside(folder)
        saved["extent"] = Data.gridextent

    monkeypatch.setattr(F, "build_grid", spy)
    before = _grid_folders()
    r = OTSO.magfield([[3, 0, 0], [-8, 0, 1]], datetime_params=DATE, magfield_params={"externalmag": "TSY04"},
                      coordinate_params={"inputcoord": "GSM", "coordout": "GSM"}, computation_params=COARSE)
    assert _grid_folders() == before
    out = saved["outside"]
    assert out is not None and 0 < out.mean() < 1
    assert saved["extent"] == F.DEFAULT_EXTENT
    assert np.isfinite(r[0].iloc[:, -3:].to_numpy()).all()


def test_grid_matches_analytic_and_is_cleaned_up():
    rng = np.random.default_rng(0)
    pts = rng.uniform([-10, -6, -4], [6, 6, 4], (60, 3))
    pts = pts[np.linalg.norm(pts, axis=1) > 2].tolist()
    kw = dict(datetime_params=DATE, magfield_params={"internalmag": "IGRF", "externalmag": "TSY89_refit"},
              coordinate_params={"inputcoord": "GSM", "coordout": "GSM"})
    before = _grid_folders()
    a = OTSO.magfield(pts, computation_params={"corenum": 2, "Verbose": False}, **kw)
    g = OTSO.magfield(pts, computation_params={**COARSE, "gridres": 0.25}, **kw)
    assert _grid_folders() == before
    A, G = a[0].sort_index().iloc[:, -3:].to_numpy(), g[0].sort_index().iloc[:, -3:].to_numpy()
    rel = np.linalg.norm(G - A, axis=1) / np.linalg.norm(A, axis=1)
    assert np.median(rel) < 1e-3
    assert "Field Evaluation = grid" in g[-1] and "Tsyganenko 89 Refit" in g[-1]
    assert "Field Evaluation" not in a[-1]
