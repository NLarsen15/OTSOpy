"""Regression tests for fixes since 1.3.15, one test per fix."""
import datetime

import numpy as np

from OTSO import coordtrans, flight, magfield, trace
from OTSO._core.utils.tsy_params_utils import IOPTprocess_refit


def _refit_field(kp, dst, boberg=True):
    df = magfield(
        Locations=[[6.0, 0.0, 0.0], [-8.0, 2.0, 1.0], [0.0, 5.0, 3.0]],
        datetime_params={"year": 2024, "month": 5, "day": 1, "hour": 0},
        magfield_params={"internalmag": "IGRF", "externalmag": "TSY89_refit",
                         "boberg": boberg, "bobergtype": "CONTINUOUS"},
        geomagnetic_params={"Dst": dst, "kp": kp, "n_index": 0, "b_index": 0, "sym_h_corrected": 0},
        coordinate_params={"inputcoord": "GSM", "coordsystem": "GSM", "coordout": "GSM"},
        computation_params={"corenum": 1, "Verbose": False},
    )[0]
    return df.iloc[:, -3:].to_numpy(dtype=float)


def _t89_field(model, kp):
    df = magfield(
        Locations=[[-8.0, 2.0, 1.0], [6.0, 0.0, 0.0]],
        datetime_params={"year": 2020, "month": 1, "day": 1, "hour": 0},
        magfield_params={"internalmag": "NONE", "externalmag": model, "boberg": False},
        geomagnetic_params={"Dst": 0, "kp": kp, "n_index": 0, "b_index": 0, "sym_h_corrected": 0},
        coordinate_params={"inputcoord": "GSM", "coordsystem": "GSM", "coordout": "GSM"},
        computation_params={"corenum": 1, "Verbose": False},
    )[0]
    return df.iloc[:, -3:].to_numpy(dtype=float)


def _geo_to_gse(date):
    df = coordtrans(Locations=[[1, 0, 0]], dates=[date], CoordIN="GEO", CoordOUT="GSE", corenum=1, Verbose=False)[0]
    return df.iloc[0, -3:].to_numpy(dtype=float)


def test_kp_rounds_to_nearest_third():
    """OMNI-style Kp (2.3 = 2+) must use the 2+ parameter set, not be truncated to 2."""
    cases = {0.0: 1, 0.3: 2, 0.7: 3, 2.0: 7, 2.3: 8, 2.333: 8, 2.7: 9, 5.3: 17, 6.7: 21, 7.0: 22, 9.0: 22}
    assert {kp: IOPTprocess_refit(kp) for kp in cases} == cases
    np.testing.assert_allclose(_refit_field(2.3, -20, boberg=False), _refit_field(7 / 3, -20, boberg=False), atol=1e-9)
    assert not np.allclose(_refit_field(2.3, -20, boberg=False), _refit_field(2.0, -20, boberg=False), atol=1e-6)


def test_boberg_dst_cap():
    """Dst above the Kp 0 mean (-2.57 nT) is capped at that mean; below it Dst still matters."""
    at_cap = _refit_field(1.0, -2.57)
    for dst in (0.0, 30.0):
        np.testing.assert_allclose(_refit_field(1.0, dst), at_cap, atol=1e-9, err_msg=f"Dst={dst}")
    assert not np.allclose(_refit_field(1.0, -10.0), _refit_field(1.0, -40.0), atol=1e-6)


def test_t89_models_keep_their_own_coefficients():
    """T89c (Kp 2) and the refit (Kp 0.7) both use Kp bin 3: the shared coefficient cache must not mix them."""
    _t89_field("TSY89_refit", 5.0)
    refit = _t89_field("TSY89_refit", 0.7)
    _t89_field("TSY89c", 5.0)
    t89c = _t89_field("TSY89c", 2.0)
    np.testing.assert_allclose(_t89_field("TSY89_refit", 0.7), refit, rtol=1e-12)
    np.testing.assert_allclose(_t89_field("TSY89c", 2.0), t89c, rtol=1e-12)


def test_sun_position_outside_1900_2099():
    """Sun-dependent systems must work outside 1900-2099 (previously GSE came back equal to GEO)."""
    for year in (1590, 1850, 2150):
        v = _geo_to_gse(datetime.datetime(year, 6, 21, 12))
        assert np.isclose(np.linalg.norm(v), 1.0, atol=1e-3), (year, v)  # GEOPACK Sun vector drifts ~1e-4
        assert not np.allclose(v, [1.0, 0.0, 0.0], atol=1e-3), (year, v)
    a, b = _geo_to_gse(datetime.datetime(1899, 12, 31, 12)), _geo_to_gse(datetime.datetime(1900, 1, 1, 12))
    assert np.degrees(np.arccos(np.clip(np.dot(a, b), -1, 1))) < 2.0


def _trace_line(**params):
    base = dict(coordsys="GSM", datetime_params={"year": 2017, "month": 9, "day": 5, "hour": 12},
                magfield_params={"internalmag": "IGRF", "externalmag": "NONE", "magnetopause": "NONE"},
                integration_params={"startaltitude": 100, "minaltitude": 100},
                grid_params={"latstep": -1, "longstep": 1, "maxlat": 60, "minlat": 60, "minlong": 0, "maxlong": 0},
                computation_params={"corenum": 1, "Verbose": False})
    base.update(params)
    out = trace(**base)
    return list(out[0].values())[0]["Trace"], out[1]


def test_trace_gdz_float_start():
    """trace must work in GDZ and from a non-integer float32 start (previously KeyError, ValueError and a JSON error)."""
    lat, lon = np.float32(60.25), np.float32(10.5)
    line, summary = _trace_line(coordsys="GDZ", grid_params={"latstep": -1, "longstep": 1, "maxlat": lat, "minlat": lat,
                                                             "minlong": lon, "maxlong": lon})
    assert "alt [km]" in line.columns and np.isfinite(summary["L_shell"].iloc[0])


def test_trace_end_conditions():
    """minaltitude, maxdistance and the magnetopause must end a trace (previously ignored: open lines ran past 1500 Re)."""
    line, _ = _trace_line(coordsys="GDZ")
    assert line["alt [km]"].iloc[[0, -1]].between(90, 100).all()
    line, _ = _trace_line(integration_params={"startaltitude": 100, "minaltitude": 100, "maxdistance": 1})
    assert len(line) < 2 * 6371.2 / 10 + 3
    line, _ = _trace_line(magfield_params={"internalmag": "IGRF", "externalmag": "NONE", "magnetopause": "Sphere",
                                           "spheresize": 3}, grid_params={"latstep": -1, "longstep": 1, "maxlat": 75,
                                                                          "minlat": 75, "minlong": 0, "maxlong": 0})
    assert np.sqrt((line.iloc[:, :3] ** 2).sum(axis=1)).max() < 3.1


def test_trace_midpoint_step():
    """A dipole field line must keep r/cos^2(lat) in SM (previously a first-order step drifted ~1e-3)."""
    line, _ = _trace_line(coordsys="SM", magfield_params={"internalmag": "Dipole", "externalmag": "NONE",
                                                          "magnetopause": "NONE"})
    x, y, z = (line.iloc[:, i].to_numpy(dtype=float) for i in range(3))
    r = np.sqrt(x**2 + y**2 + z**2)
    L = r / np.cos(np.arcsin(z / r))**2
    assert (L.max() - L.min()) / L.mean() < 1e-4


def test_flight_footprint():
    """flight footprints match the ends of a traced line; cutoff_comp="NONE" skips the cutoff."""
    date = datetime.datetime(2017, 9, 5, 12)
    df = flight(latitudes=[60.0], longitudes=[0.0], altitudes=[20000.0], dates=[date], cutoff_comp="NONE",
                magfield_params={"internalmag": "IGRF", "externalmag": "NONE", "magnetopause": "NONE"},
                footprint_params={"footprint": True, "footprintaltitude": 100},
                computation_params={"corenum": 1, "Verbose": False})[0].iloc[0]
    assert "Rc [GV]" not in df.index
    assert df["Footprint Status N"] == "Footprint" and df["Footprint Status S"] == "Footprint"
    line, _ = _trace_line(coordsys="GDZ", integration_params={"startaltitude": 20000, "minaltitude": 100},
                          grid_params={"latstep": -1, "longstep": 1, "maxlat": 60, "minlat": 60, "minlong": 0, "maxlong": 0})
    ends = {"S": line.iloc[0], "N": line.iloc[-1]}
    for hemisphere, end in ends.items():
        assert abs(df[f"Footprint Latitude {hemisphere}"] - end["latitude"]) < 0.1
        assert abs((df[f"Footprint Longitude {hemisphere}"] - end["longitude"] + 180) % 360 - 180) < 0.2
