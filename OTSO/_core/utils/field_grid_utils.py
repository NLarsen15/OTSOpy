"""computation_params fieldmode="grid": the external field model is evaluated once on a 3-D grid
(GSM) and interpolated during the computation with the MHD interpolator. The internal field stays
analytic. A grid is valid for one date and one set of model inputs, so flight() does not support it."""

import functools
import multiprocessing as mp
import os
import shutil
import tempfile
import time
import types
import warnings

import numpy as np

FIELDMODES = ("analytic", "grid")
GRID_INTERPOLATIONS = ("trilinear", "tricubic", "monotonic", "divfree")
GRID_KEYS = ("fieldmode", "gridres", "gridextent", "gridinterp", "gridmemory")

DEFAULT_EXTENT = (-80.0, 15.0, -30.0, 30.0, -30.0, 30.0)  # GSM, Re
INNER_ZERO = 0.5
SPACING_STEPS = (4.0, 8.0, 16.0)
MAX_SPACING = 1.0
MAX_GRIDRES = 1.0
WARN_FRACTION = 0.5
LIMIT_FRACTION = 0.85

# bytes per grid node: field in Fortran + its NumPy copy + flags; divfree adds the vector potential
BYTES_PER_NODE_WORKER = 56
BYTES_PER_NODE_WORKER_DIVFREE = 56 + 96
BYTES_PER_NODE_PARENT = 64

# models that bring their own magnetopause: Lin et al. (2010) for TSY15N, TSY15B and TA16_RBF,
# and a per-node "outside" flag for TSY96, TSY01, TSY01S and TSY04
MODEL_MAGNETOPAUSE = {9: 8, 10: 9, 11: 10}
FLAGGED_MAGNETOPAUSE = {4: "TSY96", 5: "TSY01", 6: "TSY01S", 7: "TSY04"}


def grid_kwargs(kwargs):
    return {key: kwargs[key] for key in GRID_KEYS if key in kwargs}


def half_axis(limit, res):
    Nodes = []
    d = 0.0
    while d < limit - 1e-9:
        doublings = sum(d >= edge - 1e-9 for edge in SPACING_STEPS)
        step = min(res * 2 ** doublings, MAX_SPACING)
        d = min(d + step, limit)
        Nodes.append(round(d, 6))
    return np.array(Nodes)


def axis(lo, hi, res):
    if not lo < 0 < hi:
        raise ValueError(f"gridextent: each axis must include 0 (Earth), got ({lo}, {hi})")
    negative = -half_axis(-lo, res)[::-1]
    positive = half_axis(hi, res)
    return np.concatenate([negative, [0.0], positive])


def grid_axes(res, extent):
    x0, x1, y0, y1, z0, z1 = extent
    return axis(x0, x1, res), axis(y0, y1, res), axis(z0, z1, res)


def estimate_memory(n_nodes, workers, interp="monotonic"):
    if interp == "divfree":
        per_worker = BYTES_PER_NODE_WORKER_DIVFREE
    else:
        per_worker = BYTES_PER_NODE_WORKER
    return n_nodes * (per_worker * workers + BYTES_PER_NODE_PARENT)


def available_memory():
    import psutil
    return psutil.virtual_memory().available


def check_memory(n_nodes, workers, limit_gb=None, verbose=True, interp="monotonic"):
    need = estimate_memory(n_nodes, workers, interp)
    avail = available_memory()

    if limit_gb:
        limit = limit_gb * 1e9
        limit_text = "gridmemory"
    else:
        limit = LIMIT_FRACTION * avail
        limit_text = f"{LIMIT_FRACTION:.0%} of the {avail / 1e9:.1f} GB available"

    if need > limit:
        raise MemoryError(
            f"fieldmode='grid': the field grid ({n_nodes:,} nodes) needs about {need / 1e9:.1f} GB of RAM across "
            f"{workers} worker process(es), above the limit of {limit / 1e9:.1f} GB ({limit_text}). "
            "Use a coarser 'gridres', a smaller 'gridextent', fewer cores ('corenum'), or fieldmode='analytic'.")

    if need > WARN_FRACTION * avail:
        warnings.warn(
            f"fieldmode='grid': the field grid ({n_nodes:,} nodes) will use about {need / 1e9:.1f} GB of RAM across "
            f"{workers} worker process(es), {need / avail:.0%} of the {avail / 1e9:.1f} GB available.",
            ResourceWarning, stacklevel=3)
    elif verbose:
        print(f"Field grid: {n_nodes:,} nodes, about {need / 1e9:.1f} GB of RAM across {workers} worker process(es)")

    return need


FieldInstance = None


def init_worker(Instance):
    global FieldInstance
    FieldInstance = Instance


def evaluate_chunk(points):
    from ..libs.MiddleMan import Middleman as OTSOLib
    from ..libs import _MiddleMan
    from . import fortran_data_utils

    FortranData = fortran_data_utils.prepare_fortran_magfield(FieldInstance)
    Magnetopause = _MiddleMan.magnetopause

    out = np.empty((len(points), 4))
    B = np.zeros(3, dtype=np.float64)
    for i, point in enumerate(points):
        Magnetopause.subresult = 0
        OTSOLib.magstrength(point, FortranData, "GSM", "GSM", FieldInstance.g, FieldInstance.h, B)
        out[i, :3] = B * 1e9
        out[i, 3] = int(Magnetopause.subresult)
    Magnetopause.subresult = 0

    return out


def external_only(Data):
    model = np.array(Data.model, dtype=np.int32).copy()
    model[0] = 0
    return types.SimpleNamespace(datearray=Data.datearray, model=model, IOPT=Data.IOPT, windarray=Data.windarray,
                                 g=Data.g, h=Data.h, MHDcoordsys="GSM", max_degree=Data.max_degree,
                                 optimise_tsy=getattr(Data, "optimise_tsy", False))


def evaluate_external(Data, points, workers):
    Instance = external_only(Data)
    points = np.ascontiguousarray(points, dtype=np.float64)
    chunks = [c for c in np.array_split(points, max(1, workers * 16)) if len(c)]

    if workers <= 1:
        init_worker(Instance)
        return np.concatenate([evaluate_chunk(c) for c in chunks])

    with mp.get_context("spawn").Pool(workers, initializer=init_worker, initargs=(Instance,)) as pool:
        results = pool.map(evaluate_chunk, chunks)
    return np.concatenate(results)


def build_grid(Data, folder, workers, verbose=True):
    xs, ys, zs = grid_axes(Data.gridres, Data.gridextent)
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    points = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])
    del X, Y, Z

    keep = np.linalg.norm(points, axis=1) >= INNER_ZERO

    start = time.time()
    if verbose:
        print(f"Building field grid ({Data.externalmag}, {len(xs)} x {len(ys)} x {len(zs)} nodes) ...", flush=True)

    B = np.zeros((len(points), 3))
    outside = np.zeros(len(points), dtype=np.int32)
    result = evaluate_external(Data, points[keep], workers)
    B[keep] = result[:, :3]
    outside[keep] = result[:, 3].astype(np.int32)
    del points, result

    if not np.all(np.isfinite(B)):
        bad = int(np.sum(~np.isfinite(B).all(axis=1)))
        warnings.warn(f"fieldmode='grid': the {Data.externalmag} field is not finite at {bad:,} grid node(s) "
                      "(set to zero). The model is probably outside its valid input range.", RuntimeWarning,
                      stacklevel=3)
        B = np.nan_to_num(B, nan=0.0, posinf=0.0, neginf=0.0)

    np.save(os.path.join(folder, "x.npy"), xs)
    np.save(os.path.join(folder, "y.npy"), ys)
    np.save(os.path.join(folder, "z.npy"), zs)
    np.save(os.path.join(folder, "B.npy"), B.reshape(len(xs), len(ys), len(zs), 3))

    if int(Data.model[1]) in FLAGGED_MAGNETOPAUSE:
        np.save(os.path.join(folder, "outside.npy"), outside.reshape(len(xs), len(ys), len(zs)))
        if verbose:
            print(f"  {outside.mean():.1%} of the nodes lie outside the {Data.externalmag} magnetopause", flush=True)

    if verbose:
        print(f"Field grid built in {time.time() - start:.1f} s", flush=True)


def load_grid(folder):
    xs = np.load(os.path.join(folder, "x.npy"))
    ys = np.load(os.path.join(folder, "y.npy"))
    zs = np.load(os.path.join(folder, "z.npy"))
    B = np.load(os.path.join(folder, "B.npy"), mmap_mode="r")
    return xs, ys, zs, B


def load_outside(folder):
    path = os.path.join(folder, "outside.npy")
    if os.path.exists(path):
        return np.load(path)
    return None


def library_has_outside_flags():
    try:
        from ..libs import _MiddleMan
    except ImportError:
        return False
    return hasattr(_MiddleMan, "f90wrap_middleman__mhdsetoutside")


def is_grid_folder(path):
    return isinstance(path, str) and os.path.isdir(path) and os.path.exists(os.path.join(path, "B.npy"))


def check_settings(Data):
    mode = str(getattr(Data, "fieldmode", "analytic")).lower()
    if mode not in FIELDMODES:
        raise ValueError(f"fieldmode must be one of {FIELDMODES}, got {Data.fieldmode!r}")
    Data.fieldmode = mode
    if mode == "analytic":
        return mode

    if not (isinstance(Data.gridres, (int, float)) and Data.gridres > 0):
        raise ValueError(f"gridres must be a positive number (Re), got {Data.gridres!r}")
    if Data.gridres > MAX_GRIDRES:
        raise ValueError(f"gridres must be at most {MAX_GRIDRES} Re, got {Data.gridres!r}")
    if Data.gridextent is not None and len(Data.gridextent) != 6:
        raise ValueError("gridextent must be (xmin, xmax, ymin, ymax, zmin, zmax) in Re (GSM)")
    if Data.gridinterp not in GRID_INTERPOLATIONS:
        raise ValueError(f"gridinterp must be one of {GRID_INTERPOLATIONS}, got {Data.gridinterp!r}")
    if Data.gridmemory is not None and not (isinstance(Data.gridmemory, (int, float)) and Data.gridmemory > 0):
        raise ValueError(f"gridmemory must be a positive number (GB) or None, got {Data.gridmemory!r}")

    return mode


def prepare(Data, workers=None):
    if check_settings(Data) == "analytic":
        return

    verbose = bool(getattr(Data, "Verbose", True))
    external = int(Data.model[1])

    if external == 0:
        warnings.warn("fieldmode='grid' has no effect with externalmag='NONE' (the internal field is always "
                      "analytic); running analytically.", UserWarning, stacklevel=3)
        Data.fieldmode = "analytic"
        return
    if external == 99:
        raise ValueError("fieldmode='grid' cannot be combined with externalmag='MHD' (the MHD field is already "
                         "gridded); use custom_field_params MHDinterpolation / MHDgridtype instead.")
    if external in FLAGGED_MAGNETOPAUSE and not library_has_outside_flags():
        raise ValueError(f"fieldmode='grid' with externalmag='{FLAGGED_MAGNETOPAUSE[external]}' needs a compiled "
                         "OTSO library with MHDsetOutside; use fieldmode='analytic' or rebuild OTSO.")

    if Data.gridextent is None:
        Data.gridextent = DEFAULT_EXTENT
    Data.gridextent = tuple(float(v) for v in Data.gridextent)

    workers = max(1, int(workers or getattr(Data, "corenum", 1) or 1))
    xs, ys, zs = grid_axes(Data.gridres, Data.gridextent)
    n_nodes = len(xs) * len(ys) * len(zs)
    check_memory(n_nodes, workers, Data.gridmemory, verbose, Data.gridinterp)

    folder = tempfile.mkdtemp(prefix="otso_fieldgrid_")
    Data._fieldgrid_folder = folder
    try:
        build_grid(Data, folder, workers, verbose)
    except BaseException:
        cleanup(Data)
        raise

    Data._analytic_external = external
    if external in MODEL_MAGNETOPAUSE:
        Data._grid_pause = MODEL_MAGNETOPAUSE[external]
    elif external in FLAGGED_MAGNETOPAUSE:
        Data._grid_pause = external

    Data.model = np.array(Data.model).copy()
    Data.model[1] = 99
    Data.MHDfile = folder
    Data.MHDcoordsys = "GSM"
    Data.MHDgridtype = "stretched"
    Data.MHDinterpolation = Data.gridinterp
    Data.fieldgrid_shape = (len(xs), len(ys), len(zs))


def cleanup(Data):
    folder = getattr(Data, "_fieldgrid_folder", None)
    if folder:
        shutil.rmtree(folder, ignore_errors=True)
        Data._fieldgrid_folder = None

    external = getattr(Data, "_analytic_external", None)
    if external is not None and getattr(Data, "model", None) is not None:
        Data.model[1] = external
        Data.MHDfile = []
        Data._grid_pause = None


def with_cleanup(func):
    @functools.wraps(func)
    def wrapper(Data, *args, **kwargs):
        try:
            return func(Data, *args, **kwargs)
        finally:
            cleanup(Data)
    return wrapper


def describe(Data):
    if getattr(Data, "fieldmode", "analytic") != "grid":
        return ""
    text = (f"Field Evaluation = grid (external field gridded in GSM, inner spacing {Data.gridres} Re, "
            f"extent {Data.gridextent} Re, {Data.gridinterp} interpolation")
    shape = getattr(Data, "fieldgrid_shape", None)
    if shape:
        text += f", {shape[0]} x {shape[1]} x {shape[2]} nodes"
    return text + ")"
