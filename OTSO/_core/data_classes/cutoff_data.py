
import numpy as np
from typing import Union, Optional, Sequence

from dataclasses import dataclass, field


@dataclass
class CutoffData:
    Stations: Union[str, Sequence[str]]
    customlocations: Sequence[list]
    startaltitude: float
    cutoff_comp: str
    minaltitude: float
    maxdistance: float
    maxtime: float
    serverdata: str
    livedata: str
    vx: float
    vy: float
    vz: float
    bx: float
    by: float
    bz: float
    density: float
    pdyn: float
    Dst: float
    G1: float
    G2: float
    G3: float
    W1: float
    W2: float
    W3: float
    W4: float
    W5: float
    W6: float
    kp: float
    by_avg: float
    bz_avg: float
    n_index: float
    b_index: float
    sym_h_corrected: float
    Anum: int
    anti: str
    year: int   
    month: int
    day: int
    hour: int
    minute: int
    second: int
    internalmag: str
    externalmag: str
    boberg: bool
    optimise_tsy: bool
    bobergtype: str
    intmodel: str
    startrigidity: float
    endrigidity: float
    rigiditystep: float
    rigidityscan: str
    coordsystem: str
    gyropercent: float
    fixedstep: float
    magnetopause: str
    corenum: int
    azimuth: float
    zenith: float
    g: Sequence[float]
    h: Sequence[float]
    MHDfile: str
    MHDcoordsys: str
    MHDgridtype: str
    MHDinterpolation: str
    spheresize: float
    inputcoord: str
    Verbose: bool
    AdaptiveExternalModel: bool
    mintrapdist: float
    unit: str
    asymptotic: bool
    asymlevels: Sequence[float]
    delim: str
    adaptivestep: bool
    betaerror: float
    totalbetacheck: bool
    maxsteps: int
    transmissionsamples: int
    transmissionRstep: float
    max_degree: int


    transmission: Optional[bool] = field(default=False)

    rigidityarray: Optional[Sequence[float]] = field(default=None)
    datearray: Optional[Sequence[int]] = field(default=None)
    model: Optional[Sequence[int]] = field(default=None)
    integrationmodel: Optional[int] = field(default=None)
    particlearray: Optional[Sequence[int]] = field(default=None)
    IOPT: Optional[int] = field(default=None)
    windarray: Optional[Sequence[float]] = field(default=None)
    defaulted_inputs: Optional[Sequence[str]] = field(default=None)
    magnetopauseinput: Optional[int] = field(default=None)
    coordinatesystem: Optional[str] = field(default=None)
    maxsteppercent: Optional[float] = field(default=None)
    endparams: Optional[Sequence[float]] = field(default=None)
    station_array: Optional[Sequence[np.ndarray]] = field(default=None)
    Rcomp: Optional[int] = field(default=None)
    Rscan: Optional[int] = field(default=None)
    Kp: Optional[float] = field(default=None)
    threadnum: Optional[int] = field(default=None)
    citationlist: list = field(default_factory=list)
    citationstring: Optional[str] = field(default=None)
    fieldmode: str = "analytic"
    gridres: float = 0.2
    gridextent: Optional[Sequence[float]] = field(default=None)
    gridinterp: str = "monotonic"
    gridmemory: Optional[float] = field(default=None)
    fieldgrid_shape: Optional[Sequence[int]] = field(default=None)
