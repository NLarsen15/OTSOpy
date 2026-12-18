"""
Parameter type definitions for OTSO functions.

This module contains TypedDict classes that define structured parameter groups
used across OTSO functions to improve code organization and maintainability.
"""

from __future__ import annotations
from typing import TypedDict, Sequence, Optional


# The solar wind, geomagnetic and Tsyganenko defaults below are quiet-time medians: the median of
# each input over all 5-minute OMNI intervals from 1996 to 2025 with Kp <= 1 (38% of the record),
# taken from OTSO's server data files (OMNI high- and low-resolution data plus the derived
# Tsyganenko G, W, N-index, B-index and corrected SYM-H inputs). vy and vz have no OMNI median and are 0.
DEFAULTS_SOURCE = "quiet-time medians (Kp <= 1) of OMNI 5-minute data and derived Tsyganenko inputs, 1996-2025"


class SolarWindParams(TypedDict, total=False):
    """Solar wind velocity and magnetic field parameters.
    
    Available keys (all optional; defaults are quiet-time OMNI medians, see DEFAULTS_SOURCE):
    • vx: float = -359.4    # Solar wind velocity x-component (km/s)
    • vy: float = 0         # Solar wind velocity y-component (km/s) 
    • vz: float = 0         # Solar wind velocity z-component (km/s)
    • bx: float = 0.11      # IMF x-component (nT)
    • by: float = -0.16     # IMF y-component (nT)
    • bz: float = 0.58      # IMF z-component (nT)
    • by_avg: float = -0.17 # Averaged IMF By (nT)
    • bz_avg: float = 0.59  # Averaged IMF Bz (nT)
    • density: float = 4.94 # Solar wind density (particles/cm³)
    • pdyn: float = 1.31    # Solar wind dynamic pressure (nPa); 0 = compute from density and velocity,
                            # which is also done when density or velocity is given without pdyn
    
    Example: solar_wind = {"vx": -400, "by": 3.0, "bz": -2.0}
    """
    vx: float  # Solar wind velocity x-component (km/s)
    vy: float  # Solar wind velocity y-component (km/s) 
    vz: float  # Solar wind velocity z-component (km/s)
    bx: float  # IMF x-component (nT)
    by: float  # IMF y-component (nT)
    bz: float  # IMF z-component (nT)
    density: float  # Solar wind density (particles/cm³)
    pdyn: float  # Solar wind dynamic pressure (nPa)
    by_avg: float  # Averaged IMF By (nT)
    bz_avg: float  # Averaged IMF Bz (nT)
    
    # Default values (quiet-time OMNI medians, see DEFAULTS_SOURCE)
    DEFAULTS = {
        "vx": -359.4, "vy": 0, "vz": 0, "bx": 0.11, "by": -0.16, "bz": 0.58,
        "density": 4.94, "pdyn": 1.31, "by_avg": -0.17, "bz_avg": 0.59
    } # type: ignore


class GeomagneticParams(TypedDict, total=False):
    """Geomagnetic activity indices and coupling functions.
    
    Available keys (all optional; defaults are quiet-time OMNI medians, see DEFAULTS_SOURCE):
    • Dst: float = -4                  # Dst index (nT)
    • kp: float = 0.7                  # Kp index (0-9)
    • n_index: float = 0.145           # Newell coupling function
    • b_index: float = 0.032           # Boynton coupling function  
    • sym_h_corrected: float = -18.07  # Corrected SYM-H index (nT)
    
    Example: geomagnetic = {"Dst": -50, "kp": 4.0}
    """
    Dst: float  # Dst index (nT)
    kp: float   # Kp index
    n_index: float  # Newell coupling function
    b_index: float  # Boynton coupling function
    sym_h_corrected: float  # Corrected SYM-H index
    
    # Default values (quiet-time OMNI medians, see DEFAULTS_SOURCE)
    DEFAULTS = {
        "Dst": -4, "kp": 0.7, "n_index": 0.145, "b_index": 0.032, "sym_h_corrected": -18.07
    } # type: ignore


class TsyganenkoParams(TypedDict, total=False):
    """Tsyganenko model coefficients for external field models.
    
    Available keys (all optional; defaults are quiet-time OMNI medians, see DEFAULTS_SOURCE):
    • G1: float = 0.38    # Tsyganenko G1 coefficient
    • G2: float = 0.12    # Tsyganenko G2 coefficient  
    • G3: float = 0.47    # Tsyganenko G3 coefficient
    • W1: float = 0.07    # Tsyganenko W1 coefficient
    • W2: float = 0.06    # Tsyganenko W2 coefficient
    • W3: float = 0.13    # Tsyganenko W3 coefficient
    • W4: float = 0.03    # Tsyganenko W4 coefficient
    • W5: float = 0.05    # Tsyganenko W5 coefficient
    • W6: float = 0.08    # Tsyganenko W6 coefficient
    
    Example: tsyganenko = {"G1": 2.5, "G2": -1.8, "W1": 0.5}
    Used with TSY89, TSY96, TSY01, TSY04, and newer models.
    """
    G1: float  # Tsyganenko G1 coefficient
    G2: float  # Tsyganenko G2 coefficient
    G3: float  # Tsyganenko G3 coefficient
    W1: float  # Tsyganenko W1 coefficient
    W2: float  # Tsyganenko W2 coefficient
    W3: float  # Tsyganenko W3 coefficient
    W4: float  # Tsyganenko W4 coefficient
    W5: float  # Tsyganenko W5 coefficient
    W6: float  # Tsyganenko W6 coefficient
    
    # Default values (quiet-time OMNI medians, see DEFAULTS_SOURCE)
    DEFAULTS = {
        "G1": 0.38, "G2": 0.12, "G3": 0.47, "W1": 0.07, "W2": 0.06, "W3": 0.13, "W4": 0.03, "W5": 0.05, "W6": 0.08
    } # type: ignore


class DateTimeParams(TypedDict, total=False):
    """Date and time parameters for magnetic field configuration.
    
    Available keys (all optional):
    • year: int = 2024    # Year (e.g., 2023)
    • month: int = 1      # Month (1-12)
    • day: int = 1        # Day (1-31) 
    • hour: int = 12      # Hour (0-23)
    • minute: int = 0     # Minute (0-59)
    • second: int = 0     # Second (0-59)
    
    Example: datetime_params = {"year": 2023, "month": 6, "day": 15}
    """
    year: int    # Year
    month: int   # Month (1-12)
    day: int     # Day (1-31)
    hour: int    # Hour (0-23)
    minute: int  # Minute (0-59)
    second: int  # Second (0-59)
    
    # Default values
    DEFAULTS = {
        "year": 2024, "month": 1, "day": 1, "hour": 12, "minute": 0, "second": 0
    } # type: ignore


class MagFieldParams(TypedDict, total=False):
    """Magnetic field model configuration parameters.
    
    Available keys (all optional):
    • internalmag: str = "IGRF"           # "IGRF", "Dipole", "NONE", "Custom Gauss", "CHAOS"
    • externalmag: str = "TSY89c"         # "TSY89c", "TSY01", "TSY15B", "NONE", etc.
    • boberg: bool = False                # Enable Boberg modification  
    • bobergtype: str = "EXTENSION"       # Boberg modification type
    • magnetopause: str = "Kobel"         # "Kobel", "Shue", "Lin", "None", "Sphere"
    • spheresize: float = 25              # Spherical boundary radius (Re)
    • AdaptiveExternalModel: bool = False # Auto-select external model
    • optimise_tsy: bool = False          # Use the faster implementation of the selected model.
    #                                       Affects externalmag="TSY01", "TSY01S", "TSY04", or
    #                                       "TSY96"; other models are unaffected by this flag.
    #                                       False (default) uses the original, unoptimised code
    #                                       path/structure. True uses a faster implementation
    #                                       (redundant recomputation removed). Both settings are
    #                                       numerically equivalent: latent bugs that used to exist
    #                                       in the original code (an uninitialised variable in the
    #                                       TSY01 tail-field warping term; an unreliable
    #                                       uninitialised-variable cache guard in TSY01S's dipole
    #                                       shielding term; a missing USE statement leaving three
    #                                       variables uninitialised in TSY96's plasma-sheet term)
    #                                       have been fixed in both the original and optimised
    #                                       code paths, so this flag now only affects speed, not
    #                                       results.

    Example: magfield_params = {"externalmag": "TSY01", "magnetopause": "Shue"}
    """
    internalmag: str  # Internal field model
    externalmag: str  # External field model
    boberg: bool     # Enable Boberg modification
    bobergtype: str  # Boberg modification type
    magnetopause: str # Magnetopause model
    spheresize: float # Spherical boundary size
    AdaptiveExternalModel: bool # Adaptive model selection
    optimise_tsy: bool # Use the optimised/bugfixed implementation (TSY01, TSY01S, TSY04, TSY96)

    # Default values
    DEFAULTS = {
        "internalmag": "IGRF", "externalmag": "TSY89c", "boberg": False, "bobergtype": "EXTENSION",
        "magnetopause": "Kobel", "spheresize": 25, "AdaptiveExternalModel": False, "optimise_tsy": False
    } # type: ignore


class IntegrationParams(TypedDict, total=False):
    """Particle integration and tracing parameters.
    
    Example usage:
        integration = {"intmodel": "Boris-Buneman", "gyropercent": 10, "maxdistance": 50}
        cutoff("DOMC", integration_params=integration)

    Controls particle tracing algorithm and boundary conditions.
    """
    intmodel: str  # Integration method (Boris-Buneman, 4RK, Vay, HC, 6RK, 5RK, BY4)
    gyropercent: float  # Gyration period percentage for time step
    minaltitude: float  # Minimum altitude (km or Re)
    maxdistance: float  # Maximum tracing distance (Re)
    maxtime: float  # Maximum integration time
    mintrapdist: float  # Minimum trapping distance
    startaltitude: float  # Starting altitude (km or Re)
    betaerror: float  # Maximum allowed beta error for integration steps %
    totalbetacheck: bool  # Enable total beta check for whole trace
    adaptivestep: bool  # Enable adaptive time steps
    maxsteps: int  # Maximum number of integration steps
    fixedstep: float  # Fixed step size in seconds. Only used when adaptivestep=False; 0 (default) means fall back to gyropercent-derived step

    # Default values
    DEFAULTS = {
        "intmodel": "Boris-Buneman", "gyropercent": 1, "minaltitude": 20,
        "maxdistance": 100, "maxtime": 0, "mintrapdist": 0, "startaltitude": 20,
        "betaerror": 0.001, "totalbetacheck": False, "adaptivestep": True, "maxsteps": 0,
        "fixedstep": 0.0} # type: ignore
    


class CoordinateParams(TypedDict, total=False):
    """Coordinate system specifications.
    
    Example usage:
        coordinates = {"coordsystem": "GSM", "inputcoord": "GEO"}
        cutoff("DOMC", coordinate_params=coordinates)
        
    Available systems: GEO, GSM, GSE, SM, GEI, MAG, SPH, RLL.
    """
    coordsystem: str  # Output coordinate system
    inputcoord: str   # Input coordinate system
    coordout: str     # Output coordinate system
    
    # Default values
    DEFAULTS = {
        "coordsystem": "GEO", "inputcoord": "GDZ", "coordout": "GSM"
    } # type: ignore


class ParticleParams(TypedDict, total=False):
    """Particle type and charge specifications.
    
    Example usage:
        particle = {"Anum": 1, "anti": "NO"}  # Protons
        cutoff("DOMC", particle_params=particle)
        
    Anum: 0=electron, 1=proton, 2=alpha particle.
    """
    Anum: int   # Atomic number
    anti: str   # Particle vs anti-particle
    azimuth: float  # Particle azimuth angle (degrees)
    zenith: float   # Particle zenith angle (degrees)
    rigidity: float   # Particle rigidity
    
    # Default values
    DEFAULTS = {
        "Anum": 1, "anti": "YES", "azimuth": 0, "zenith": 0, "rigidity": 1
    } # type: ignore


class RigidityParams(TypedDict, total=False):
    """Rigidity scanning parameters for cutoff calculations.
    
    Example usage:
        rigidity = {"startrigidity": 15.0, "endrigidity": 5.0, "rigiditystep": 0.1}
        cutoff("DOMC", rigidity_params=rigidity)
        
    Controls the energy range and resolution of cutoff scanning.
    """
    startrigidity: float  # Initial rigidity (GV)
    endrigidity: float    # Final rigidity (GV)
    rigiditystep: float   # Rigidity step size (GV)
    rigidityscan: str     # "ADAPTIVE", "ON" or "OFF"
    
    # Default values
    DEFAULTS = {
        "startrigidity": 20, "endrigidity": 0, "rigiditystep": 0.01, "rigidityscan": "ADAPTIVE"
    } # type: ignore


class ComputationParams(TypedDict, total=False):
    """General computation settings.
    
    Example usage:
        computation = {"corenum": 4, "Verbose": False}
        cutoff("DOMC", computation_params=computation)
        
    Controls parallel processing and output verbosity.
    """
    corenum: Optional[int]  # Number of CPU cores
    threadnum: Optional[int]  # Number of threads per core
    Verbose: bool           # Enable verbose output
    delim: str              # Delimiter for output formatting
    fieldmode: str          # "analytic" or "grid"
    gridres: float          # Grid spacing near Earth (Re)
    gridextent: Optional[Sequence[float]]  # Grid box in Re, GSM
    gridinterp: str         # Grid interpolation
    gridmemory: Optional[float]  # RAM limit for the grid (GB)

    # Default values
    DEFAULTS = {
        "corenum": None, "threadnum": 1, "Verbose": True, "delim": ";",
        "fieldmode": "analytic", "gridres": 0.2, "gridextent": None, "gridinterp": "monotonic", "gridmemory": None
    } # type: ignore


class DataRetrievalParams(TypedDict, total=False):
    """Server and live data retrieval settings.
    
    Example usage:
        data_retrieval = {"serverdata": "ON", "livedata": "OFF"}
        cutoff("DOMC", data_retrieval_params=data_retrieval)
        
    Enables automatic downloading of space weather data.
    """
    serverdata: str  # Server data retrieval (ON/OFF)
    livedata: str    # Live data retrieval (ON/OFF)
    
    # Default values
    DEFAULTS = {
        "serverdata": "OFF", "livedata": "OFF"
    } # type: ignore


class CustomFieldParams(TypedDict, total=False):
    """Parameters for custom magnetic field models.

    Example usage:
        custom = {"g": [1.0, 2.0, 3.0], "MHDfile": "/path/to/mhd_data.txt"}
        cutoff("DOMC", custom_field_params=custom)

    For advanced users requiring custom field configurations.

    MHDgridtype controls how the MHD grid (MHDfile) is looked up:
    • "auto" (default): detect per-axis spacing from the grid itself and
      pick the fastest correct method automatically.
    • "uniform": force the fixed-spacing fast path. Only give this if every
      axis in MHDfile really is evenly spaced - forcing it on a grid that
      isn't gives silently wrong results.
    • "stretched": force the general (binary-search) path. Needed for a
      grid whose resolution varies with position (e.g. finer near Earth,
      coarser further out) - correct for uniform grids too, just not quite
      as fast as the "uniform" fast path.

    MHDinterpolation controls how the field is reconstructed between grid
    points:
    • "trilinear" (default): the classic 8-corner-cube linear blend. Cheap,
      but only C^0 continuous - gradients kink at every cell boundary, which
      shows up as small unphysical noise/curvature in traced trajectories
      unless the grid is quite fine.
    • "tricubic": a smooth (C^1) cubic reconstruction from a 4x4x4 neighbor
      stencil per component. Dramatically more accurate than trilinear at
      the same grid resolution in smooth field regions (empirically, a
      coarser tricubic grid can beat a 2x-finer trilinear grid). Like any
      unlimited cubic fit, it can overshoot near a sharp gradient or
      discontinuity (e.g. a bow shock, magnetopause, or hard inner
      boundary) - use with some caution near such features.
    • "monotonic": the same tricubic reconstruction, but with
      Fritsch-Carlson slope limiting so it never overshoots the local range
      of the input data. Slightly less accurate than plain "tricubic" in
      smooth regions, but safe to use everywhere, including near sharp
      gradients - the recommended choice for general use.
    • "divfree": interpolates the magnetic vector potential A (built once,
      at grid load time, by line integrals of B in the gauge Ax = 0)
      instead of interpolating B directly, and returns B = curl(A)
      evaluated analytically from that interpolant. Divergence-free by
      construction (not just small error), which matters most for
      conserving the first adiabatic invariant on long, weakly
      trapped/quasi-trapped trajectories (e.g. cusp trapping; Mackay,
      Marchand & Kabin, 2006, JGR 111, A06208). B is a derivative of the
      interpolant, so it is less point-wise accurate than "tricubic".
      Works on uniform and stretched grids. The gridded field must itself
      be divergence-free (normally true for an external-only field); OTSO
      checks this at load time and warns if not.
    """
    g: Optional[Sequence[float]]  # Gauss coefficients g
    h: Optional[Sequence[float]]  # Gauss coefficients h
    MHDfile: Optional[str]        # MHD simulation file path
    MHDcoordsys: Optional[str]    # MHD coordinate system
    MHDgridtype: str              # "auto" (default), "uniform", or "stretched" -
                                   # see MagFieldParams docs / OTSO docstrings for details
    MHDinterpolation: str         # "trilinear" (default), "tricubic", "monotonic", or
                                   # "divfree" - see MagFieldParams docs / OTSO docstrings
                                   # for details
    max_degree: Optional[int]

    # Default values
    DEFAULTS = {
        "g": None, "h": None, "MHDfile": None, "MHDcoordsys": None,
        "MHDgridtype": "auto", "MHDinterpolation": "trilinear", "max_degree": 13
    } # type: ignore


class GridParams(TypedDict, total=False):
    """Grid configuration parameters for field mapping.
    
    Example usage:
        grid = {"latstep": -2.5, "longstep": 2.5, "maxlat": 90, "minlat": -90,
                "maxlong": 360, "minlong": 0}
        planet("DOMC", grid_params=grid)
        
    Defines the spatial grid for magnetic field calculations.
    """
    latstep: float
    longstep: float
    maxlat: float
    minlat: float
    maxlong: float
    minlong: float
    array_of_lats_and_longs: Optional[list]
    grid_type: str
    nside: int
    
    # Default values
    DEFAULTS = {
        "latstep": -5, "longstep": 5, "maxlat": 90, "minlat": -90,
        "maxlong": 360, "minlong": 0, "array_of_lats_and_longs": None,
        "grid_type": "regular", "nside": 12
    } # type: ignore


class SkymapParams(TypedDict, total=False):
    """Grid configuration parameters for field mapping.
    
    Example usage:
        Params_skymap = {"zenithstep": -2.5, "azimuthstep": 2.5, "maxzenith": 0, "minzenith": 75,
                "maxazimuth": 360, "minazimuth": 0}
        skymap("DOMC", skymap_params=Params_skymap)
        
    Defines the spatial grid for magnetic field calculations.
    """
    zenithstep: float
    azimuthstep: float
    maxzenith: float
    minzenith: float
    maxazimuth: float
    minazimuth: float
    
    # Default values
    DEFAULTS = {
        "zenithstep": 15, "azimuthstep": 45, "maxzenith": 75, "minzenith": 0,
        "maxazimuth": 360, "minazimuth": 0
    } # type: ignore

class AsymptoticParams(TypedDict, total=False):
    """Asymptotic direction calculation parameters.
        
    Controls settings for asymptotic direction computations.
    """
    
    unit: str
    asymptotic: str
    asymlevels: list
    
    # Default values
    DEFAULTS = {
        "unit": "GeV","asymptotic": "NO", 
        "asymlevels": [0.1,0.3,0.5,1,2,3,4,5,6,7,8,9,10,15,20,30,50,70,100,300,500,700,1000]
    } # type: ignore

class TransmissionParams(TypedDict, total=False):
    """Transmission function computing parameters.

    Controls settings for the transmission function computations
    """

    transmission: bool
    transmissionsamples: int
    transmissionRstep: float

    DEFAULTS = {
        "transmission": False, "transmissionsamples": 20, "transmissionRstep": 0.001
    } # type: ignore

class FootprintParams(TypedDict, total=False):
    """Field line footprint parameters.

    Controls the footprints of the field line through each flight point
    """

    footprint: bool
    footprintaltitude: float

    DEFAULTS = {
        "footprint": False, "footprintaltitude": 100
    } # type: ignore
