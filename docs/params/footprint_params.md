# Field line footprints

Dictionary: `footprint_params` · Class: `FootprintParams`

**Used by:** `flight`

Traces the magnetic field line through each flight point in both directions and returns where it reaches `footprintaltitude` in each hemisphere. Only the end points are kept, not the line. The trace stops at `minaltitude`, `maxdistance`, `maxtime` and `maxsteps` from [`integration_params`](integration_params.md) and when it leaves the magnetopause. Use `cutoff_comp="NONE"` to skip the cutoff when only footprints are needed.

| Key | Type | Default | Description |
|---|---|---|---|
| `footprint` | bool | `False` | Enable footprint computation. |
| `footprintaltitude` | float | 100 | Geodetic altitude (km) of the footprints. |

Columns added to the flight dataframe:

| Column | Description |
|---|---|
| `Footprint Latitude N`, `Footprint Longitude N` | Geodetic latitude and longitude (degrees) of the northern footprint; NaN if the line does not reach it. |
| `Footprint Status N` | `"Footprint"`, or why the trace stopped first: `"Magnetopause"`, `"MaxDistance"`, `"MaxSteps"`, `"MaxTime"` or `"Ground"` (start below `footprintaltitude` and the line never rises above it). |
| `Footprint Latitude S`, `Footprint Longitude S`, `Footprint Status S` | The same for the southern footprint. |
| `Bmin [nT]` | Minimum field strength along the line (closed lines only). |
| `L_shell` | Radial distance (Re) of the minimum field point (closed lines only). |
| `Invariant_Latitude` | Invariant latitude from `L_shell` (degrees). |

The step along the line is 1% of the radial distance (20 km minimum, 200 km maximum), with a midpoint (second-order) step; against a high-accuracy reference trace (IGRF) footprints agree to better than 0.1 km.
