# Computation

Dictionary: `computation_params` · Class: `ComputationParams`

**Used by:** all functions

Controls parallelism and console output. OTSO parallelizes over stations/grid points using multiple OS processes, and each of those processes can additionally use multiple CPU threads internally (OpenMP) for its own Fortran computation — so a rough rule of thumb is `corenum × threadnum` ≤ the machine's CPU count.

| Key | Type | Default | Description |
|---|---|---|---|
| `corenum` | int or `None` | `None` (auto: logical CPU count − 2, minimum 1) | Number of parallel OS worker processes. Each worker handles a chunk of the stations/grid points. |
| `threadnum` | int | 1 | Number of CPU threads each worker process is pinned to and allowed to use internally (OpenMP-parallelized Fortran routines) for its own computation. |
| `Verbose` | bool | `True` | Print progress (a progress bar where available) while computing. |
| `delim` | str | `";"` | Delimiter used to join multiple asymptotic-direction values into a single output field, when `asymptotic_params["asymptotic"]="YES"`. |
| `fieldmode` | str | `"analytic"` | `"analytic"` evaluates the external field model at every integration step. `"grid"` evaluates it once on a 3-D grid (GSM) before the run and interpolates it, which is faster for expensive models (e.g. `TA16_RBF`) and many trajectories at one date. The internal field stays analytic. Not available for `flight()` or `externalmag="MHD"`. |
| `gridres` | float | 0.2 | Grid spacing near Earth (Re) for `fieldmode="grid"`. It doubles at 4, 8 and 16 Re, capped at 1 Re. |
| `gridextent` | tuple or `None` | `None` = (−80, 15, −30, 30, −30, 30) | Grid box (xmin, xmax, ymin, ymax, zmin, zmax) in Re, GSM. The external field is zero outside it. |
| `gridinterp` | str | `"monotonic"` | Interpolation: `"monotonic"`, `"trilinear"`, `"tricubic"` or `"divfree"`. |
| `gridmemory` | float or `None` | `None` (85% of available RAM) | RAM limit in GB. Each worker process holds its own copy of the grid; a warning is given above 50% of the available RAM. |

### Field grid (`fieldmode="grid"`)

The grid is built when the computation starts and deleted when it ends. Models with their own magnetopause keep it: `TSY15N`, `TSY15B` and `TA16_RBF` through the Lin et al. (2010) magnetopause, and `TSY96`, `TSY01`, `TSY01S` and `TSY04` through a per-node flag recorded while the grid is built.
