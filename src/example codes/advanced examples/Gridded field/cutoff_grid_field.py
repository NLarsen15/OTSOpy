"""Cut-off rigidities with the external field evaluated on a grid (computation_params fieldmode="grid").

The external field model is evaluated once on a 3-D grid (GSM) and interpolated during particle
tracing; the internal field stays analytic. Each worker holds its own copy of the grid in RAM.
Runs the same stations analytically and on the grid and prints both.
"""
import time

from OTSO import cutoff

date_inputs = {"year": 2024, "month": 5, "day": 11, "hour": 2, "minute": 0, "second": 0}
magfield_inputs = {"internalmag": "IGRF", "externalmag": "TA16_RBF"}
rigidity_inputs = {"startrigidity": 6, "endrigidity": 0, "rigiditystep": 0.01}
data_retrieval_inputs = {"serverdata": "ON"}          # TA16 inputs (Pdyn, SYM-H*, N index, By) from OMNI

analytic_inputs = {"corenum": 8, "Verbose": False}
grid_inputs = {"corenum": 8, "Verbose": True,
               "fieldmode": "grid",          # "analytic" (default) or "grid"
               "gridres": 0.2,               # grid spacing near Earth (Re); doubles at 4, 8 and 16 Re
               "gridextent": None,           # (xmin, xmax, ymin, ymax, zmin, zmax) Re GSM; None = (-80, 15, -30, 30, -30, 30)
               "gridinterp": "monotonic",    # "monotonic", "trilinear", "tricubic" or "divfree"
               "gridmemory": None}           # RAM limit in GB; None = 85% of the available RAM


if __name__ == "__main__":

    stations_list = ["OULU", "KIEL", "ROME", "IRK3", "THUL", "NAIN", "APTY", "MOSC"]

    results = {}
    for name, computation_inputs in (("analytic", analytic_inputs), ("grid", grid_inputs)):
        t0 = time.time()
        results[name] = cutoff(Stations=stations_list, datetime_params=date_inputs, magfield_params=magfield_inputs,
                               rigidity_params=rigidity_inputs, data_retrieval_params=data_retrieval_inputs,
                               computation_params=computation_inputs)
        print(f"{name}: {time.time() - t0:.1f} s")

    print(results["analytic"][0])
    print(results["grid"][0])
    print(results["grid"][-1])  # README, including the grid settings
