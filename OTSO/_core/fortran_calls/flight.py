import pandas as pd
import multiprocessing as mp
import numpy as np
import json

from ..custom_classes import date
from ..libs.MiddleMan import Middleman as OTSOLib
from ..utils import mhd_utils
from ..utils import fortran_data_utils
from ..utils import cutoff_utils as cu
from ..utils import transmission_utils as tu
from ..utils import cpus_utils as cpu_util
from ..utils.maglines_utils import invariant_latitude_from_L
from ..data_classes.flight_data import FlightData

FootprintStatus = {-1: "Ground", 1: "Magnetopause", -2: "MaxDistance", -3: "MaxSteps", -4: "MaxTime"}

def FortranFlight(Data: list, DateArray: list, IOPT: list, WindArray: list, GArray: list, HArray: list,
                  JsonFile: str, FData: FlightData, queue: mp.Queue, cpus) -> None:

    cpu_util.set_process_affinity(cpus)

    if FData.model[1] == 99:
      mhd_utils.MHDinitialise(FData.MHDfile, FData.MHDgridtype, FData.MHDinterpolation)


    for x,y,z,I,G,H in zip(Data,DateArray,WindArray,IOPT,GArray,HArray):
        
        Position = [x[3],x[1],x[2],x[4],x[5]]
        Station = x[0]

        FortranData = fortran_data_utils.prepare_fortran_flight(x,  
                                                                FData,
                                                                y,z,I,G,H)

        if FData.cutoff_comp == "Apparent":
            returnvalues = cu.Apparent_cutoff(Position, FortranData, G, H, FData)
        elif FData.cutoff_comp != "NONE":
            returnvalues = cu.standard_cutoff(FortranData, G, H, FData)
        
        datetimeobj = date.convert_to_datetime(y)

        if FData.cutoff_comp != "NONE":
            R_high, R_eff, R_low, transparency = returnvalues

        if FData.footprint:
            Footprint = np.zeros(10, dtype=np.float64)
            OTSOLib.fieldfootprint(FortranData, FData.footprintaltitude, G, H, Footprint)

        if FData.transmission:
            Transmissiondf = tu.transmission(FortranData, R_high, R_low, Station, FData)
            # Save transmission dataframe to CSV
            #print(Transmissiondf)

        if FData.asymptotic == "YES":
          Energy_List = FData.asymlevels.copy()
          P_List = []
          if FData.unit == "GeV":   
              E_0 = 0.938  # Rest mass energy of proton in GeV
              for i in Energy_List:
                  R = (i**2 + 2*i*E_0)**(0.5)
                  P_List.append(R)
          else:
              if FData.unit == "GV": 
                  P_List = Energy_List.copy()

          AsyAllowed = np.zeros(len(P_List), dtype=np.int32)
          AsyLat = np.zeros(len(P_List), dtype=np.float64)
          AsyLong = np.zeros(len(P_List), dtype=np.float64)
          Plist_array = fortran_data_utils.round_rigidity(P_List)
          OTSOLib.trajectory(FortranData, G, H, Plist_array, 
                             len(P_List), AsyAllowed, AsyLat, AsyLong)

        if FData.inputcoord == "GDZ":
            altunit = "km"
        else:
            altunit = "Re"
            
        record = {
            "Date": datetimeobj.strftime("%Y-%m-%d %H:%M:%S"),
            "Latitude": x[1],
            "Longitude": x[2],
            f"Altitude [{altunit}]": x[3]
          }

        if FData.cutoff_comp != "NONE":
            record.update({"Ru [GV]": R_high, "Rc [GV]": R_eff, "Rl [GV]": R_low, "PTF": transparency})

        if FData.footprint:
            for hemisphere, i in (("N", 0), ("S", 4)):
                found = Footprint[i + 2] == 1
                record[f"Footprint Latitude {hemisphere}"] = round(float(Footprint[i]), 4) if found else np.nan
                record[f"Footprint Longitude {hemisphere}"] = round(float(Footprint[i + 1]), 4) if found else np.nan
                record[f"Footprint Status {hemisphere}"] = "Footprint" if found else FootprintStatus[int(Footprint[i + 3])]
            closed = Footprint[2] == 1 and Footprint[6] == 1
            L = float(Footprint[9]) if closed else np.nan
            record["Bmin [nT]"] = round(float(Footprint[8]), 4) if closed else np.nan
            record["L_shell"] = round(L, 4)
            record["Invariant_Latitude"] = round(float(invariant_latitude_from_L(L)), 4) if closed else np.nan

        # Optional asymptotic
        if FData.asymptotic == "YES":
            asymlevels_with_units = [
                      f"{level} [{FData.unit}]"
                      for level in FData.asymlevels
                  ]
        
            formatted_asymptotic_data = [
                      f"{AsyAllowed[i]}{FData.delim}"
                      f"{round(AsyLat[i], 4)}{FData.delim}"
                      f"{round(AsyLong[i], 4)}"
                      for i in range(len(AsyAllowed))
                  ]
        
            asymptotic_df = pd.DataFrame(
                      [[Station] + formatted_asymptotic_data],
                      columns=["Station"] + asymlevels_with_units,
                  )
        
            record["asymptotic"] = asymptotic_df.to_dict(orient="records")
        
              # Optional transmission
        if FData.transmission:
            transmission = {}
            tf_column = Transmissiondf.columns[1]
            for r_value, tf_value in zip(Transmissiondf["R [GV]"].to_numpy(), Transmissiondf[tf_column].to_numpy()):
                transmission[f'{r_value} [GV]'] = tf_value
        
            record["transmission"] = transmission

        with open(JsonFile, "a", encoding="utf-8") as f:
              json.dump(record, f)
              f.write("\n")

        queue.put(1)
    return