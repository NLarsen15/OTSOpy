from datetime import date

from .readme_utils import *
from ..data_classes.skymap_data import SkymapData

def READMESkymap(Data: SkymapData, EventDate, Printtime) -> str:
    
    result = []

    OnlineData = OnlineDataStatus(Data.livedata, Data.serverdata)
    
    particle = ParticleCheck(Data.particlearray[1])
    
    IntegrationMethod = IntegrationMethodCheck(Data.integrationmodel)
    
    Internal = InternalModelCheck(Data.internalmag)

    External = ExternalModelCheck(Data.model, Data)

    PauseModel = MagnetopauseModelCheck(Data.magnetopauseinput, Data.spheresize)
    
    CutoffComp = CutoffCompCheck(Data.Rcomp)

    RigidityScan = RigidityScanCheck(Data.Rscan)
    
    today = date.today()
    result.append(f"\n")
    result.append(f"OTSO Version: {OTSOVersion()}\n")
    result.append(f"Date of OTSO computation: {today}\n")
    result.append(f"Total computation time: {Printtime} seconds\n\n")
    result.append(f"Cutoff Computed: {CutoffComp}\n\n")
    result.append(f"Rigidity Scan:\n{RigidityScan}\n\n")
    result.append(f"Integration Method:\n{IntegrationMethod}\n\n")
    result.append(f"Input Variables:\n\n")
    result.append(f"Data Used: {OnlineData}\n")
    if OnlineData == "Online Space Weather Data Used":
      result.append("NOAA preliminary data used, these values are not final and may differ from the finalised OMNI database used in the ServerData function. The OMNI database results take precident over the preliminary NOAA values used in LiveData.\n\n")
    else:
      result.append("\n")
    result.append(f"Simulation Date: {EventDate.strftime('%d/%m/%Y, %H:%M:%S')}\n\n")
    result.append(f"Max Time Step [% of gyrofrequency]: {Data.maxsteppercent*100}\n")
    result = beta_readme_section(result, Data.totalbetacheck, Data.betaerror, Data.adaptivestep, Data.fixedstep)
    result = end_conditions_readme_section(result, Data.endparams)
    result.append(f"Start Altitude = {Data.station_array[0][3]}km \n")
    result.append(f"Kp = {Data.Kp}\n")
    result.append(f"IOPT = {Data.IOPT}\n\n")
    result = solar_wind_readme_section(result, Data.windarray, Data.defaulted_inputs)
    result.append(f"Atomic Number = {Data.particlearray[0]}\n\n")
    result.append(f"Particle Type = {particle}\n\n")
    result = field_models_readme_section(result, Internal, External, PauseModel, Data.max_degree)
    result = boberg_readme_section(result, Data.boberg, Data.bobergtype)
    result.append(f"Rigidity:\n")
    result.append(f"Start = {Data.rigidityarray[0]} [GV]\n")
    result.append(f"End = {Data.rigidityarray[1]} [GV]\n")
    result.append(f"Step = {Data.rigidityarray[2]} [GV]\n\n")

    result.append("Max and Min Zenith and Azimuth:"+ "\n")
    result.append("Zenith: Max = " + str(Data.maxzenith) + " Min = " + str(Data.minzenith) + "\n")
    result.append("Azimuth: Max = " + str(Data.maxazimuth) + " Min = " + str(Data.minazimuth) + "\n\n")
    result.append("Zenith and Azimuth Steps:"+ "\n")
    zenith_step_str = str(abs(Data.zenithstep)) if Data.zenithstep is not None else "N/A"
    azimuth_step_str = str(abs(Data.azimuthstep)) if Data.azimuthstep is not None else "N/A"
    result.append("Zenith = " + zenith_step_str + " degree steps" + "\n")
    result.append("Azimuth = " + azimuth_step_str + " degree steps" + "\n\n")
    
    result.append(f"Stations:\n")

    for station in Data.station_array:
        result.append(f"{station[0]}, Latitude: {station[1]}, Longitude: {station[2]}\n\n")

    result.append(Data.citationstring)
    result.append("\n")

    return "".join(result)
