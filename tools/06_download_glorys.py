#!/usr/bin/env python3
"""
Phase 2 (realistic upgrade) — download a GLORYS12 reanalysis subset for nesting.

CMEMS Global Ocean Physics Reanalysis (GLORYS12V1, 1/12 deg, daily) over the Todos Santos
domain + margin, for an upwelling-season window. Provides T,S,U,V,SSH for the model IC and
the time-varying open-boundary (W/N/S) forcing.

Run:  conda activate copernicus   (copernicusmarine must be logged in)
      python verification/canyon_mx/tools/06_download_glorys.py
"""
import os
import copernicusmarine as cm

OUT = "/LUSTRE/HOME/esteban/canyon-mx/data_raw"
DATASET = "cmems_mod_glo_phy_my_0.083deg_P1D-m"   # combined daily multiyear (T,S,U,V,SSH)
VARS = ["thetao", "so", "uo", "vo", "zos"]
# domain box + margin for interpolation (ENLARGED model box lon[-117.70,-116.58] lat[30.00,32.27])
LON = (-117.95, -116.30)
LAT = (29.80, 32.50)
START, END = "2020-04-01", "2020-04-16"           # 16-day upwelling-season window

os.makedirs(OUT, exist_ok=True)
print(f"Subsetting {DATASET} {VARS}\n  lon {LON} lat {LAT}  {START}..{END}")
cm.subset(
    dataset_id=DATASET,
    variables=VARS,
    minimum_longitude=LON[0], maximum_longitude=LON[1],
    minimum_latitude=LAT[0], maximum_latitude=LAT[1],
    start_datetime=f"{START}T00:00:00", end_datetime=f"{END}T00:00:00",
    minimum_depth=0.49, maximum_depth=2000.0,
    output_filename="glorys_canyon_2020-04.nc",
    output_directory=OUT,
    overwrite=True,
)
print("done ->", f"{OUT}/glorys_canyon_2020-04.nc")
