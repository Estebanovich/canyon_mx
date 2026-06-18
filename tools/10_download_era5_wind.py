#!/usr/bin/env python3
"""
Download ERA5 surface wind STRESS over the canyon_mx domain for the forcing window.

Real ERA5 wind forcing is the canonical driver of canyon upwelling (Saldias 2020, Figueroa
2025, Statscewich 2014); the regime check (09_regime_numbers.py) showed the California Current
is surface-intensified and weak at rim depth, so GLORYS-only forcing leaves the canyon upwelling
event-driven and modest. ERA5 winds raise the curvature Rossby number into the active regime.

We pull ERA5 *mean turbulent surface stress* (metss/mntss, already in N/m2) so no bulk formula is
needed -- it is fed directly to MITgcm's native zonalWindFile/meridWindFile (PARM05) via the same
periodicExternalForcing daily cadence as the OBCs.

Window: matches the GLORYS OBC window exactly -> 2020-04-01 .. 2020-04-16 (16 daily records).
Box: padded around the GLORYS subset (ERA5 is 0.25 deg ~ 28 km).

Run:  conda activate copernicus
      python verification/canyon_mx/tools/10_download_era5_wind.py
"""
import cdsapi

OUT = "/LUSTRE/HOME/esteban/canyon-mx/data_raw/era5_wind_2020-04.nc"
# area = [North, West, South, East]; pad the GLORYS box (lon -117.95..-116.30, lat 29.8..32.5)
AREA = [33.0, -118.5, 29.50, -116.0]
DAYS = [f"{d:02d}" for d in range(1, 17)]      # 2020-04-01 .. 2020-04-16 (16 days, == OBC window)
HOURS = [f"{h:02d}:00" for h in range(24)]     # hourly -> averaged to daily means in step 11


def main():
    c = cdsapi.Client()
    c.retrieve(
        "reanalysis-era5-single-levels",
        {
            "product_type": ["reanalysis"],
            "variable": [
                "mean_eastward_turbulent_surface_stress",
                "mean_northward_turbulent_surface_stress",
            ],
            "year": ["2020"],
            "month": ["04"],
            "day": DAYS,
            "time": HOURS,
            "area": AREA,
            "data_format": "netcdf",
            "download_format": "unarchived",
        },
        OUT,
    )
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
