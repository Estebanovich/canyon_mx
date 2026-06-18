#!/usr/bin/env python3
"""
Build MITgcm native wind-stress forcing from ERA5 on the stretched canyon_mx grid.

Reads ERA5 hourly mean turbulent surface stress (metss/mntss, N/m2) from step 10, averages to
DAILY means (16 records, matching the GLORYS OBC window), interpolates onto the model cell grid
(input/delX.bin, delY.bin, grid_meta.txt -- same grid as 07b), and writes:
  input/windx.bin  zonal  wind stress tau_x  (16, NY, NX)  -> zonalWindFile
  input/windy.bin  merid  wind stress tau_y  (16, NY, NX)  -> meridWindFile
big-endian f4, fed via periodicExternalForcing (already set: period 86400 s, cycle 16 d).

Also inserts zonalWindFile/meridWindFile into input/data PARM05 (idempotent).

Sign: ERA5 eastward/northward surface stress = force on the ocean in +x/+y (N/m2), same
convention as MITgcm zonalWindFile/meridWindFile -> direct mapping (grid is lon/lat-aligned
Cartesian). Coast on EAST => upwelling-favorable wind is southward (tau_y < 0): offshore Ekman.

Run:  conda activate copernicus
      python verification/canyon_mx/tools/11_gendata_era5_wind.py
"""
import numpy as np
import xarray as xr
from scipy.interpolate import RegularGridInterpolator

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
ERA5 = "/LUSTRE/HOME/esteban/canyon-mx/data_raw/era5_wind_2020-04.nc"


def model_grid():
    m = {}
    for line in open(f"{EXP}/input/grid_meta.txt"):
        if line.startswith("LON_W"):
            m["LON_W"], m["LON_E"], m["LAT_S"], m["LAT_N"] = map(float, line.split("=")[1].split())
        elif line.startswith("KMLON"):
            m["KMLON"], m["KMLAT"] = map(float, line.split("=")[1].split())
    dx = np.fromfile(f"{EXP}/input/delX.bin", dtype=">f4").astype("f8")
    dy = np.fromfile(f"{EXP}/input/delY.bin", dtype=">f4").astype("f8")
    lon_c = m["LON_W"] + (np.cumsum(dx) - dx / 2.0) / 1e3 / m["KMLON"]
    lat_c = m["LAT_S"] + (np.cumsum(dy) - dy / 2.0) / 1e3 / m["KMLAT"]
    return lon_c, lat_c


def load_era5_daily():
    ds = xr.open_dataset(ERA5)
    # ERA5 stress vars vary by request: metss/mntss, avg_iews/avg_inss, iews/inss ...
    # pick by the long_name attribute (eastward / northward) for robustness.
    def pick(direction):
        for v in ds.data_vars:
            if direction in ds[v].attrs.get("long_name", "").lower():
                return v
        raise KeyError(f"no {direction} stress var in {list(ds.data_vars)}")
    vx = pick("eastward"); vy = pick("northward")
    tname = "valid_time" if "valid_time" in ds.coords else "time"
    taux = ds[vx]; tauy = ds[vy]
    # daily mean over the 16 days
    day = ds[tname].dt.floor("D")
    taux = taux.groupby(day).mean()
    tauy = tauy.groupby(day).mean()
    glon = ds.longitude.values
    glat = ds.latitude.values
    tx = taux.values  # (16, nlat, nlon)
    ty = tauy.values
    # ensure ascending lat for the interpolator
    if glat[0] > glat[-1]:
        glat = glat[::-1]; tx = tx[:, ::-1, :]; ty = ty[:, ::-1, :]
    return glon, glat, tx, ty


def main():
    lon_c, lat_c = model_grid()
    NX, NY = lon_c.size, lat_c.size
    glon, glat, tx, ty = load_era5_daily()
    nt = tx.shape[0]
    print(f"ERA5 daily means: {nt} records; box lon[{glon.min():.2f},{glon.max():.2f}] "
          f"lat[{glat.min():.2f},{glat.max():.2f}]")
    LON, LAT = np.meshgrid(lon_c, lat_c)
    pts = np.column_stack([LAT.ravel(), LON.ravel()])

    outx = np.empty((nt, NY, NX), dtype="f8")
    outy = np.empty((nt, NY, NX), dtype="f8")
    for t in range(nt):
        ix = RegularGridInterpolator((glat, glon), tx[t], bounds_error=False, fill_value=None)
        iy = RegularGridInterpolator((glat, glon), ty[t], bounds_error=False, fill_value=None)
        outx[t] = ix(pts).reshape(NY, NX)
        outy[t] = iy(pts).reshape(NY, NX)
    outx.astype(">f4").tofile(f"{EXP}/input/windx.bin")
    outy.astype(">f4").tofile(f"{EXP}/input/windy.bin")
    print(f"wrote input/windx.bin, input/windy.bin  ({nt}, {NY}, {NX})")
    print(f"  tau_x domain-mean {outx.mean():+.4f} N/m2  (range {outx.min():+.3f}..{outx.max():+.3f})")
    print(f"  tau_y domain-mean {outy.mean():+.4f} N/m2  (range {outy.min():+.3f}..{outy.max():+.3f})")
    fav = "UPWELLING-favorable (tau_y<0, offshore Ekman, coast on E)" if outy.mean() < 0 \
        else "DOWNWELLING-favorable (tau_y>0)"
    print(f"  -> window-mean wind is {fav}")

    # insert wind files into PARM05 of input/data (idempotent)
    data = open(f"{EXP}/input/data").read()
    if "zonalWindFile" not in data:
        data = data.replace(
            " bathyFile='bathy.bin',",
            " bathyFile='bathy.bin',\n zonalWindFile='windx.bin',\n meridWindFile='windy.bin',")
        open(f"{EXP}/input/data", "w").write(data)
        print("  inserted zonalWindFile/meridWindFile into input/data PARM05")
    else:
        print("  input/data already references wind files (left unchanged)")


if __name__ == "__main__":
    main()
