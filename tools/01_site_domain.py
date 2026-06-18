#!/usr/bin/env python3
"""
Phase 1 / Task 1.1 Step 2 — crop the GMRT bathymetry to the canyon_mx model domain.

Site: Todos Santos Canyon, off Ensenada (Baja California, Pacific).
Coast is on the EAST (land), open ocean deepens to the WEST -> eastern-boundary setup
with open boundaries on N, S, W (placed over the slope, away from the canyon rim).

Reads the native ~50 m GMRT grid, crops to the chosen bounding box, reports depth
statistics, and writes a cropped NetCDF (gitignored) + a domain map PNG for the record.
The interpolation to the actual model grid happens in Phase 2 (gendata).

Run:  conda activate copernicus
      python verification/canyon_mx/tools/01_site_domain.py
"""
import os
import numpy as np
import netCDF4 as nc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GMRT   = "/LUSTRE/HOME/esteban/batimetria_ensenada/gmrt_ensenada.grd"
OUT_NC = "/LUSTRE/HOME/esteban/canyon-mx/data_raw/bathy_site.nc"
OUT_FIG = "/LUSTRE/HOME/esteban/canyon-mx/docs/figs/01_domain_bathy.png"

# Model-domain bounding box (trimmed inside the GMRT footprint so the open boundaries
# sit over the slope/deep water, not on the canyon rim). Finalised in 01_site_decision.md.
LON = (-117.30, -116.58)   # west (open) ... east (coast)
LAT = ( 31.57,   32.00)


def load_gmrt(path):
    d = nc.Dataset(path)
    xr = d.variables["x_range"][:]
    yr = d.variables["y_range"][:]
    ncol, nrow = [int(v) for v in d.variables["dimension"][:]]
    z = np.array(d.variables["z"][:], dtype="f8").reshape(nrow, ncol)  # row 0 = north
    lon = np.linspace(xr[0], xr[1], ncol)
    lat = np.linspace(yr[1], yr[0], nrow)   # descending (north -> south)
    return lon, lat, z


def main():
    lon, lat, z = load_gmrt(GMRT)
    # crop
    ix = (lon >= LON[0]) & (lon <= LON[1])
    iy = (lat >= LAT[0]) & (lat <= LAT[1])
    lon_c, lat_c = lon[ix], lat[iy]
    zc = z[np.ix_(iy, ix)]
    ocean = zc < 0

    print(f"GMRT cropped to lon {LON} lat {LAT}")
    print(f"  shape (nlat,nlon) = {zc.shape}")
    print(f"  approx extent: {(LON[1]-LON[0])*111.32*np.cos(np.deg2rad(np.mean(LAT))):.1f} km E-W"
          f" x {(LAT[1]-LAT[0])*110.54:.1f} km N-S")
    print(f"  depth range: {np.nanmin(zc):.1f} .. {np.nanmax(zc):.1f} m")
    print(f"  ocean fraction: {ocean.mean():.2f}")
    print(f"  max ocean depth (canyon): {-np.nanmin(zc):.0f} m")

    # write cropped netcdf (north->south kept; depth positive-down convention deferred to gendata)
    os.makedirs(os.path.dirname(OUT_NC), exist_ok=True)
    with nc.Dataset(OUT_NC, "w") as o:
        o.createDimension("lat", lat_c.size)
        o.createDimension("lon", lon_c.size)
        o.createVariable("lat", "f8", ("lat",))[:] = lat_c
        o.createVariable("lon", "f8", ("lon",))[:] = lon_c
        ev = o.createVariable("elevation", "f4", ("lat", "lon"), zlib=True)
        ev[:] = zc.astype("f4")
        ev.units = "m"; ev.long_name = "GMRT elevation (negative down)"
        o.source = "GMRT cropped for canyon_mx (Todos Santos Canyon)"
    print(f"  wrote {OUT_NC}")

    # figure
    os.makedirs(os.path.dirname(OUT_FIG), exist_ok=True)
    fig, ax = plt.subplots(figsize=(7, 5.5))
    zm = np.ma.masked_where(zc >= 0, zc)
    pc = ax.pcolormesh(lon_c, lat_c, zm, shading="auto", cmap="viridis")
    ax.contour(lon_c, lat_c, zc, levels=[-1000, -500, -200, -100, -50],
               colors="k", linewidths=0.4)
    ax.contour(lon_c, lat_c, zc, levels=[0], colors="saddlebrown", linewidths=1.0)
    ax.set_aspect(1.0 / np.cos(np.deg2rad(np.mean(LAT))))
    ax.set_xlabel("lon"); ax.set_ylabel("lat")
    ax.set_title("canyon_mx domain — Todos Santos Canyon (GMRT)")
    fig.colorbar(pc, ax=ax, label="depth [m]")
    fig.tight_layout(); fig.savefig(OUT_FIG, dpi=130)
    print(f"  wrote {OUT_FIG}")


if __name__ == "__main__":
    main()
