#!/usr/bin/env python3
"""
Phase 2 / Task 2.1 Step 1 — interpolate GMRT to the model grid and CONDITION the
bathymetry for numerical stability (smoothing of sharp topography).

Why: sharp, grid-scale topography drives spurious pressure-gradient / vertical-velocity
noise and CFL trouble. The standard control is the Haney/rx0 slope factor
    rx0 = |h2 - h1| / (h2 + h1)        (h = positive depth, adjacent wet cells)
with the well-established stability target  max(rx0) <~ 0.2 .  MITgcm is z-level with
partial ("shaved") cells, so it tolerates steeper slopes than sigma models, but removing
2*dx roughness and taming near-vertical canyon walls still improves stability.

Pipeline:
  1. build the model grid (Nx=240, Ny=160, dx=dy=0.30 km, spherical-polar lon/lat);
  2. conservative block-average of native ~50 m GMRT onto model cells;
  3. land mask (elev >= 0) -> 0; clamp minimum wet depth;
  4. Shapiro passes to kill 2*dx noise;
  5. SELECTIVE rx0 limiter: smooth only where rx0 > rmax (preserve canyon where OK);
  6. report rx0 before/after; write MITgcm bathy.bin (float32 big-endian, ocean NEGATIVE)
     + a NetCDF + before/after figures.

Run:  conda activate copernicus
      python verification/canyon_mx/tools/03_bathy_smooth.py
"""
import os
import numpy as np
import netCDF4 as nc
from scipy.stats import binned_statistic_2d
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GMRT   = "/LUSTRE/HOME/esteban/batimetria_ensenada/gmrt_ensenada.grd"
EXP    = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
FIGDIR = "/LUSTRE/HOME/esteban/canyon-mx/docs/figs"

# ---- model grid (from Phase-1 decision) ------------------------------------------------
NX, NY = 240, 160
LAT_C  = 31.783                         # domain-centre latitude for the dx->deg conversion
DLON   = 0.300 / (111.320 * np.cos(np.deg2rad(LAT_C)))   # ~0.003171 deg  (~300 m)
DLAT   = 0.300 / 110.540                                 # ~0.002714 deg  (~300 m)
LON0   = -116.58 - NX * DLON            # west edge  (east edge anchored at the coast)
LAT0   =  31.566                        # south edge
# ---- conditioning parameters -----------------------------------------------------------
MIN_DEPTH = 20.0      # m, minimum wet-cell depth (avoid 1-cell columns near coast)
RMAX      = 0.20      # target max Haney rx0
N_SHAPIRO = 2         # global 2*dx-noise passes
N_RLIMIT  = 400       # max selective-smoothing iterations


def load_gmrt():
    d = nc.Dataset(GMRT)
    xr = d.variables["x_range"][:]; yr = d.variables["y_range"][:]
    ncol, nrow = [int(v) for v in d.variables["dimension"][:]]
    z = np.array(d.variables["z"][:], dtype="f8").reshape(nrow, ncol)  # row0=north
    lon = np.linspace(xr[0], xr[1], ncol); lat = np.linspace(yr[1], yr[0], nrow)
    return lon, lat, z


def block_average(lon, lat, z):
    """Conservative block-mean of native elevation onto the model cells."""
    lon_e = LON0 + np.arange(NX + 1) * DLON
    lat_e = LAT0 + np.arange(NY + 1) * DLAT
    LON2, LAT2 = np.meshgrid(lon, lat)
    stat, _, _, _ = binned_statistic_2d(
        LON2.ravel(), LAT2.ravel(), z.ravel(), statistic="mean", bins=[lon_e, lat_e])
    elev = stat.T                       # -> (NY, NX)
    lon_c = 0.5 * (lon_e[:-1] + lon_e[1:]); lat_c = 0.5 * (lat_e[:-1] + lat_e[1:])
    return lon_c, lat_c, elev


def haney_rx0(h, wet):
    """rx0 per cell = max |dh|/(h+h') over its 4 wet neighbours (h = positive depth)."""
    r = np.zeros_like(h)
    for ax in (0, 1):
        for sh in (-1, 1):
            hn = np.roll(h, sh, axis=ax); wn = np.roll(wet, sh, axis=ax)
            both = wet & wn
            denom = np.where(both, h + hn, np.nan)
            rr = np.abs(h - hn) / denom
            r = np.fmax(r, np.where(both, rr, 0.0))
    return r


def smooth_masked(h, wet, frac):
    """One masked 4-neighbour averaging pass, blended by per-cell weight `frac` (0..1)."""
    acc = np.zeros_like(h); cnt = np.zeros_like(h)
    for ax in (0, 1):
        for sh in (-1, 1):
            hn = np.roll(h, sh, axis=ax); wn = np.roll(wet, sh, axis=ax)
            acc += np.where(wn, hn, 0.0); cnt += wn.astype(float)
    avg = np.where(cnt > 0, acc / np.maximum(cnt, 1), h)
    out = (1 - frac) * h + frac * avg
    return np.where(wet, out, h)


def main():
    lon, lat, z = load_gmrt()
    lon_c, lat_c, elev = block_average(lon, lat, z)

    # depth (positive down), land mask
    wet = elev < 0
    h = np.where(wet, -elev, 0.0)
    h[wet] = np.clip(h[wet], MIN_DEPTH, None)
    # drop any wet cell whose block-mean fell on land-dominated bins (nan -> land)
    nanmask = ~np.isfinite(elev)
    wet &= ~nanmask; h[nanmask] = 0.0

    r0 = haney_rx0(h, wet)
    print(f"model grid {NX}x{NY}, dx~{DLON*111.32*np.cos(np.deg2rad(LAT_C))*1e3:.0f} m "
          f"x {DLAT*110.54*1e3:.0f} m; ocean cells {wet.sum()} ({wet.mean()*100:.0f}%)")
    print(f"max depth {h[wet].max():.0f} m")
    print(f"rx0 BEFORE: max {r0[wet].max():.3f}, mean {r0[wet].mean():.3f}, "
          f"%cells>{RMAX}: {(r0[wet] > RMAX).mean()*100:.1f}%")

    h_raw = h.copy()
    # 1) global Shapiro-like passes (kill 2*dx noise everywhere, gentle)
    for _ in range(N_SHAPIRO):
        h = smooth_masked(h, wet, frac=0.5)
        h[wet] = np.clip(h[wet], MIN_DEPTH, None)
    # 2) selective rx0 limiter: smooth only where (and near where) rx0 > RMAX
    for it in range(N_RLIMIT):
        r = haney_rx0(h, wet)
        if r[wet].max() <= RMAX:
            break
        # blend weight ramps from 0 at RMAX to ~0.5 well above it; dilate to neighbours
        frac = np.clip((r - RMAX) / RMAX, 0.0, 1.0) * 0.5
        for ax in (0, 1):                       # dilate the smoothing region by 1 cell
            frac = np.fmax(frac, np.roll(frac, 1, axis=ax))
            frac = np.fmax(frac, np.roll(frac, -1, axis=ax))
        h = smooth_masked(h, wet, frac)
        h[wet] = np.clip(h[wet], MIN_DEPTH, None)
    r1 = haney_rx0(h, wet)
    print(f"rx0 AFTER ({it+1} limiter iters, {N_SHAPIRO} shapiro): "
          f"max {r1[wet].max():.3f}, mean {r1[wet].mean():.3f}, "
          f"%cells>{RMAX}: {(r1[wet] > RMAX).mean()*100:.1f}%")
    dvol = (h[wet].sum() - h_raw[wet].sum()) / h_raw[wet].sum()
    print(f"max depth after {h[wet].max():.0f} m; total-depth (volume proxy) change {dvol*100:+.2f}%")

    # MITgcm bathy: ocean NEGATIVE, land 0; float32 big-endian
    bathy = np.where(wet, -h, 0.0).astype(">f4")
    os.makedirs(f"{EXP}/input", exist_ok=True)
    bathy.tofile(f"{EXP}/input/bathy.bin")
    print(f"wrote {EXP}/input/bathy.bin  ({bathy.shape} = NY,NX; "
          f"{bathy.size*4} bytes = {NX}*{NY}*4)")

    # also a NetCDF for inspection + grid params for Phase-2 namelists
    with nc.Dataset(f"{EXP}/input/bathy.nc", "w") as o:
        o.createDimension("lat", NY); o.createDimension("lon", NX)
        o.createVariable("lon", "f8", ("lon",))[:] = lon_c
        o.createVariable("lat", "f8", ("lat",))[:] = lat_c
        v = o.createVariable("depth", "f4", ("lat", "lon")); v[:] = np.where(wet, h, 0.0)
        v.units = "m"; v.positive = "down"
        o.rx0_max = float(r1[wet].max()); o.rx0_max_before = float(r0[wet].max())
    with open(f"{EXP}/input/grid_params.txt", "w") as g:
        g.write("# canyon_mx model grid (spherical-polar) for data/PARM04\n")
        g.write(f"Nx {NX}\nNy {NY}\n")
        g.write(f"delX_deg {DLON:.6f}\ndelY_deg {DLAT:.6f}\n")
        g.write(f"xgOrigin {LON0:.6f}\nygOrigin {LAT0:.6f}\n")
        g.write(f"# dx~dy~300 m at lat {LAT_C}; deltaT 30 s; Nr 43 (delZ_proposed.txt)\n")
    print(f"wrote {EXP}/input/bathy.nc and grid_params.txt")

    # figures: raw vs smoothed depth, rx0 before/after, canyon cross-section
    os.makedirs(FIGDIR, exist_ok=True)
    hb_raw = np.ma.masked_where(~wet, h_raw); hb = np.ma.masked_where(~wet, h)
    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    for a, fld, ttl, cmap, vmax in [
        (ax[0, 0], hb_raw, "depth raw [m]", "viridis", None),
        (ax[0, 1], hb,     "depth smoothed [m]", "viridis", None),
        (ax[1, 0], np.ma.masked_where(~wet, r0), f"rx0 raw (max {r0[wet].max():.2f})", "hot_r", 0.6),
        (ax[1, 1], np.ma.masked_where(~wet, r1), f"rx0 smoothed (max {r1[wet].max():.2f})", "hot_r", 0.6)]:
        pc = a.pcolormesh(lon_c, lat_c, fld, shading="auto", cmap=cmap, vmax=vmax)
        a.set_title(ttl); a.set_aspect(1 / np.cos(np.deg2rad(LAT_C)))
        fig.colorbar(pc, ax=a, shrink=0.85)
    fig.suptitle("canyon_mx bathymetry conditioning")
    fig.tight_layout(); fig.savefig(f"{FIGDIR}/03_bathy_smoothing.png", dpi=120)

    # canyon cross-section (N-S) through the steepest column, raw vs smoothed
    jcol = np.unravel_index(np.argmax(r0 * wet), r0.shape)[1]
    fig2, a2 = plt.subplots(figsize=(7, 4))
    a2.plot(lat_c, -h_raw[:, jcol], "0.6", lw=1, label="raw")
    a2.plot(lat_c, -h[:, jcol], "C0", lw=1.6, label="smoothed")
    a2.set_xlabel("lat"); a2.set_ylabel("z [m]")
    a2.set_title(f"cross-canyon section at lon {lon_c[jcol]:.3f}"); a2.legend()
    fig2.tight_layout(); fig2.savefig(f"{FIGDIR}/03_bathy_section.png", dpi=120)
    print(f"wrote figures to {FIGDIR}/03_bathy_smoothing.png and 03_bathy_section.png")


if __name__ == "__main__":
    main()
