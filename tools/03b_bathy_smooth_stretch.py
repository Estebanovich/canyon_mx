#!/usr/bin/env python3
"""
Phase 1bis / domain enlargement — bathymetry for the STRETCHED grid.

Same conditioning method as 03_bathy_smooth.py (block-average GMRT -> land mask -> Shapiro
2dx passes -> selective Haney rx0 limiter), but on the NON-UNIFORM enlarged grid:
  * reads the real cell widths from input/delX.bin, input/delY.bin (metres) and the box
    origin from input/grid_meta.txt, building non-uniform cell EDGES in lon/lat;
  * uses the re-downloaded high-res bathy gmrt_ensenada_big.grd;
  * CLIPS depth to ZMAX = sum(delR) = 1815.8 m (vertical column cap; the SW-corner deep
    floor reaches ~2200 m but the model column stops at 1815.8 m -> flat deep floor there,
    far from the canyon, dynamically inert).

Run:  conda activate copernicus
      python verification/canyon_mx/tools/03b_bathy_smooth_stretch.py
"""
import os
import numpy as np
import netCDF4 as nc
from scipy.stats import binned_statistic_2d
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GMRT   = "/LUSTRE/HOME/esteban/batimetria_ensenada/gmrt_ensenada_big.grd"
GEBCO  = "/LUSTRE/HOME/esteban/canyon-mx/data_raw/GEBCO_2023.nc"   # global; fills cells S of GMRT coverage
EXP    = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
FIGDIR = "/LUSTRE/HOME/esteban/canyon-mx/docs/figs"

MIN_DEPTH = 20.0       # m, minimum wet-cell depth
ZMAX      = 1815.8     # m, vertical column depth = sum(delR) -> clip here
RMAX      = 0.20       # target max Haney rx0
N_SHAPIRO = 2
N_RLIMIT  = 400


def read_grid_meta():
    m = {}
    for line in open(f"{EXP}/input/grid_meta.txt"):
        if line.startswith("LON_W"):
            m["LON_W"], m["LON_E"], m["LAT_S"], m["LAT_N"] = map(float, line.split("=")[1].split())
        elif line.startswith("KMLON"):
            m["KMLON"], m["KMLAT"] = map(float, line.split("=")[1].split())
    dx = np.fromfile(f"{EXP}/input/delX.bin", dtype=">f4").astype("f8")   # metres
    dy = np.fromfile(f"{EXP}/input/delY.bin", dtype=">f4").astype("f8")
    return m, dx, dy


def load_gmrt():
    d = nc.Dataset(GMRT)
    xr = d.variables["x_range"][:]; yr = d.variables["y_range"][:]
    ncol, nrow = [int(v) for v in d.variables["dimension"][:]]
    z = np.array(d.variables["z"][:], dtype="f8").reshape(nrow, ncol)
    lon = np.linspace(xr[0], xr[1], ncol); lat = np.linspace(yr[1], yr[0], nrow)
    return lon, lat, z


def haney_rx0(h, wet):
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
    acc = np.zeros_like(h); cnt = np.zeros_like(h)
    for ax in (0, 1):
        for sh in (-1, 1):
            hn = np.roll(h, sh, axis=ax); wn = np.roll(wet, sh, axis=ax)
            acc += np.where(wn, hn, 0.0); cnt += wn.astype(float)
    avg = np.where(cnt > 0, acc / np.maximum(cnt, 1), h)
    out = (1 - frac) * h + frac * avg
    return np.where(wet, out, h)


def main():
    m, dx, dy = read_grid_meta()
    NX, NY = dx.size, dy.size
    # non-uniform cell EDGES in lon/lat (cartesian metres -> linear deg via constant km/deg)
    lon_e = m["LON_W"] + np.concatenate([[0], np.cumsum(dx)]) / 1e3 / m["KMLON"]
    lat_e = m["LAT_S"] + np.concatenate([[0], np.cumsum(dy)]) / 1e3 / m["KMLAT"]
    lon_c = 0.5 * (lon_e[:-1] + lon_e[1:]); lat_c = 0.5 * (lat_e[:-1] + lat_e[1:])
    print(f"stretched grid {NX}x{NY}; box lon[{lon_e[0]:.3f},{lon_e[-1]:.3f}] "
          f"lat[{lat_e[0]:.3f},{lat_e[-1]:.3f}]")

    lon, lat, z = load_gmrt()
    LON2, LAT2 = np.meshgrid(lon, lat)
    stat, _, _, _ = binned_statistic_2d(
        LON2.ravel(), LAT2.ravel(), z.ravel(), statistic="mean", bins=[lon_e, lat_e])
    elev = stat.T                                   # (NY, NX)

    # ---- fill cells outside GMRT coverage (the enlarged south) with global GEBCO ----
    miss = ~np.isfinite(elev)
    if miss.any():
        gd = nc.Dataset(GEBCO)
        glat = np.asarray(gd.variables["lat"][:]); glon = np.asarray(gd.variables["lon"][:])
        ila = np.where((glat >= lat_e[0]-0.1) & (glat <= lat_e[-1]+0.1))[0]
        ilo = np.where((glon >= lon_e[0]-0.1) & (glon <= lon_e[-1]+0.1))[0]
        gz = np.asarray(gd.variables["elevation"][ila[0]:ila[-1]+1, ilo[0]:ilo[-1]+1], dtype="f8")
        GLO, GLA = np.meshgrid(glon[ilo], glat[ila])
        gstat, _, _, _ = binned_statistic_2d(GLO.ravel(), GLA.ravel(), gz.ravel(),
                                             statistic="mean", bins=[lon_e, lat_e])
        elev = np.where(miss, gstat.T, elev)
        print(f"GEBCO-filled {int(miss.sum())} cells outside GMRT coverage (south extension)")

    wet = np.isfinite(elev) & (elev < 0)
    # ---- bathy cleanup for cg2d stability (combs/pools/spikes -> eta blow-up) ----
    from scipy import ndimage
    # 1) fill 1-cell dry gaps BETWEEN wet cells (jagged OPEN BOUNDARIES become a "comb"
    #    -> barotropic noise). Direct gap-fill (NOT binary_closing, which erodes domain edges);
    #    filled cells inherit the depth of the nearest existing wet cell (no shallow spikes).
    new = np.zeros_like(wet)
    for _ in range(3):
        gap = (~wet) & ((np.roll(wet, 1, 1) & np.roll(wet, -1, 1)) |
                        (np.roll(wet, 1, 0) & np.roll(wet, -1, 0)))
        if not gap.any():
            break
        idx = ndimage.distance_transform_edt(~wet, return_distances=False, return_indices=True)
        elev = np.where(gap, elev[tuple(idx)], elev)
        wet = wet | gap
        new |= gap
    # 2) keep only the largest connected ocean region (drop isolated pools)
    lab, nlab = ndimage.label(wet)
    if nlab > 1:
        big = 1 + int(np.argmax(ndimage.sum(np.ones_like(lab), lab, range(1, nlab + 1))))
        wet = (lab == big)
    # 3) remove 1-neighbour spikes (peninsulas)
    for _ in range(8):
        nb = sum(np.roll(wet, s, ax).astype(int) for ax in (0, 1) for s in (-1, 1))
        spikes = wet & (nb <= 1)
        if not spikes.any():
            break
        wet &= ~spikes
    print(f"bathy cleanup: {int(new.sum())} comb-gaps filled -> {int(wet.sum())} wet cells, 1 region")
    h = np.where(wet, -elev, 0.0)
    h[wet] = np.clip(h[wet], MIN_DEPTH, ZMAX)        # min wet depth + VERTICAL CLIP
    nclip = (wet & (-np.where(np.isfinite(elev), elev, 0) > ZMAX)).sum()
    print(f"ocean cells {wet.sum()} ({wet.mean()*100:.0f}%); clipped to {ZMAX:.0f} m: {nclip} cells")

    r0 = haney_rx0(h, wet)
    print(f"max depth {h[wet].max():.0f} m (raw deepest {-np.nanmin(elev):.0f} m)")
    print(f"rx0 BEFORE: max {r0[wet].max():.3f}, mean {r0[wet].mean():.3f}, "
          f"%>{RMAX}: {(r0[wet] > RMAX).mean()*100:.1f}%")

    h_raw = h.copy()
    for _ in range(N_SHAPIRO):
        h = smooth_masked(h, wet, frac=0.5)
        h[wet] = np.clip(h[wet], MIN_DEPTH, ZMAX)
    for it in range(N_RLIMIT):
        r = haney_rx0(h, wet)
        if r[wet].max() <= RMAX:
            break
        frac = np.clip((r - RMAX) / RMAX, 0.0, 1.0) * 0.5
        for ax in (0, 1):
            frac = np.fmax(frac, np.roll(frac, 1, axis=ax))
            frac = np.fmax(frac, np.roll(frac, -1, axis=ax))
        h = smooth_masked(h, wet, frac)
        h[wet] = np.clip(h[wet], MIN_DEPTH, ZMAX)
    r1 = haney_rx0(h, wet)
    print(f"rx0 AFTER ({it+1} iters, {N_SHAPIRO} shapiro): max {r1[wet].max():.3f}, "
          f"mean {r1[wet].mean():.3f}, %>{RMAX}: {(r1[wet] > RMAX).mean()*100:.1f}%")
    dvol = (h[wet].sum() - h_raw[wet].sum()) / h_raw[wet].sum()
    print(f"max depth after {h[wet].max():.0f} m; volume-proxy change {dvol*100:+.2f}%")

    bathy = np.where(wet, -h, 0.0).astype(">f4")
    bathy.tofile(f"{EXP}/input/bathy.bin")
    print(f"wrote {EXP}/input/bathy.bin  (NY,NX={NY},{NX}; {bathy.size*4} bytes)")

    with nc.Dataset(f"{EXP}/input/bathy.nc", "w") as o:
        o.createDimension("lat", NY); o.createDimension("lon", NX)
        o.createVariable("lon", "f8", ("lon",))[:] = lon_c
        o.createVariable("lat", "f8", ("lat",))[:] = lat_c
        v = o.createVariable("depth", "f4", ("lat", "lon")); v[:] = np.where(wet, h, 0.0)
        v.units = "m"; v.positive = "down"
        o.rx0_max = float(r1[wet].max()); o.zmax_clip = ZMAX

    os.makedirs(FIGDIR, exist_ok=True)
    LATM = 0.5 * (m["LAT_S"] + m["LAT_N"])
    hb_raw = np.ma.masked_where(~wet, h_raw); hb = np.ma.masked_where(~wet, h)
    fig, ax = plt.subplots(2, 2, figsize=(12, 9))
    for a, fld, ttl, cmap, vmax in [
        (ax[0, 0], hb_raw, "depth raw [m]", "viridis", None),
        (ax[0, 1], hb,     "depth smoothed+clipped [m]", "viridis", None),
        (ax[1, 0], np.ma.masked_where(~wet, r0), f"rx0 raw (max {r0[wet].max():.2f})", "hot_r", 0.6),
        (ax[1, 1], np.ma.masked_where(~wet, r1), f"rx0 final (max {r1[wet].max():.2f})", "hot_r", 0.6)]:
        pc = a.pcolormesh(lon_c, lat_c, fld, shading="auto", cmap=cmap, vmax=vmax)
        a.set_title(ttl); a.set_aspect(1 / np.cos(np.deg2rad(LATM)))
        fig.colorbar(pc, ax=a, shrink=0.85)
    fig.suptitle(f"canyon_mx enlarged bathy ({NX}x{NY}, clip {ZMAX:.0f} m)")
    fig.tight_layout(); fig.savefig(f"{FIGDIR}/03b_bathy_stretch.png", dpi=120)
    print(f"wrote {FIGDIR}/03b_bathy_stretch.png")


if __name__ == "__main__":
    main()
