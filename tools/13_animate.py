#!/usr/bin/env python3
"""
Animate the 16-day ERA5-forced canyon_mx run.

Three panels evolving over the 128 dumps (3-hourly): surface speed, SST, and vertical velocity
at rim depth (~175 m). A wind bar shows the near-canyon along-shore stress tau_y per day
(red=upwelling tau_y<0, blue=downwelling) so the canyon response can be read against the forcing.
Lazy per-frame I/O (reads only the needed levels via byte offsets) -> low memory.

Output: docs/figs/13_canyon_run.gif  (pillow writer; no ffmpeg needed)

Run:  conda activate copernicus
      python verification/canyon_mx/tools/13_animate.py
"""
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm
from matplotlib.animation import FuncAnimation, PillowWriter

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
OUT = "/LUSTRE/HOME/esteban/canyon-mx/docs/figs/13_canyon_run.gif"
NX, NY, Nr = 252, 192, 56
CANYON = dict(lon=(-117.10, -116.80), lat=(31.66, 31.90))
FPS, STRIDE = 10, 1                      # STRIDE=2 -> half the frames (smaller gif)


def grid():
    m = {}
    for l in open(f"{EXP}/input/grid_meta.txt"):
        if l.startswith("LON_W"):
            m["LON_W"], m["LON_E"], m["LAT_S"], m["LAT_N"] = map(float, l.split("=")[1].split())
        elif l.startswith("KMLON"):
            m["KMLON"], m["KMLAT"] = map(float, l.split("=")[1].split())
    dx = np.fromfile(f"{EXP}/input/delX.bin", ">f4"); dy = np.fromfile(f"{EXP}/input/delY.bin", ">f4")
    lon = m["LON_W"] + (np.cumsum(dx) - dx / 2) / 1e3 / m["KMLON"]
    lat = m["LAT_S"] + (np.cumsum(dy) - dy / 2) / 1e3 / m["KMLAT"]
    delz = np.array([float(v) for v in open(f"{EXP}/input/delZ_proposed.txt")
                     .read().splitlines()[-1].replace(",", " ").split()])
    return lon, lat, np.cumsum(delz) - delz / 2


def lvl(path, idx):
    """Read a single (NY,NX) level #idx from an mdsio .data file via byte offset."""
    return np.fromfile(path, ">f4", count=NY * NX, offset=idx * NY * NX * 4).reshape(NY, NX)


def main():
    lon, lat, zc = grid()
    bathy = np.fromfile(f"{EXP}/input/bathy.bin", ">f4").reshape(NY, NX)
    wet = bathy < 0
    krim = int(np.argmin(np.abs(zc - 175)))
    ext = [lon[0], lon[-1], lat[0], lat[-1]]
    topo = np.where(wet, -bathy, np.nan)

    states = sorted(glob.glob(f"{EXP}/run/diag_state.*.data"))[::STRIDE]
    vels = sorted(glob.glob(f"{EXP}/run/diag_vel.*.data"))[::STRIDE]
    iters = [int(f.split(".")[-2]) for f in states]
    days = [it * 30 / 86400.0 for it in iters]
    nfr = len(states)

    # near-canyon daily tau_y from windy.bin (16 daily records)
    ci = (lon >= CANYON["lon"][0]) & (lon <= CANYON["lon"][1])
    cj = (lat >= CANYON["lat"][0]) & (lat <= CANYON["lat"][1])
    wy = np.fromfile(f"{EXP}/input/windy.bin", ">f4").reshape(-1, NY, NX)
    tauy_day = np.array([np.nanmean(np.where(wet, wy[d], np.nan)[np.ix_(cj, ci)])
                         for d in range(wy.shape[0])])

    fig, axes = plt.subplots(1, 3, figsize=(15, 5.2), constrained_layout=True)
    # FIXED DISCRETE color levels (BoundaryNorm) -> colorbars are binned and identical every frame.
    panels = [("surface speed [m/s]", np.arange(0.0, 0.601, 0.05), "viridis", "speed"),
              ("SST [degC]", np.arange(12.0, 17.01, 0.5), "RdYlBu_r", "sst"),
              ("w @ rim 175 m [mm/s]", np.arange(-12.0, 12.01, 2.0), "seismic", "w")]
    ims = []
    for ax, (lab, levels, cmapname, key) in zip(axes, panels):
        cmap = plt.get_cmap(cmapname, len(levels) - 1)        # discrete colormap, one color per bin
        norm = BoundaryNorm(levels, ncolors=cmap.N, clip=True)
        im = ax.imshow(np.zeros((NY, NX)), origin="lower", extent=ext, aspect="auto",
                       cmap=cmap, norm=norm)
        ax.contour(topo, levels=[150, 200], colors="k", linewidths=0.5, extent=ext, origin="lower")
        ax.add_patch(plt.Rectangle((CANYON["lon"][0], CANYON["lat"][0]),
                     CANYON["lon"][1] - CANYON["lon"][0], CANYON["lat"][1] - CANYON["lat"][0],
                     fill=False, ec="lime", lw=1.5))
        ax.set_title(lab, fontsize=10)
        ax.set_xlabel("lon"); ax.set_ylabel("lat")
        fig.colorbar(im, ax=ax, shrink=0.8, boundaries=levels, ticks=levels[::2], spacing="uniform")
        ims.append(im)
    sup = fig.suptitle("", fontsize=12)

    def update(i):
        sf, vf, d = states[i], vels[i], days[i]
        U = lvl(vf, 0); V = lvl(vf, Nr)
        spd = np.sqrt(U ** 2 + V ** 2); spd[~wet] = np.nan
        sst = lvl(sf, 0); sst[~wet] = np.nan
        w = lvl(vf, 2 * Nr + krim) * 1e3; w[~wet] = np.nan
        ims[0].set_data(spd); ims[1].set_data(sst); ims[2].set_data(w)
        ty = tauy_day[min(int(d), len(tauy_day) - 1)]
        reg = "UPWELLING" if ty < -0.01 else ("downwelling" if ty > 0.01 else "neutral")
        sup.set_text(f"canyon_mx ERA5-forced run — day {d:4.1f} / 16   |   near-canyon "
                     f"tau_y = {ty:+.3f} N/m2  ({reg})")
        return ims + [sup]

    print(f"rendering {nfr} frames -> {OUT}")
    anim = FuncAnimation(fig, update, frames=nfr, blit=False)
    anim.save(OUT, writer=PillowWriter(fps=FPS))
    print(f"wrote {OUT}  ({nfr} frames, {FPS} fps)")


if __name__ == "__main__":
    main()
