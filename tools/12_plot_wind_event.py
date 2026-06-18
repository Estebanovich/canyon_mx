#!/usr/bin/env python3
"""
Visualize the canyon upwelling response to the ERA5 wind event (days 12-15).

Compares a PRE-event time (~day 4, neutral wind) vs the UPWELLING-event peak (~day 14.5,
tau_y ~ -0.08) with 3 fields each: surface speed, SST, and vertical velocity at rim depth
(~175 m). The canyon footprint is boxed. Confirms the wind event drives enhanced upwelling
(w>0) and SST cooling channeled through the canyon.

Run:  conda activate copernicus
      python verification/canyon_mx/tools/12_plot_wind_event.py
"""
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
FIGDIR = "/LUSTRE/HOME/esteban/canyon-mx/docs/figs"
NX, NY, Nr = 252, 192, 56
CANYON = dict(lon=(-117.10, -116.80), lat=(31.66, 31.90))   # canyon footprint box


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


def dump_at(prefix, day):
    it = int(round(day * 86400 / 30.0))
    files = sorted(glob.glob(f"{EXP}/run/{prefix}.*.data"))
    iters = [int(f.split(".")[-2]) for f in files]
    k = int(np.argmin(np.abs(np.array(iters) - it)))
    return files[k], iters[k] * 30 / 86400.0


def main():
    lon, lat, zc = grid()
    bathy = np.fromfile(f"{EXP}/input/bathy.bin", ">f4").reshape(NY, NX)
    wet = bathy < 0
    krim = int(np.argmin(np.abs(zc - 175)))
    ext = [lon[0], lon[-1], lat[0], lat[-1]]

    def load(day):
        sf, dsd = dump_at("diag_state", day)
        vf, dvd = dump_at("diag_vel", day)
        st = np.fromfile(sf, ">f4").reshape(2 * Nr, NY, NX)
        ve = np.fromfile(vf, ">f4").reshape(3 * Nr, NY, NX)
        sst = st[0].copy(); sst[~wet] = np.nan
        U, V, W = ve[:Nr], ve[Nr:2 * Nr], ve[2 * Nr:]
        spd = np.sqrt(U[0] ** 2 + V[0] ** 2); spd[~wet] = np.nan
        w = W[krim].copy() * 1e3; w[~wet] = np.nan          # mm/s
        return dvd, sst, spd, w

    d_pre = load(4.0)
    d_evt = load(14.5)

    fig, axes = plt.subplots(2, 3, figsize=(15, 9), constrained_layout=True)
    rows = [("PRE-event  day %.1f (neutral wind)", d_pre),
            ("UPWELLING event  day %.1f (tau_y~-0.08)", d_evt)]
    cols = [("surface speed [m/s]", 1, "speed", 0, 0.6, "viridis"),
            ("SST [degC]", 2, "sst", 12, 17, "RdYlBu_r"),
            ("w @ rim 175 m [mm/s]", 3, "w", -15, 15, "seismic")]
    for r, (title, (day, sst, spd, w)) in enumerate(rows):
        fields = {"speed": spd, "sst": sst, "w": w}
        for c, (lab, _, key, vmin, vmax, cmap) in enumerate(cols):
            ax = axes[r, c]
            im = ax.imshow(fields[key], origin="lower", extent=ext, aspect="auto",
                           vmin=vmin, vmax=vmax, cmap=cmap)
            ax.contour(np.where(wet, -bathy, np.nan), levels=[150, 200], colors="k",
                       linewidths=0.5, extent=ext, origin="lower")
            ax.add_patch(plt.Rectangle((CANYON["lon"][0], CANYON["lat"][0]),
                         CANYON["lon"][1] - CANYON["lon"][0], CANYON["lat"][1] - CANYON["lat"][0],
                         fill=False, ec="lime", lw=1.5))
            ax.set_title(f"{title % day}\n{lab}", fontsize=9)
            fig.colorbar(im, ax=ax, shrink=0.8)
    fig.suptitle("canyon_mx — ERA5 wind-driven upwelling event (16-day run); green box = canyon; "
                 "black = 150/200 m isobaths", fontsize=11)
    out = f"{FIGDIR}/12_wind_event.png"
    fig.savefig(out, dpi=120)
    print(f"wrote {out}")

    # quantitative: canyon-box upwelling at rim depth, pre vs event
    ci = (lon >= CANYON["lon"][0]) & (lon <= CANYON["lon"][1])
    cj = (lat >= CANYON["lat"][0]) & (lat <= CANYON["lat"][1])
    def canyon_w(w):
        sub = w[np.ix_(cj, ci)]
        return np.nanmax(sub), np.nanmean(sub[sub > 0]) if np.isfinite(sub).any() else np.nan
    for name, (day, sst, spd, w) in [("PRE day4", d_pre), ("EVENT day14.5", d_evt)]:
        wmax, wup = canyon_w(w)
        sstc = np.nanmean(sst[np.ix_(cj, ci)])
        print(f"  {name:14s}: canyon w@rim max {wmax:5.1f} mm/s, mean upward {wup:4.1f} mm/s, "
              f"canyon SST {sstc:.2f} C")


if __name__ == "__main__":
    main()
