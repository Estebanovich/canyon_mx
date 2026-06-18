#!/usr/bin/env python3
"""
Domain-enlargement boundary study — compare OBC sponge configurations.

Plots day-2 surface |vel| for 4 runs saved in ../cmp/ (REF=current sponge-15, thin=sponge-6
softer, nosponge=prescribe-only, orlanski=radiation+sponge-6), to judge which minimises the
boundary artefact (the straight discontinuity at the sponge inner edge + the wide
GLORYS-imposed band). Marks the sponge inner edge and canyon axis.

Run:  conda activate copernicus
      python verification/canyon_mx/tools/08_compare_obc.py
"""
import numpy as np, glob, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
CMP = f"{EXP}/cmp"; NX, NY, NR = 252, 192, 43


def grid():
    m = {}
    for L in open(f"{EXP}/input/grid_meta.txt"):
        if L.startswith("LON_W"): m["LON_W"], m["LON_E"], m["LAT_S"], m["LAT_N"] = map(float, L.split("=")[1].split())
        if L.startswith("KMLON"): m["KMLON"], m["KMLAT"] = map(float, L.split("=")[1].split())
    dx = np.fromfile(f"{EXP}/input/delX.bin", dtype=">f4"); dy = np.fromfile(f"{EXP}/input/delY.bin", dtype=">f4")
    lon = m["LON_W"] + (np.cumsum(dx) - dx / 2) / 1e3 / m["KMLON"]
    lat = m["LAT_S"] + (np.cumsum(dy) - dy / 2) / 1e3 / m["KMLAT"]
    return lon, lat


def main():
    lon, lat = grid()
    b = np.fromfile(f"{EXP}/input/bathy.bin", dtype=">f4").reshape(NY, NX); wet = b < 0
    cfgs = [("REF (sponge 15 ~22km)", "vel_REF.data", 15),
            ("thin (sponge 6 ~8km, soft)", "vel_thin.data", 6),
            ("no sponge (prescribe only)", "vel_nosponge.data", 0),
            ("Orlanski + sponge 6", "vel_orlanski.data", 6)]
    fig, ax = plt.subplots(2, 2, figsize=(13, 11))
    for a, (ttl, fn, sp) in zip(ax.ravel(), cfgs):
        files = glob.glob(f"{CMP}/{fn}")
        if not files:
            a.set_title(f"{ttl}\n(missing)"); continue
        v = np.fromfile(files[0], dtype=">f4").reshape(3 * NR, NY, NX)
        spd = np.ma.masked_where(~wet, np.sqrt(v[0] ** 2 + v[NR] ** 2))
        pc = a.pcolormesh(lon, lat, spd, cmap="magma", shading="auto", vmax=0.4)
        fig.colorbar(pc, ax=a, shrink=0.8, label="|vel| m/s")
        if sp:
            a.axvline(lon[sp], c="cyan", ls="--", lw=.8); a.axhline(lat[sp], c="cyan", ls="--", lw=.8)
            a.axhline(lat[NY - 1 - sp], c="cyan", ls="--", lw=.8)
        a.plot(-117.148, 31.762, "c*", ms=12)
        a.contour(lon, lat, b, levels=[-200, -150], colors="w", linewidths=.3)
        a.set_aspect(1 / np.cos(np.deg2rad(31.78))); a.set_title(ttl)
    fig.suptitle("canyon_mx — OBC sponge comparison (day-2 surface speed)")
    fig.tight_layout(); fig.savefig(f"/LUSTRE/HOME/esteban/canyon-mx/docs/figs/08_obc_compare.png", dpi=120)
    print("wrote docs/figs/08_obc_compare.png")

    # quantitative: boundary-margin vs interior speed contrast, and gradient at sponge edge
    for ttl, fn, sp in cfgs:
        files = glob.glob(f"{CMP}/{fn}")
        if not files: continue
        v = np.fromfile(files[0], dtype=">f4").reshape(3 * NR, NY, NX)
        spd = np.sqrt(v[0] ** 2 + v[NR] ** 2)
        # discontinuity proxy: max |d(speed)/di| across the W sponge inner edge band (cols sp-2..sp+2)
        col = sp if sp else 8
        jump = np.nanmax(np.abs(np.diff(spd[:, max(col - 3, 1):col + 3], axis=1))) if col else np.nan
        interior = np.nanmean(spd[wet])
        print(f"  {ttl:32s} interior mean|vel| {interior:.3f}  W-edge max d|vel|/cell {jump:.3f}")


if __name__ == "__main__":
    main()
