#!/usr/bin/env python3
"""
Visualize the adjoint SENSITIVITY fields of the canyon_mx adjoint (Phase-5 Stage B).

The adjoint run writes adxx_<ctrl>.0000000000.data = the gradient of the cost function w.r.t. each
control at EVERY grid point (Nx*Ny*Nr, float64 big-endian). This is the spatial map of "where does
perturbing this control most change the cost" -- the real payoff of the adjoint (vs grdchk's point
values). Here: adxx_theta (d cost / d initial T) and adxx_diffkr (d cost / d kv).

For each control: (top) horizontal map at the most-sensitive level; (bottom) vertical section along
j = cost-row (30), with the canyon mouth/curtain and the cost point overlaid.

Run:  /home/esteban/.conda/envs/copernicus/bin/python verification/canyon_mx/tools/22_plot_adjoint_sensitivity.py
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
RUN = f"{EXP}/run_ad"
FIGDIR = "/LUSTRE/HOME/esteban/canyon-mx/docs/figs"
NX, NY, Nr = 252, 192, 56
JCOST = 30           # cost-function row (Fortran jLocOut=30 -> 0-based 29; use 29)
ICOST = 79           # 0-based of iLocOut=80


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


def read_adxx(name):
    return np.fromfile(f"{RUN}/{name}.0000000000.data", ">f8").reshape(Nr, NY, NX)


def geom_mouth():
    g = {}
    for l in open(f"{EXP}/input/canyon_geometry.txt"):
        if l.startswith("MOUTH_LON_LAT"):
            g["mouth"] = tuple(map(float, l.split("=")[1].split()))
    cur = [l.split() for l in open(f"{EXP}/input/canyon_geometry.txt") if l.startswith("PT ")]
    g["clon"] = np.array([float(p[2]) for p in cur]); g["clat"] = np.array([float(p[3]) for p in cur])
    return g


def main():
    lon, lat, zc = grid()
    bathy = np.fromfile(f"{EXP}/input/bathy.bin", ">f4").reshape(NY, NX); wet = bathy < 0
    g = geom_mouth()
    fields = [("adxx_theta", "d(cost)/d(initial T)  [cost / degC]"),
              ("adxx_diffkr", "d(cost)/d(kv)  [cost / (m2/s)]")]

    fig, axes = plt.subplots(2, 2, figsize=(15, 11), constrained_layout=True)
    for col, (name, label) in enumerate(fields):
        S = read_adxx(name)
        S = np.where(wet[None, :, :], S, np.nan)
        # most-sensitive level = max column |S| summed over domain
        kbest = int(np.nanargmax([np.nansum(np.abs(S[k])) for k in range(Nr)]))
        # robust scale (99th pct) so a few huge cells near the cost point don't wash out the pattern
        amp = np.nanpercentile(np.abs(S[kbest]), 99) or 1.0

        # (top) horizontal map at kbest
        a = axes[0, col]
        norm = TwoSlopeNorm(vcenter=0, vmin=-amp, vmax=amp)
        pm = a.pcolormesh(lon, lat, S[kbest], cmap="RdBu_r", norm=norm, shading="auto")
        fig.colorbar(pm, ax=a, label=label)
        a.contour(lon, lat, np.where(wet, -bathy, np.nan), levels=[150, 300, 600],
                  colors="k", linewidths=0.4)
        a.plot(g["clon"], g["clat"], "m-", lw=2)
        a.plot(g["mouth"][0], g["mouth"][1], "m*", ms=14, label="canyon mouth")
        a.plot(lon[ICOST], lat[JCOST - 1], "g^", ms=11, label="cost point")
        a.set_title(f"{name}: sensitivity map @ z={zc[kbest]:.0f} m", fontsize=10)
        a.set_xlabel("lon"); a.set_ylabel("lat"); a.legend(fontsize=8, loc="lower left")

        # (bottom) vertical section along the cost row
        b = axes[1, col]
        sec = S[:, JCOST - 1, :]
        amp2 = np.nanpercentile(np.abs(sec), 99) or 1.0
        norm2 = TwoSlopeNorm(vcenter=0, vmin=-amp2, vmax=amp2)
        pm2 = b.pcolormesh(lon, -zc, sec, cmap="RdBu_r", norm=norm2, shading="auto")
        fig.colorbar(pm2, ax=b, label=label)
        b.plot(lon, -np.where(wet[JCOST - 1], -bathy[JCOST - 1], np.nan), "k-", lw=0.8)
        b.axvline(lon[ICOST], color="g", ls="--", lw=1, label="cost column")
        b.set_ylim(-800, 0); b.set_xlim(lon[40], lon[-1])
        b.set_title(f"{name}: vertical section @ lat={lat[JCOST-1]:.2f}", fontsize=10)
        b.set_xlabel("lon"); b.set_ylabel("depth [m]"); b.legend(fontsize=8)

    fig.suptitle("canyon_mx adjoint sensitivity fields (Stage B, 10-step hydrostatic adjoint)",
                 fontsize=13)
    out = f"{FIGDIR}/22_adjoint_sensitivity.png"
    fig.savefig(out, dpi=125)
    print(f"wrote {out}")
    # quick stats
    for name, _ in fields:
        S = read_adxx(name)
        print(f"  {name}: max|grad| = {np.nanmax(np.abs(np.where(wet[None],S,np.nan))):.3e}")


if __name__ == "__main__":
    main()
