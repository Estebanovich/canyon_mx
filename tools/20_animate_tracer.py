#!/usr/bin/env python3
"""
Animate the passive tracer over the 16-day ERA5-forced canyon_mx run (Phase-4/5 visual).

Two panels over the 3-hourly dumps:
  (a) tracer VERTICAL SECTION along the canyon axis (the axis-aligned transect through the mouth from
      tools/18) -- depth vs along-axis distance; shows deep high-C water drawn up the canyon during
      the upwelling event (C = z/H, 0 surface -> 1 bottom, so rising C-isolines = upwelling).
  (b) tracer HORIZONTAL MAP at rim depth (~175 m) with the canyon mouth + flux curtain overlaid;
      shows the onshore intrusion of deep tracer over the canyon.
A wind read-out (near-canyon tau_y/day) in the title tags upwelling vs downwelling forcing.
Lazy per-frame I/O. Output: docs/figs/20_tracer_run.gif (pillow writer; no ffmpeg).

Run:  /home/esteban/.conda/envs/copernicus/bin/python verification/canyon_mx/tools/20_animate_tracer.py
"""
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm
from matplotlib.animation import FuncAnimation, PillowWriter

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
OUT = "/LUSTRE/HOME/esteban/canyon-mx/docs/figs/20_tracer_run.gif"
NX, NY, Nr = 252, 192, 56
CANYON = dict(lon=(-117.10, -116.80), lat=(31.66, 31.90))
FPS, STRIDE = 9, 2                       # STRIDE=2 -> ~64 frames, email-friendly gif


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
    return m, lon, lat, np.cumsum(delz) - delz / 2


def geometry():
    g = {}
    for l in open(f"{EXP}/input/canyon_geometry.txt"):
        if l.startswith("MOUTH_LON_LAT"):
            g["mouth"] = tuple(map(float, l.split("=")[1].split()))
        elif l.startswith("ONSHORE_NORMAL"):
            g["n"] = np.array(list(map(float, l.split("=")[1].split()[:2])))
        elif l.startswith("CURTAIN_HALFWIDTH_KM"):
            g["hw"] = float(l.split("=")[1])
    cur = [l.split() for l in open(f"{EXP}/input/canyon_geometry.txt") if l.startswith("PT ")]
    g["clon"] = np.array([float(p[2]) for p in cur]); g["clat"] = np.array([float(p[3]) for p in cur])
    return g


def trac_full(path):
    return np.fromfile(path, ">f4", count=Nr * NY * NX).astype("f8").reshape(Nr, NY, NX)


def bilin(F3, fi, fj):
    i0 = np.clip(fi.astype(int), 0, NX - 2); j0 = np.clip(fj.astype(int), 0, NY - 2)
    a = fi - i0; b = fj - j0
    return ((1-a)*(1-b)*F3[:, j0, i0] + a*(1-b)*F3[:, j0, i0+1]
            + (1-a)*b*F3[:, j0+1, i0] + a*b*F3[:, j0+1, i0+1])


def main():
    m, lon, lat, zc = grid()
    g = geometry()
    bathy = np.fromfile(f"{EXP}/input/bathy.bin", ">f4").reshape(NY, NX)
    wet = bathy < 0
    krim = int(np.argmin(np.abs(zc - 175)))
    ext = [lon[0], lon[-1], lat[0], lat[-1]]
    topo = np.where(wet, -bathy, np.nan)

    # along-axis transect (+ = onshore), fractional model i,j, and model seabed depth
    t_km = np.linspace(-12, 10, 120)
    nx_, ny_ = g["n"]
    alon = g["mouth"][0] + nx_ * t_km / m["KMLON"]
    alat = g["mouth"][1] + ny_ * t_km / m["KMLAT"]
    afi = np.interp(alon, lon, np.arange(NX)); afj = np.interp(alat, lat, np.arange(NY))
    Dax = bilin(np.where(wet, -bathy, np.nan)[None], afi, afj)[0]   # seabed depth along axis
    below = zc[:, None] > Dax[None, :]                              # mask below seabed

    states = sorted(glob.glob(f"{EXP}/run/diag_state.*.data"))      # for tau_y day index only
    tracs = sorted(glob.glob(f"{EXP}/run/diag_trac.*.data"))[::STRIDE]
    iters = [int(f.split(".")[-2]) for f in tracs]
    days = [it * 30 / 86400.0 for it in iters]
    nfr = len(tracs)

    ci = (lon >= CANYON["lon"][0]) & (lon <= CANYON["lon"][1])
    cj = (lat >= CANYON["lat"][0]) & (lat <= CANYON["lat"][1])
    wy = np.fromfile(f"{EXP}/input/windy.bin", ">f4").reshape(-1, NY, NX)
    tauy_day = np.array([np.nanmean(np.where(wet, wy[d], np.nan)[np.ix_(cj, ci)])
                         for d in range(wy.shape[0])])

    fig, (axS, axM) = plt.subplots(1, 2, figsize=(13.5, 5.4), constrained_layout=True)
    levels = np.arange(0.0, 1.001, 0.05)
    cmap = plt.get_cmap("turbo", len(levels) - 1)
    norm = BoundaryNorm(levels, ncolors=cmap.N, clip=True)

    # (a) section: pcolormesh of C(depth, along-axis)
    secZ = np.zeros((Nr, len(t_km)))
    pcS = axS.pcolormesh(t_km, -zc, np.where(below, np.nan, secZ), cmap=cmap, norm=norm, shading="nearest")
    axS.plot(t_km, -Dax, "k-", lw=1.2)                      # seabed
    axS.fill_between(t_km, -Dax, -2000, color="0.75")       # below-seabed fill
    axS.axvline(0, color="m", ls="--", lw=1.2, label="mouth")
    axS.set_ylim(-650, 0); axS.set_xlim(t_km[0], t_km[-1])
    axS.set_xlabel("along-axis distance [km]  (+ = onshore / up-canyon)")
    axS.set_ylabel("depth [m]"); axS.legend(fontsize=8, loc="lower right")
    axS.set_title("tracer section along the canyon axis", fontsize=10)
    fig.colorbar(pcS, ax=axS, shrink=0.85, boundaries=levels, ticks=levels[::2], label="tracer C")

    # (b) rim-depth map
    imM = axM.imshow(np.zeros((NY, NX)), origin="lower", extent=ext, aspect="auto", cmap=cmap, norm=norm)
    axM.contour(topo, levels=[150, 200], colors="k", linewidths=0.5, extent=ext, origin="lower")
    axM.plot(g["clon"], g["clat"], "m-", lw=2.0)
    axM.plot(g["mouth"][0], g["mouth"][1], "m*", ms=14)
    axM.set_xlim(-117.2, -116.6); axM.set_ylim(31.5, 32.0)
    axM.set_xlabel("lon"); axM.set_ylabel("lat")
    axM.set_title(f"tracer @ rim {zc[krim]:.0f} m + curtain", fontsize=10)
    fig.colorbar(imM, ax=axM, shrink=0.85, boundaries=levels, ticks=levels[::2], label="tracer C")
    sup = fig.suptitle("", fontsize=12)

    def update(i):
        C = trac_full(tracs[i]); d = days[i]
        sec = bilin(C, afi, afj)                            # (Nr, n_t)
        sec = np.where(below, np.nan, sec)
        pcS.set_array(sec.ravel())
        rim = C[krim].copy(); rim[~wet] = np.nan
        imM.set_data(rim)
        ty = tauy_day[min(int(d), len(tauy_day) - 1)]
        reg = "UPWELLING" if ty < -0.01 else ("downwelling" if ty > 0.01 else "neutral")
        sup.set_text(f"canyon_mx passive tracer — day {d:4.1f} / 16   |   near-canyon "
                     f"tau_y = {ty:+.3f} N/m2  ({reg})")
        return [pcS, imM, sup]

    print(f"rendering {nfr} frames -> {OUT}")
    anim = FuncAnimation(fig, update, frames=nfr, blit=False)
    anim.save(OUT, writer=PillowWriter(fps=FPS))
    print(f"wrote {OUT}  ({nfr} frames, {FPS} fps)")


if __name__ == "__main__":
    main()
