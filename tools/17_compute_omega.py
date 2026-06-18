#!/usr/bin/env python3
"""
Compute the cross-shelf tracer transport omega(t) -- the adjoint cost function (Phase 4).

omega = onshore (eastward, coast on E) flux of the passive tracer through a meridional curtain at
the shelf break near the canyon, integrated over the canyon latitudes and below the rim depth
(150-200 m), i.e. the deep upwelled tracer pumped onto the shelf. Units: tracer * m3/s.

Reads diag_trac.* (TRAC01) + diag_vel.* (UVEL) for every dump, builds omega(t), and plots it with
the wind-event window shaded. Also dumps a tracer cross-section at the event peak. C is averaged to
the U face. omega>0 = onshore tracer transport (canyon upwelling signal).

Run:  conda activate copernicus
      python verification/canyon_mx/tools/17_compute_omega.py
"""
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
FIGDIR = "/LUSTRE/HOME/esteban/canyon-mx/docs/figs"
NX, NY, Nr = 252, 192, 56
LON_SB = -117.00            # shelf-break curtain longitude (just offshore of the canyon head)
LAT_SEC = (31.55, 32.00)    # canyon latitude span for the section
Z_DEEP = 150.0              # integrate the onshore flux below this depth (the upwelled deep water)


def grid():
    m = {}
    for l in open(f"{EXP}/input/grid_meta.txt"):
        if l.startswith("LON_W"):
            m["LON_W"], m["LON_E"], m["LAT_S"], m["LAT_N"] = map(float, l.split("=")[1].split())
        elif l.startswith("KMLON"):
            m["KMLON"], m["KMLAT"] = map(float, l.split("=")[1].split())
    dx = np.fromfile(f"{EXP}/input/delX.bin", ">f4").astype("f8")
    dy = np.fromfile(f"{EXP}/input/delY.bin", ">f4").astype("f8")
    lon = m["LON_W"] + (np.cumsum(dx) - dx / 2) / 1e3 / m["KMLON"]
    lat = m["LAT_S"] + (np.cumsum(dy) - dy / 2) / 1e3 / m["KMLAT"]
    delz = np.array([float(v) for v in open(f"{EXP}/input/delZ_proposed.txt")
                     .read().splitlines()[-1].replace(",", " ").split()])
    return lon, lat, np.cumsum(delz) - delz / 2, delz, dy


def lvl3d(path, n):
    return np.fromfile(path, ">f4", count=n * NY * NX, offset=0).astype("f8").reshape(n, NY, NX)


def main():
    lon, lat, zc, delz, dy = grid()
    bathy = np.fromfile(f"{EXP}/input/bathy.bin", ">f4").reshape(NY, NX)
    isb = int(np.argmin(np.abs(lon - LON_SB)))
    jsec = np.where((lat >= LAT_SEC[0]) & (lat <= LAT_SEC[1]))[0]
    kdeep = np.where(zc >= Z_DEEP)[0]
    wet = bathy < 0
    # area element on the curtain: dy_j * dz_k for wet cells at column i=isb
    dyj = dy[jsec]
    dzk = delz[kdeep]
    AREA = np.outer(dzk, dyj)                                  # (nk, nj)
    wetcol = wet[np.ix_(jsec, [isb])][:, 0]                    # wet at the curtain

    tracs = sorted(glob.glob(f"{EXP}/run/diag_trac.*.data"))
    vels = sorted(glob.glob(f"{EXP}/run/diag_vel.*.data"))
    iters = [int(f.split(".")[-2]) for f in tracs]
    days = np.array([it * 30 / 86400.0 for it in iters])

    omega = np.zeros(len(tracs))
    for n, (tf, vf) in enumerate(zip(tracs, vels)):
        C = lvl3d(tf, Nr)                                      # TRAC01
        U = lvl3d(vf, Nr)                                      # UVEL (at U-face i)
        # C at U-face i=isb: average centres i-1,i
        Cface = 0.5 * (C[:, :, isb - 1] + C[:, :, isb])
        Uface = U[:, :, isb]
        flux = Uface * Cface                                  # onshore tracer flux density
        sub = flux[np.ix_(kdeep, jsec)]
        sub = np.where(np.isfinite(sub), sub, 0.0)
        omega[n] = np.nansum(sub * AREA)                      # tracer * m3/s

    # report pre vs event
    pre = (days >= 3) & (days <= 5)
    evt = (days >= 12.5) & (days <= 15.5)
    print(f"omega curtain: lon {lon[isb]:.3f}, lat {LAT_SEC}, below {Z_DEEP:.0f} m")
    print(f"  PRE-event (day 3-5)     mean omega = {omega[pre].mean():+.3e}  tracer*m3/s")
    print(f"  UPWELLING (day 12.5-15.5) mean omega = {omega[evt].mean():+.3e}  tracer*m3/s")
    print(f"  peak omega = {omega.max():+.3e} at day {days[np.argmax(omega)]:.1f}")

    # plot omega(t)
    fig, ax = plt.subplots(figsize=(10, 4.5), constrained_layout=True)
    ax.axhline(0, color="0.6", lw=0.7)
    ax.axvspan(12, 15.5, color="red", alpha=0.08, label="upwelling event (days 12-15)")
    ax.axvspan(6, 10, color="blue", alpha=0.06, label="downwelling event (days 6-10)")
    ax.plot(days, omega, color="darkgreen", lw=1.6)
    ax.set_xlabel("model day"); ax.set_ylabel("omega  [tracer * m3/s]")
    ax.set_title(f"canyon_mx cross-shelf tracer transport omega(t) — onshore flux below {Z_DEEP:.0f} m "
                 f"at lon {lon[isb]:.2f}")
    ax.legend(fontsize=8)
    out = f"{FIGDIR}/17_omega_timeseries.png"
    fig.savefig(out, dpi=130)
    print(f"wrote {out}")

    # tracer cross-section at the event peak
    npk = int(np.argmax(omega))
    C = lvl3d(tracs[npk], Nr)
    sec = C[:, jsec, :].mean(axis=1)                          # lat-mean tracer section (Nr, NX)
    sec = np.where(np.isfinite(sec), sec, np.nan)
    fig2, ax2 = plt.subplots(figsize=(10, 4.5), constrained_layout=True)
    pm = ax2.pcolormesh(lon, -zc, sec, shading="auto", cmap="viridis")
    ax2.axvline(lon[isb], color="r", ls="--", lw=1, label="omega curtain")
    ax2.set_ylim(-600, 0); ax2.set_xlabel("lon"); ax2.set_ylabel("depth [m]")
    ax2.set_title(f"tracer cross-section (canyon lat-mean) at day {days[npk]:.1f} (omega peak)")
    fig2.colorbar(pm, ax=ax2, label="tracer C"); ax2.legend(fontsize=8)
    out2 = f"{FIGDIR}/17_tracer_section.png"
    fig2.savefig(out2, dpi=130)
    print(f"wrote {out2}")


if __name__ == "__main__":
    main()
