#!/usr/bin/env python3
"""
omega(t) on the GEOMORPHOMETRIC canyon curtain (Phase-5 cost function, replaces tools/17).

Up-canyon tracer transport through the cross-canyon curtain defined by tools/18 (input/
canyon_geometry.txt): a line through the canyon mouth, PERPENDICULAR to the axis, with onshore
normal n_hat = up-canyon direction (bearing ~48 deg).  Unlike tools/17 (a fixed meridional curtain
at lon=-117, ~25 km off the real mouth and misaligned), this projects the full horizontal velocity
onto the axis-aligned onshore normal:

    omega(t) = integral over curtain (below Z_DEEP) of  (U*nx + V*ny) * C  dA      [tracer m3/s]

omega>0 = onshore (up-canyon) deep tracer transport = the canyon-upwelling signal.

Reads diag_vel.* (UVEL,VVEL,WVEL stacked, Nr each) + diag_trac.* (TRAC01). Bilinearly samples
U,V,C at the curtain (fi,fj) per level; area element = ds (curtain segment, m) * dz (level, m),
counting only wet cells below the local model seabed and below Z_DEEP.

Run:  /home/esteban/.conda/envs/copernicus/bin/python verification/canyon_mx/tools/19_omega_canyon.py
"""
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
FIGDIR = "/LUSTRE/HOME/esteban/canyon-mx/docs/figs"
NX, NY, Nr = 252, 288, 56
Z_DEEP = 150.0      # integrate the onshore flux below this depth (the upwelled deep water)


def model_grid():
    delz = np.array([float(v) for v in open(f"{EXP}/input/delZ_proposed.txt")
                     .read().splitlines()[-1].replace(",", " ").split()])
    zc = np.cumsum(delz) - delz / 2
    return zc, delz


def read_geometry():
    g = {"s": [], "lon": [], "lat": [], "fi": [], "fj": [], "wet": [], "draw": [], "dmod": []}
    for l in open(f"{EXP}/input/canyon_geometry.txt"):
        if l.startswith("ONSHORE_NORMAL"):
            nx, ny = map(float, l.split("=")[1].split()[:2]); g["n"] = np.array([nx, ny])
        elif l.startswith("CURTAIN_HALFWIDTH_KM"):
            g["hw"] = float(l.split("=")[1])
        elif l.startswith("MOUTH_LON_LAT"):
            g["mouth"] = tuple(map(float, l.split("=")[1].split()))
        elif l.startswith("PT "):
            p = l.split()
            g["s"].append(float(p[1])); g["lon"].append(float(p[2])); g["lat"].append(float(p[3]))
            g["fi"].append(float(p[4])); g["fj"].append(float(p[5])); g["wet"].append(int(p[6]))
            g["draw"].append(float(p[7])); g["dmod"].append(float(p[8]))
    for k in ("s", "lon", "lat", "fi", "fj", "wet", "draw", "dmod"):
        g[k] = np.array(g[k])
    return g


def lvl(path, k):
    """read 3D level-block k (0=UVEL,1=VVEL,2=WVEL for diag_vel; 0=TRAC01 for diag_trac)."""
    off = k * Nr * NY * NX * 4
    return np.fromfile(path, ">f4", count=Nr * NY * NX, offset=off).astype("f8").reshape(Nr, NY, NX)


def bilin_levels(F, fi, fj):
    """bilinear sample of F(Nr,NY,NX) at fractional (fi,fj) -> (Nr, npts)."""
    i0 = np.clip(fi.astype(int), 0, NX - 2); j0 = np.clip(fj.astype(int), 0, NY - 2)
    a = fi - i0; b = fj - j0
    return ((1-a)*(1-b)*F[:, j0, i0] + a*(1-b)*F[:, j0, i0+1]
            + (1-a)*b*F[:, j0+1, i0] + a*b*F[:, j0+1, i0+1])


def main():
    zc, delz = model_grid()
    g = read_geometry()
    nx, ny = g["n"]
    npts = len(g["s"])
    ds = (2 * g["hw"] * 1e3) / (npts - 1)            # curtain segment length [m]
    kdeep = np.where(zc >= Z_DEEP)[0]

    # wet mask on the curtain: (level, pt) wet if below Z_DEEP, above local model seabed, pt wet
    dmod = np.where(g["dmod"] > 0, g["dmod"], 0.0)
    Wmask = np.zeros((Nr, npts), bool)
    for p in range(npts):
        if g["wet"][p]:
            Wmask[kdeep, p] = zc[kdeep] <= dmod[p]
    AREA = (delz[:, None] * ds) * Wmask              # m2 per (level,pt)

    tracs = sorted(glob.glob(f"{EXP}/run/diag_trac.*.data"))
    vels = sorted(glob.glob(f"{EXP}/run/diag_vel.*.data"))
    # merge part1 (days 0-11) + restart (days 11-16) by iteration number, dedup
    iters = sorted(set(int(f.split(".")[-2]) for f in tracs))
    days = np.array([it * 30 / 86400.0 for it in iters])
    tmap = {int(f.split(".")[-2]): f for f in tracs}
    vmap = {int(f.split(".")[-2]): f for f in vels}

    omega = np.full(len(iters), np.nan)
    for n, it in enumerate(iters):
        if it not in vmap:
            continue
        C = lvl(tmap[it], 0)
        U = lvl(vmap[it], 0); V = lvl(vmap[it], 1)
        Cc = bilin_levels(C, g["fi"], g["fj"])
        Uc = bilin_levels(U, g["fi"], g["fj"])
        Vc = bilin_levels(V, g["fi"], g["fj"])
        un = Uc * nx + Vc * ny                        # onshore-normal velocity [m/s]
        flux = un * Cc                                # tracer flux density
        flux = np.where(np.isfinite(flux), flux, 0.0)
        omega[n] = np.nansum(flux * AREA)             # tracer m3/s

    pre = (days >= 3) & (days <= 5)
    evt = (days >= 12.5) & (days <= 15.5)
    print(f"omega on geomorphometric curtain: mouth {g['mouth']}, onshore normal "
          f"({nx:+.2f},{ny:+.2f}), below {Z_DEEP:.0f} m, {int(Wmask.sum())} wet faces")
    print(f"  PRE-event   (day 3-5)     mean omega = {np.nanmean(omega[pre]):+.3e}  tracer m3/s")
    print(f"  UPWELLING   (day 12.5-15.5) mean omega = {np.nanmean(omega[evt]):+.3e}  tracer m3/s")
    print(f"  event - pre anomaly         = {np.nanmean(omega[evt]) - np.nanmean(omega[pre]):+.3e}")
    print(f"  peak omega = {np.nanmax(omega):+.3e} at day {days[np.nanargmax(omega)]:.1f}")

    fig, ax = plt.subplots(figsize=(10, 4.6), constrained_layout=True)
    ax.axhline(0, color="0.6", lw=0.7)
    ax.axvspan(12, 15.5, color="red", alpha=0.08, label="upwelling event (days 12-15)")
    ax.axvspan(6, 10, color="blue", alpha=0.06, label="downwelling event (days 6-10)")
    ax.plot(days, omega, color="darkgreen", lw=1.7)
    ax.set_xlabel("model day"); ax.set_ylabel("omega  [tracer m3/s]")
    ax.set_title(f"canyon_mx up-canyon tracer transport omega(t) on the axis-aligned curtain "
                 f"(mouth {g['mouth'][0]:.3f},{g['mouth'][1]:.3f}, below {Z_DEEP:.0f} m)")
    ax.legend(fontsize=8)
    out = f"{FIGDIR}/19_omega_canyon.png"
    fig.savefig(out, dpi=130)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
