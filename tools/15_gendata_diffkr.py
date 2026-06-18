#!/usr/bin/env python3
"""
Generate the 3D background vertical diffusivity field diffKr.bin (sanity-check flag #1).

Ramos-Musalem & Allen (2018) show that LOCALLY ENHANCED vertical diffusivity within the canyon
increases the canyon-upwelled tracer flux by up to ~27%. Observed canyon mixing (Carter 2002,
Alford 2024) reaches Kv ~ 1e-3 m2/s, ~100x the open-ocean background. Since the run has no tides
(the physical driver of that mixing), we impose it as a prescribed background field, ON TOP of KPP.

SOURCE NOTE (calc_3d_diffusivity.F): with ALLOW_3D_DIFFKR the code uses diffKr(i,j,k) INSTEAD of
the 1D diffKrNrT (it does NOT add them) and adds it on top of the KPP diffusivity. So diffKr.bin
must carry the FULL background (1e-5) plus the canyon enhancement -- not just the enhancement.

Field: K = K_BG + (K_CAN-K_BG) * hmask(lon,lat) * vmask(z), enhanced inside the canyon box below
the rim depth, cosine-tapered horizontally and ramped vertically. Layout (Nr,NY,NX) big-endian f4
(same as T_ini.bin). Needs code/CPP_OPTIONS.h #define ALLOW_3D_DIFFKR + data diffKrFile='diffKr.bin'.

Run:  conda activate copernicus
      python verification/canyon_mx/tools/15_gendata_diffkr.py
"""
import numpy as np

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
NX, NY = 252, 288
K_BG = 1.0e-5          # open-ocean background vertical diffusivity [m2/s]
K_CAN = 1.0e-3         # canyon-enhanced value (Ramos-Musalem high case; Carter 2002 obs ~1e-2..1e-3)
CANYON = dict(lon=(-117.10, -116.80), lat=(31.66, 31.90))
TAPER_DEG = 0.10       # horizontal cosine taper half-width beyond the canyon box [deg]
Z_ON, Z_FULL = 120.0, 170.0   # vertical ramp: enhancement 0 above Z_ON, full below Z_FULL [m]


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


def taper(coord, lo, hi, w):
    """1 inside [lo,hi], cosine down to 0 over width w outside; 0 beyond."""
    t = np.ones_like(coord)
    left = coord < lo
    t[left] = 0.5 * (1 + np.cos(np.pi * np.clip((lo - coord[left]) / w, 0, 1)))
    right = coord > hi
    t[right] = 0.5 * (1 + np.cos(np.pi * np.clip((coord[right] - hi) / w, 0, 1)))
    return t


def main():
    lon, lat, zc = grid()
    Nr = zc.size
    hx = taper(lon, CANYON["lon"][0], CANYON["lon"][1], TAPER_DEG)
    hy = taper(lat, CANYON["lat"][0], CANYON["lat"][1], TAPER_DEG)
    hmask = np.outer(hy, hx)                                   # (NY,NX)
    vmask = np.clip((zc - Z_ON) / (Z_FULL - Z_ON), 0, 1)       # (Nr,)

    diffkr = np.empty((Nr, NY, NX), dtype="f8")
    for k in range(Nr):
        diffkr[k] = K_BG + (K_CAN - K_BG) * hmask * vmask[k]
    diffkr.astype(">f4").tofile(f"{EXP}/input/diffKr.bin")
    nenh = int((diffkr > 2 * K_BG).sum())
    print(f"wrote input/diffKr.bin  ({Nr},{NY},{NX})")
    print(f"  background {K_BG:.0e}, canyon-enhanced up to {diffkr.max():.0e} m2/s")
    print(f"  enhancement: canyon box lon{CANYON['lon']} lat{CANYON['lat']}, below rim "
          f"(ramp {Z_ON:.0f}-{Z_FULL:.0f} m); {nenh} cells > 2x background ({100*nenh/diffkr.size:.1f}% of grid)")


if __name__ == "__main__":
    main()
