#!/usr/bin/env python3
"""
Refine the vertical grid in the canyon-rim band (sanity-check flag #2).

The 150-200 m isobath is the project's control surface for the cross-shelf tracer transport.
The old delZ had ~16-24 m cells through 100-250 m, too coarse for the O(50-100 m) upwelling
depth (Allen & Hickey 2010). This refines that band to ~12 m while keeping the surface ~9-12 m,
stretching to ~75 m at depth, total ~1816 m (so the existing bathy.bin clip still matches).

Writes input/delZ_proposed.txt (read by 07b for the GLORYS re-nest). Nr increases -> update
code/SIZE.h to the printed Nr, then make CLEAN + rebuild.

Run:  python verification/canyon_mx/tools/14_refine_delz.py
"""
import numpy as np

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
HTOT = 1816.0


def dz_at(z):
    if z < 90.0:                       # surface band: 9 -> 12 m
        return 9.0 + (12.0 - 9.0) * (z / 90.0)
    if z < 270.0:                      # RIM REFINEMENT band ~12 m (100-260 m, the 150-200 m isobath)
        return 12.0
    return 12.0 + (75.0 - 12.0) * 0.5 * (1 + np.tanh((z - 620.0) / 300.0))   # stretch 12 -> 75 m


def main():
    delz, z = [], 0.0
    while z < HTOT:
        dz = dz_at(z)
        delz.append(dz); z += dz
    delz = np.array(delz)
    # rescale slightly so the column sums exactly to HTOT (keeps bathy.bin clip consistent)
    delz *= HTOT / delz.sum()
    zc = np.cumsum(delz) - delz / 2.0
    zb = np.cumsum(delz)
    Nr = delz.size

    print(f"Nr = {Nr}  (was 43);  sum = {delz.sum():.1f} m")
    print(f"surface dz {delz[0]:.1f} m, deepest dz {delz[-1]:.1f} m")
    krim = np.where((zb >= 100) & (zb <= 260))[0]
    print(f"rim band 100-260 m: levels {krim[0]+1}-{krim[-1]+1}, dz {delz[krim].min():.1f}-{delz[krim].max():.1f} m "
          f"(was ~16-24 m)")
    print("levels spanning the rim:")
    for k in range(max(0, krim[0]-1), min(Nr, krim[-1]+3)):
        print(f"  {k+1:2d}  dz={delz[k]:5.1f}  z_bot={zb[k]:7.1f}")
    out = f"{EXP}/input/delZ_proposed.txt"
    with open(out, "w") as fo:
        fo.write(f"# canyon_mx REFINED delZ [m], Nr={Nr}, sum={delz.sum():.1f} m "
                 f"(14_refine_delz.py: ~12 m rim band)\n")
        fo.write(", ".join(f"{v:.2f}" for v in delz) + "\n")
    print(f"wrote {out}")
    print(f"\n-> set code/SIZE.h  Nr = {Nr}  (and re-run 07b for IC/OBC on the new grid)")


if __name__ == "__main__":
    main()
