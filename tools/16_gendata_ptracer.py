#!/usr/bin/env python3
"""
Generate the passive nutrient-proxy tracer fields (Phase 4) on the refined 56-level grid.

A single passive tracer with an initially LINEAR-with-depth profile (the MITgcm analogue used by
Ramos-Musalem & Allen 2018): C(z) increases linearly from 0 at the surface to 1 at the bottom, so
the canyon upwelling advects high-C deep water onto the shelf. The cross-shelf transport of C
through the 150-200 m isobath is the cost function omega for the adjoint.

Writes:
  input/ptr1_ini.bin                3D IC, (Nr,NY,NX)            -> PTRACERS_initialFile(1)
  input/OB{N,S,W,E}ptr.bin          OBC, (nt,Nr,Nbnd), constant -> OB*ptrFile(1) in data.obcs
The tracer's vertical mixing comes from the shared 3D diffKr.bin (canyon-enhanced) automatically,
so PTRACERS_diffKr is left unset.

Run:  conda activate copernicus
      python verification/canyon_mx/tools/16_gendata_ptracer.py
"""
import numpy as np

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
NX, NY = 252, 288
NT = 16                                  # OBC records (match the GLORYS/ERA5 16-day forcing cycle)


def zc():
    delz = np.array([float(v) for v in open(f"{EXP}/input/delZ_proposed.txt")
                     .read().splitlines()[-1].replace(",", " ").split()])
    return np.cumsum(delz) - delz / 2.0, delz.sum()


def main():
    z, H = zc()
    Nr = z.size
    prof = (z / H).astype("f8")          # linear 0 (surface) -> 1 (bottom)

    ic = np.broadcast_to(prof[:, None, None], (Nr, NY, NX)).copy()
    ic.astype(">f4").tofile(f"{EXP}/input/ptr1_ini.bin")

    # constant-in-time OBC: NT identical records of the linear profile along each boundary
    for tag, nb in [("N", NX), ("S", NX), ("W", NY), ("E", NY)]:
        ob = np.broadcast_to(prof[None, :, None], (NT, Nr, nb)).copy()
        ob.astype(">f4").tofile(f"{EXP}/input/OB{tag}ptr.bin")

    print(f"wrote input/ptr1_ini.bin ({Nr},{NY},{NX}) + OB[NSWE]ptr.bin ({NT},{Nr},Nbnd)")
    print(f"  linear tracer C(z): {prof[0]:.3f} (z={z[0]:.0f} m surface) -> {prof[-1]:.3f} "
          f"(z={z[-1]:.0f} m); gradient set by 1/H, H={H:.0f} m")
    krim = int(np.argmin(np.abs(z - 175)))
    print(f"  at rim (z={z[krim]:.0f} m): C = {prof[krim]:.3f} -> upwelling lifts this onto the shelf")


if __name__ == "__main__":
    main()
