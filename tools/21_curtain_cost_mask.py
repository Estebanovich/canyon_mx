#!/usr/bin/env python3
"""
Build the curtain weight field for the ADJOINT omega cost (pkg/cost cost_omega.F).

The geomorphometric omega (tools/19) is
    omega(t) = integral over curtain (below Z_DEEP) of (U*nx + V*ny) * C  dA
For the in-model cost we snap the 41 curtain points (input/canyon_geometry.txt,
fractional model indices fi,fj, 0-based) to their nearest grid cell and assign each
cell a horizontal weight w(i,j) = sum of the curtain segment length ds over the wet
points that land in it.  cost_omega.F then accumulates, every timestep,

    objf_omega += sum_{cells w>0} sum_{k: rC(k)<-Z_DEEP}
                  (nx*Uc + ny*Vc) * C * w(i,j) * drF(k) * hFacC(i,j,k)

with Uc,Vc averaged to the cell centre and hFacC excluding sub-seabed cells.
nx,ny,Z_DEEP are PARAMETERs in cost_omega.F (printed below for cross-check).

Writes input_ad/curtain_w.bin (Nx*Ny float32 big-endian, matches readBinaryPrec=32)
and prints the recommended grdchk cell (deepest wet curtain cell + a level below
Z_DEEP) so the perturbed control sits ON the curtain (else d(omega)/d(ctrl) ~ 0).

Run: /home/esteban/.conda/envs/copernicus/bin/python tools/21_curtain_cost_mask.py
"""
import numpy as np

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
NX, NY, Nr = 252, 288, 56
Z_DEEP = 150.0


def model_grid():
    delz = np.array([float(v) for v in open(f"{EXP}/input/delZ_proposed.txt")
                     .read().splitlines()[-1].replace(",", " ").split()])
    zc = np.cumsum(delz) - delz / 2          # cell-centre depth (positive down)
    return zc, delz


def read_geometry():
    g = {"fi": [], "fj": [], "wet": [], "dmod": []}
    for l in open(f"{EXP}/input/canyon_geometry.txt"):
        if l.startswith("ONSHORE_NORMAL"):
            nx, ny = map(float, l.split("=")[1].split()[:2]); g["n"] = (nx, ny)
        elif l.startswith("CURTAIN_HALFWIDTH_KM"):
            g["hw"] = float(l.split("=")[1])
        elif l.startswith("PT "):
            p = l.split()
            g["fi"].append(float(p[4])); g["fj"].append(float(p[5]))
            g["wet"].append(int(p[6])); g["dmod"].append(float(p[8]))
    for k in ("fi", "fj", "wet", "dmod"):
        g[k] = np.array(g[k])
    return g


def main():
    zc, delz = model_grid()
    g = read_geometry()
    nx, ny = g["n"]
    npts = len(g["fi"])
    ds = (2 * g["hw"] * 1e3) / (npts - 1)     # curtain segment length [m] (=300 m)

    # snap each WET point to its nearest cell, accumulate ds
    w = np.zeros((NY, NX), "f8")
    cells = {}                                 # (ipy,jpy) -> max dmod seen
    for p in range(npts):
        if not g["wet"][p]:
            continue
        ipy = int(round(g["fi"][p])); jpy = int(round(g["fj"][p]))
        if 0 <= ipy < NX and 0 <= jpy < NY:
            w[jpy, ipy] += ds
            cells[(ipy, jpy)] = max(cells.get((ipy, jpy), -1.0), g["dmod"][p])

    w.astype(">f4").tofile(f"{EXP}/input_ad/curtain_w.bin")
    nwet = int((w > 0).sum())
    print(f"curtain_w.bin: {nwet} curtain cells, ds={ds:.1f} m, total weight {w.sum():.0f} m")
    print(f"onshore normal (nx,ny) = ({nx:.5f},{ny:.5f})  Z_DEEP = {Z_DEEP:.0f} m")
    print(f"  -> put these as PARAMETER in cost_omega.F: "
          f"cnx={nx:.5f}, cny={ny:.5f}, zdeep={Z_DEEP:.1f}")

    # deepest wet curtain cell -> grdchk perturbation site (Fortran 1-based = ipy+1)
    (ipy, jpy), dmax = max(cells.items(), key=lambda kv: kv[1])
    kdeep = np.where((zc > Z_DEEP) & (zc < dmax))[0]   # deep levels still in water
    krec = int(kdeep[0]) if len(kdeep) else int(np.where(zc > Z_DEEP)[0][0])
    print(f"\ndeepest wet curtain cell: python (i,j)=({ipy},{jpy}) model depth {dmax:.0f} m")
    print(f"  -> grdchk Fortran cell  iGloPos={ipy+1}  jGloPos={jpy+1}")
    print(f"  deep levels (Z>{Z_DEEP:.0f} & in water): k(0based)={list(kdeep)}  "
          f"zc={[f'{zc[k]:.0f}' for k in kdeep]}")
    print(f"  -> grdchk kGloPos={krec+1} (Fortran 1-based, zc={zc[krec]:.0f} m)")


if __name__ == "__main__":
    main()
