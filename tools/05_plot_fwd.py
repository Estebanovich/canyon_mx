#!/usr/bin/env python3
"""Phase 2 — quick physical-sanity plots of the forward run (surface T + cross-shore section)."""
import glob
import numpy as np
import netCDF4 as nc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUN = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx/run"
FIG = "/LUSTRE/HOME/esteban/canyon-mx/docs/figs/04_fwd_upwelling.png"
NX, NY, NR = 240, 160, 43

delz = np.array([float(v) for v in open(
    f"{RUN}/../input/delZ_proposed.txt").read().splitlines()[-1].replace(",", " ").split()])
zc = -(np.cumsum(delz) - delz / 2.0)
depth = np.fromfile(f"{RUN}/Depth.data", ">f4").reshape(NY, NX)
wet3d = (zc[:, None, None] > -depth[None]) & (depth[None] > 0)

st = sorted(glob.glob(f"{RUN}/diag_state.*.data"))[-1]
th = np.fromfile(st, ">f4").reshape(2 * NR, NY, NX)[:NR]
th = np.where(wet3d, th, np.nan)
x = np.arange(NX) * 0.3        # km
y = np.arange(NY) * 0.3

fig, ax = plt.subplots(1, 2, figsize=(12, 5))
# surface temperature
pc = ax[0].pcolormesh(x, y, th[0], shading="auto", cmap="turbo")
ax[0].set_title("surface THETA [degC] (day 1)"); ax[0].set_xlabel("x [km] (W->coast E)")
ax[0].set_ylabel("y [km]"); fig.colorbar(pc, ax=ax[0])
# cross-shore section through canyon (pick row of deepest incision)
jrow = int(np.unravel_index(np.argmax(depth), depth.shape)[0])  # row through deepest point
sec = th[:, jrow, :]
pc2 = ax[1].pcolormesh(x, zc, sec, shading="auto", cmap="turbo")
ax[1].contour(x, zc, sec, levels=np.arange(4, 16, 1), colors="k", linewidths=0.4)
ax[1].set_ylim(-600, 0); ax[1].set_title(f"THETA cross-shore section y={y[jrow]:.0f} km")
ax[1].set_xlabel("x [km] (W->coast E)"); ax[1].set_ylabel("z [m]"); fig.colorbar(pc2, ax=ax[1])
fig.suptitle("canyon_mx forward: upwelling-favorable wind, day 1")
fig.tight_layout(); fig.savefig(FIG, dpi=120)
print("wrote", FIG)
print(f"surface T range {np.nanmin(th[0]):.2f}..{np.nanmax(th[0]):.2f} degC; "
      f"coastal(E) vs offshore(W) surface T diff = "
      f"{np.nanmean(th[0,:,-30:])-np.nanmean(th[0,:,:30]):.2f} degC (negative => coastal upwelling)")
