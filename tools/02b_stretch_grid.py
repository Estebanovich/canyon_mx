#!/usr/bin/env python3
"""
Phase 1bis / domain enlargement — GENERATE the stretched (telescoping) horizontal grid.

Keeps dx=dy=0.30 km over the canyon+shelf window (active region + the 150-200 m isobath
where cross-shelf transport omega is diagnosed), stretching smoothly to the open boundaries
(W, N, S). Coast stays on the EAST. CARTESIAN f-plane => delX/delY in METRES.

Motivation (user, 2026-06-12): (i) push OBCs away from the canyon, (ii) give the adjoint
room so d(omega)/d(wind,kappa,strat) does not hit the boundary, (iii) capture more California
Current along-shore. Enlarged box needs the re-downloaded bathy gmrt_ensenada_big.grd.

Method: each stretched segment has a FIXED integer cell count; its growth ratio r is solved
by bisection so n geometric cells (starting at 0.30 km) cover the target distance EXACTLY.
=> the cell adjacent to the fine window is exactly 0.30 km (no junction jump) and r is
constant within the segment. Writes input/delX.bin, input/delY.bin (float32 big-endian,
matches readBinaryPrec=32, read by READ_GLVEC_RL) + input/grid_meta.txt (box origin & counts
for the gendata step). Run:  conda activate copernicus
      python verification/canyon_mx/tools/02b_stretch_grid.py
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"

# ---- enlarged box (deg). W/N/S are OPEN boundaries; E is the coast (land wall). ----
LON_W, LON_E = -117.70, -116.58
LAT_S, LAT_N =  30.00,   32.27   # southward enlargement (was 31.30): push S OBC ~144 km from canyon
# ---- fine window (deg): canyon mouth -117.148/31.762, 175 m isobath ~ -116.84 ------
FINE_LON_W = -117.20            # fine from here east to the coast
FINE_LAT_S, FINE_LAT_N = 31.64, 31.92
DX_FINE = 0.30                  # km
# ---- target grid counts (clean MPI divisors: 252=6*42, 288=4*72 -> 24 ranks) -------
NX, NY = 252, 288

LATM = 0.5 * (LAT_S + LAT_N)
KMLAT = 110.54
KMLON = 111.32 * np.cos(np.deg2rad(LATM))


def solve_ratio(n, L_km, dx0):
    """r such that n geometric cells dx0,dx0*r,... sum to L_km exactly (bisection)."""
    target = L_km / dx0                       # = (r^n - 1)/(r - 1)
    if abs(target - n) < 1e-9:
        return 1.0
    lo, hi = 1.0 + 1e-9, 2.0
    for _ in range(200):
        r = 0.5 * (lo + hi)
        s = n if abs(r - 1) < 1e-12 else (r**n - 1) / (r - 1)
        if s > target:
            hi = r
        else:
            lo = r
    return 0.5 * (lo + hi)


def seg(n, L_km, dx0, reverse):
    r = solve_ratio(n, L_km, dx0)
    c = dx0 * r ** np.arange(n)
    c *= L_km / c.sum()                        # tidy rounding; ratios preserved
    return (c[::-1] if reverse else c), r


def main():
    Lx_fine = (LON_E - FINE_LON_W) * KMLON
    Lx_w    = (FINE_LON_W - LON_W) * KMLON
    Ly_fine = (FINE_LAT_N - FINE_LAT_S) * KMLAT
    Ly_s    = (FINE_LAT_S - LAT_S) * KMLAT
    Ly_n    = (LAT_N - FINE_LAT_N) * KMLAT

    nfx = int(round(Lx_fine / DX_FINE))
    nfy = int(round(Ly_fine / DX_FINE))
    nwx = NX - nfx                                   # W stretch cells
    nsy = int(round((NY - nfy) * Ly_s / (Ly_s + Ly_n)))
    nny = NY - nfy - nsy

    wstr, rx = seg(nwx, Lx_w, DX_FINE, reverse=True)         # frontera W -> 0.30
    fine_x   = np.full(nfx, DX_FINE)
    delX = np.concatenate([wstr, fine_x])

    sstr, rs = seg(nsy, Ly_s, DX_FINE, reverse=True)         # frontera S -> 0.30
    fine_y   = np.full(nfy, DX_FINE)
    nstr, rn = seg(nny, Ly_n, DX_FINE, reverse=False)        # 0.30 -> frontera N
    delY = np.concatenate([sstr, fine_y, nstr])

    assert delX.size == NX and delY.size == NY, (delX.size, delY.size)

    def maxratio(d):
        rr = np.maximum(d[1:] / d[:-1], d[:-1] / d[1:])
        return rr.max()

    print(f"Enlarged box: lon [{LON_W},{LON_E}]  lat [{LAT_S},{LAT_N}]")
    print(f"  physical size: {delX.sum():.1f} x {delY.sum():.1f} km   (current 68 x 47)")
    print(f"  NX={NX}  (W-stretch {nwx} cells, r={rx:.4f}; fine {nfx})")
    print(f"  NY={NY}  (S-stretch {nsy} cells, r={rs:.4f}; fine {nfy}; N-stretch {nny}, r={rn:.4f})")
    print(f"  delX: {delX.min()*1e3:.0f}..{delX.max()*1e3:.0f} m, max junction ratio {maxratio(delX):.4f}")
    print(f"  delY: {delY.min()*1e3:.0f}..{delY.max()*1e3:.0f} m, max junction ratio {maxratio(delY):.4f}")
    ncells = NX * NY * 43
    print(f"  cells {NX*NY} x43 = {ncells/1e6:.2f}M  (cost x{ncells/(240*160*43):.2f} vs current)")
    print(f"  MPI: nPx=6 nPy=4 (24 ranks) -> sNx={NX//6} sNy={NY//4}")

    # write model input in METRES (Cartesian grid); float32 big-endian, readBinaryPrec=32
    (delX * 1e3).astype(">f4").tofile(f"{EXP}/input/delX.bin")
    (delY * 1e3).astype(">f4").tofile(f"{EXP}/input/delY.bin")
    with open(f"{EXP}/input/grid_meta.txt", "w") as fo:
        fo.write("# canyon_mx enlarged stretched grid (02b_stretch_grid.py)\n")
        fo.write(f"LON_W LON_E LAT_S LAT_N = {LON_W} {LON_E} {LAT_S} {LAT_N}\n")
        fo.write(f"NX NY = {NX} {NY}\n")
        fo.write(f"KMLON KMLAT (km/deg) = {KMLON:.5f} {KMLAT:.5f}\n")
        fo.write(f"xgOrigin ygOrigin = 0 0  (metres; SW corner at LON_W,LAT_S)\n")
        fo.write(f"fine_window lon[{FINE_LON_W},{LON_E}] lat[{FINE_LAT_S},{FINE_LAT_N}] dx={DX_FINE}km\n")
    print(f"  wrote input/delX.bin, input/delY.bin (>f4), input/grid_meta.txt")

    # figure
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].plot(np.cumsum(delX), delX*1e3, ".-"); ax[0].axhline(300, ls=":", c="g")
    ax[0].axvspan(Lx_w, Lx_w+Lx_fine, color="orange", alpha=.2, label="fine")
    ax[0].set(xlabel="x [km] W->E coast", ylabel="delX [m]", title=f"delX (NX={NX})"); ax[0].legend()
    ax[1].plot(np.cumsum(delY), delY*1e3, ".-"); ax[1].axhline(300, ls=":", c="g")
    ax[1].axvspan(Ly_s, Ly_s+Ly_fine, color="orange", alpha=.2, label="fine")
    ax[1].set(xlabel="y [km] S->N", ylabel="delY [m]", title=f"delY (NY={NY})"); ax[1].legend()
    fig.tight_layout()
    import os; os.makedirs("/LUSTRE/HOME/esteban/canyon-mx/docs/figs", exist_ok=True)
    fig.savefig("/LUSTRE/HOME/esteban/canyon-mx/docs/figs/02b_stretch_grid.png", dpi=120)
    print("  wrote docs/figs/02b_stretch_grid.png")


if __name__ == "__main__":
    main()
