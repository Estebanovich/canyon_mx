#!/usr/bin/env python3
"""
Geomorphometric flux geometry for the Todos Santos canyon (Phase-5 prep).

Replaces the arbitrary fixed-longitude omega curtain (tools/17, lon=-117) with one anchored to the
REAL canyon, located objectively from the bathymetric SLOPE/GRADIENT field rather than a guessed line.

Method (no fragile pixel thalweg-tracing -- uses the gradient field the user asked for):
  1. read the RAW GMRT bathy (real canyon morphology; the model bathy.bin is heavily smoothed for
     rx0 stability so its canyon is damped -- see the retention panel).
  2. incision  = band-pass DoG(1 km, 6 km) of depth  -> isolates canyon-scale channels from the
     monotonic regional shelf-slope.
  3. MOUTH = the cell of maximum incision within the canyon corridor near the shelf break
     (D in [D_BREAK-35, D_BREAK+35] m).  This is objective; alternative heads are reported.
  4. AXIS onshore direction = upslope unit vector  -grad(smooth(D, 2 km))  at the mouth
     (slope/aspect field).  The CURTAIN is the line through the mouth PERPENDICULAR to this axis
     (cross-canyon), spanning the incised width; the flux NORMAL = the onshore (up-canyon) axis.
  5. RETENTION: the same axis/curtain sampled on the model bathy.bin -> quantifies how much canyon
     the model actually resolves (decides whether an axis-anchored omega is even meaningful).

Writes:
  input/canyon_geometry.txt          machine-readable spec (mouth, onshore normal, curtain i/j)
  docs/figs/18_canyon_geometry.png   4-panel diagnostic (raw geom | model geom | along-axis | curtain)

Run:  /home/esteban/.conda/envs/copernicus/bin/python verification/canyon_mx/tools/18_canyon_geometry.py
"""
import numpy as np
import netCDF4 as nc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
FIGDIR = "/LUSTRE/HOME/esteban/canyon-mx/docs/figs"
GMRT = "/LUSTRE/HOME/esteban/batimetria_ensenada/gmrt_ensenada_big.grd"
NX, NY = 252, 288

# --- tunables ---------------------------------------------------------------
CORRIDOR_LAT = (31.55, 31.95)     # latitude band to search for the canyon mouth
CORRIDOR_LON = (-117.15, -116.66) # longitude band (shelf to upper slope)
D_BREAK      = 175.0              # m, shelf-break / mouth depth
DOG_SMALL_KM = 1.0               # band-pass inner scale (km)
DOG_LARGE_KM = 6.0               # band-pass outer scale (km)
AXIS_SMOOTH_KM = 2.0             # smoothing for the slope (axis) direction
CURTAIN_HW_KM  = 6.0             # half-width of the cross-canyon curtain
N_CURTAIN      = 41              # curtain sample points
HEAD_LAT       = None            # None = auto (max incision near break); else force a latitude


def model_grid():
    m = {}
    for l in open(f"{EXP}/input/grid_meta.txt"):
        if l.startswith("LON_W"):
            m["LON_W"], m["LON_E"], m["LAT_S"], m["LAT_N"] = map(float, l.split("=")[1].split())
        elif l.startswith("KMLON"):
            m["KMLON"], m["KMLAT"] = map(float, l.split("=")[1].split())
    dx = np.fromfile(f"{EXP}/input/delX.bin", ">f4").astype("f8")
    dy = np.fromfile(f"{EXP}/input/delY.bin", ">f4").astype("f8")
    xm = np.cumsum(dx) - dx / 2
    ym = np.cumsum(dy) - dy / 2
    lon = m["LON_W"] + xm / 1e3 / m["KMLON"]
    lat = m["LAT_S"] + ym / 1e3 / m["KMLAT"]
    return m, lon, lat, xm, ym, dx, dy


def load_gmrt():
    d = nc.Dataset(GMRT)
    xr = d.variables["x_range"][:]; yr = d.variables["y_range"][:]
    dim = d.variables["dimension"][:]
    z = d.variables["z"][:].astype("f8"); nx, ny = int(dim[0]), int(dim[1])
    Z = np.flipud(z.reshape(ny, nx))
    xg = np.linspace(xr[0], xr[1], nx); yg = np.linspace(yr[0], yr[1], ny)
    D = -Z; D = np.where(D > 0, D, np.nan)
    kmx = (xr[1] - xr[0]) / nx * 94.625      # km/cell x  (KMLON ~94.6)
    kmy = (yr[1] - yr[0]) / ny * 110.54      # km/cell y
    return xg, yg, D, kmx, kmy


def nansmooth(F, skm, kmx, kmy):
    msk = np.isfinite(F).astype("f8")
    F0 = np.where(np.isfinite(F), F, 0.0)
    num = gaussian_filter(F0, (skm / kmy, skm / kmx), mode="nearest")
    den = gaussian_filter(msk, (skm / kmy, skm / kmx), mode="nearest")
    return np.where(den > 1e-6, num / den, np.nan)


def bilin(F, xg, yg, lon, lat):
    """bilinear sample of grid F(yg,xg) at scattered (lon,lat)."""
    fi = np.interp(lon, xg, np.arange(len(xg)))
    fj = np.interp(lat, yg, np.arange(len(yg)))
    i0 = np.clip(fi.astype(int), 0, len(xg) - 2); j0 = np.clip(fj.astype(int), 0, len(yg) - 2)
    a = fi - i0; b = fj - j0
    return ((1-a)*(1-b)*F[j0, i0] + a*(1-b)*F[j0, i0+1]
            + (1-a)*b*F[j0+1, i0] + a*b*F[j0+1, i0+1])


def main():
    m, lon, lat, xm, ym, dx, dy = model_grid()
    Hm = np.fromfile(f"{EXP}/input/bathy.bin", ">f4").reshape(NY, NX)
    Dm = -Hm.astype("f8"); wetm = Hm < 0
    xg, yg, Draw, kmx, kmy = load_gmrt()

    # incision (band-pass) on the raw bathy
    inc = nansmooth(Draw, DOG_SMALL_KM, kmx, kmy) - nansmooth(Draw, DOG_LARGE_KM, kmx, kmy)

    # --- 3. MOUTH = max incision near the shelf break, inside the corridor ----------------
    II, JJ = np.meshgrid(np.arange(len(xg)), np.arange(len(yg)))
    inbox = ((xg[None, :] >= CORRIDOR_LON[0]) & (xg[None, :] <= CORRIDOR_LON[1])
             & (yg[:, None] >= CORRIDOR_LAT[0]) & (yg[:, None] <= CORRIDOR_LAT[1]))
    nearbreak = np.abs(Draw - D_BREAK) <= 35.0
    if HEAD_LAT is not None:
        inbox = inbox & (np.abs(yg[:, None] - HEAD_LAT) <= 0.015)
    cand = np.where(inbox & nearbreak & np.isfinite(inc), inc, -1e9)
    jm, im = np.unravel_index(np.argmax(cand), cand.shape)
    mouth_lon, mouth_lat, mouth_D = xg[im], yg[jm], Draw[jm, im]

    # --- 4. AXIS onshore = upslope (-grad of smoothed depth) at the mouth -----------------
    Ds = nansmooth(Draw, AXIS_SMOOTH_KM, kmx, kmy)
    gy, gx = np.gradient(Ds, yg, xg)                # dD/dy, dD/dx  (deg^-1; sign is what matters)
    ax_on = np.array([-gx[jm, im], -gy[jm, im]])    # upslope = onshore (toward shallower)
    ax_on = ax_on / np.linalg.norm(ax_on)
    perp = np.array([-ax_on[1], ax_on[0]])          # cross-canyon (curtain line direction)
    bearing = np.degrees(np.arctan2(ax_on[1], ax_on[0]))

    # --- curtain sample points (deg offsets; convert km->deg via km/deg) ------------------
    s_km = np.linspace(-CURTAIN_HW_KM, CURTAIN_HW_KM, N_CURTAIN)
    dlon = perp[0] * s_km / m["KMLON"]
    dlat = perp[1] * s_km / m["KMLAT"]
    clon = mouth_lon + dlon
    clat = mouth_lat + dlat
    # depth & incision along the curtain (raw and model)
    Draw_c = bilin(Draw, xg, yg, clon, clat)
    inc_c  = bilin(np.where(np.isfinite(inc), inc, 0.0), xg, yg, clon, clat)
    Dm_c   = bilin(np.where(wetm, Dm, np.nan), lon, lat, clon, clat)
    # model fractional i,j of the curtain
    fi = np.interp(clon, lon, np.arange(NX))
    fj = np.interp(clat, lat, np.arange(NY))
    cwet = np.array([wetm[int(round(np.clip(j,0,NY-1))), int(round(np.clip(i,0,NX-1)))]
                     for i, j in zip(fi, fj)])

    # --- along-axis transect through the mouth (retention) --------------------------------
    t_km = np.linspace(-14, 14, 141)                # along-axis, +=onshore
    alon = mouth_lon + ax_on[0] * t_km / m["KMLON"]
    alat = mouth_lat + ax_on[1] * t_km / m["KMLAT"]
    Draw_a = bilin(Draw, xg, yg, alon, alat)
    Dm_a   = bilin(np.where(wetm, Dm, np.nan), lon, lat, alon, alat)

    # retention metric: incision amplitude raw vs model along the curtain
    raw_inc_amp = np.nanmax(inc_c) - np.nanmin(inc_c)
    # model incision via DoG on model grid at curtain
    incm = (nansmooth(np.where(wetm, Dm, np.nan), DOG_SMALL_KM, np.median(dx)/1e3*1, np.median(dy)/1e3*1)
            - nansmooth(np.where(wetm, Dm, np.nan), DOG_LARGE_KM, np.median(dx)/1e3*1, np.median(dy)/1e3*1))
    incm_c = bilin(np.where(np.isfinite(incm), incm, 0.0), lon, lat, clon, clat)
    mod_inc_amp = np.nanmax(incm_c) - np.nanmin(incm_c)
    retention = 100.0 * mod_inc_amp / raw_inc_amp if raw_inc_amp > 0 else np.nan

    # --- report alternative heads (local incision maxima near break in corridor) ----------
    print(f"MOUTH (max incision near {D_BREAK:.0f} m): lon {mouth_lon:.4f}, lat {mouth_lat:.4f}, "
          f"depth {mouth_D:.0f} m")
    print(f"  onshore axis (x,y) = {ax_on[0]:+.3f},{ax_on[1]:+.3f}  bearing {bearing:.0f} deg from E")
    print(f"  curtain: {int(cwet.sum())}/{N_CURTAIN} wet model cells over +-{CURTAIN_HW_KM} km")
    print(f"  RETENTION: raw incision amp {raw_inc_amp:.0f} m vs model {mod_inc_amp:.0f} m "
          f"-> model resolves ~{retention:.0f}% of the canyon depth at the curtain")

    # --- write geometry spec --------------------------------------------------------------
    with open(f"{EXP}/input/canyon_geometry.txt", "w") as f:
        f.write("# canyon_mx geomorphometric flux geometry (tools/18_canyon_geometry.py)\n")
        f.write(f"# axis from RAW GMRT slope field; flux measured on model grid (252x192)\n")
        f.write(f"MOUTH_LON_LAT = {mouth_lon:.5f} {mouth_lat:.5f}\n")
        f.write(f"MOUTH_DEPTH_M = {mouth_D:.1f}\n")
        f.write(f"ONSHORE_NORMAL = {ax_on[0]:.5f} {ax_on[1]:.5f}   # unit (x,y) up-canyon; flux>0 = onshore\n")
        f.write(f"BEARING_DEG_FROM_EAST = {bearing:.1f}\n")
        f.write(f"CURTAIN_HALFWIDTH_KM = {CURTAIN_HW_KM}\n")
        f.write(f"N_CURTAIN = {N_CURTAIN}\n")
        f.write(f"MODEL_CANYON_RETENTION_PCT = {retention:.1f}\n")
        f.write("# columns: s_km lon lat fi fj wet draw_m dmodel_m\n")
        for k in range(N_CURTAIN):
            f.write(f"PT {s_km[k]:+.3f} {clon[k]:.5f} {clat[k]:.5f} {fi[k]:.3f} {fj[k]:.3f} "
                    f"{int(cwet[k])} {Draw_c[k]:.1f} {Dm_c[k] if np.isfinite(Dm_c[k]) else -1:.1f}\n")
    print(f"wrote {EXP}/input/canyon_geometry.txt")

    # --- 4-panel diagnostic figure --------------------------------------------------------
    fig, ax = plt.subplots(2, 2, figsize=(15, 12), constrained_layout=True)

    def draw_curtain(a, useraw=True):
        a.plot(clon, clat, "m-", lw=2.5, label="curtain")
        a.plot(clon[cwet], clat[cwet], "m-", lw=4)
        a.plot(mouth_lon, mouth_lat, "m*", ms=18, label="mouth")
        a.annotate("", xy=(mouth_lon + ax_on[0]*0.05, mouth_lat + ax_on[1]*0.05),
                   xytext=(mouth_lon, mouth_lat),
                   arrowprops=dict(arrowstyle="-|>", color="k", lw=2.2))
        a.plot(alon, alat, "k:", lw=1.0)

    # (a) raw bathy + geometry
    a = ax[0, 0]
    pm = a.pcolormesh(xg, yg, Draw, cmap="terrain_r", vmin=0, vmax=700, shading="auto")
    fig.colorbar(pm, ax=a, label="depth m")
    a.contour(xg, yg, Draw, levels=[50, 100, 300, 500], colors="k", linewidths=0.4)
    a.contour(xg, yg, Draw, levels=[D_BREAK], colors="lime", linewidths=1.8)
    draw_curtain(a)
    a.set_xlim(-117.15, -116.6); a.set_ylim(31.5, 31.95)
    a.set_title(f"RAW GMRT bathy + canyon axis/curtain (green={D_BREAK:.0f} m)")
    a.set_xlabel("lon"); a.set_ylabel("lat"); a.legend(fontsize=8, loc="lower left")

    # (b) model bathy + same geometry
    b = ax[0, 1]
    pm2 = b.pcolormesh(lon, lat, np.where(wetm, Dm, np.nan), cmap="terrain_r", vmin=0, vmax=700, shading="auto")
    fig.colorbar(pm2, ax=b, label="depth m")
    b.contour(lon, lat, np.where(wetm, Dm, np.nan), levels=[50, 100, 300, 500], colors="k", linewidths=0.4)
    b.contour(lon, lat, np.where(wetm, Dm, np.nan), levels=[D_BREAK], colors="lime", linewidths=1.8)
    draw_curtain(b)
    b.set_xlim(-117.15, -116.6); b.set_ylim(31.5, 31.95)
    b.set_title(f"MODEL bathy.bin (smoothed) + same curtain  [resolves ~{retention:.0f}% of canyon]")
    b.set_xlabel("lon"); b.set_ylabel("lat")

    # (c) along-axis depth profile: raw vs model (canyon retention)
    c = ax[1, 0]
    c.plot(t_km, Draw_a, "C0-", lw=1.8, label="raw GMRT")
    c.plot(t_km, Dm_a, "C3-", lw=1.8, label="model bathy.bin")
    c.axvline(0, color="m", ls="--", lw=1, label="mouth")
    c.axhline(D_BREAK, color="lime", ls=":", lw=1)
    c.invert_yaxis(); c.set_xlabel("along-axis distance [km]  (+ = onshore)")
    c.set_ylabel("depth [m]"); c.legend(fontsize=9)
    c.set_title("along-axis profile through the mouth (raw vs model)")
    c.grid(alpha=0.3)

    # (d) curtain cross-section: raw vs model depth (the V notch)
    e = ax[1, 1]
    e.plot(s_km, Draw_c, "C0-", lw=1.8, label="raw GMRT")
    e.plot(s_km, Dm_c, "C3-", lw=1.8, label="model bathy.bin")
    e.axvline(0, color="m", ls="--", lw=1, label="axis")
    e.invert_yaxis(); e.set_xlabel("cross-canyon distance [km]  (along curtain)")
    e.set_ylabel("depth [m]"); e.legend(fontsize=9)
    e.set_title(f"curtain cross-section (raw vs model) — incision {raw_inc_amp:.0f} m -> {mod_inc_amp:.0f} m")
    e.grid(alpha=0.3)

    out = f"{FIGDIR}/18_canyon_geometry.png"
    fig.savefig(out, dpi=125)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
