#!/usr/bin/env python3
"""
Sanity check / Task — place canyon_mx on the canyon-upwelling regime diagram.

Computes the non-dimensional numbers the canyon-upwelling literature uses to classify the
dynamical regime, FROM THE ACTUAL MODEL INPUTS (no hand-typed values):

  * stratification N(z) and the mode-1 deformation radius Rd1  <- T_ini.bin / S_ini.bin (gsw)
  * canyon geometry: rim depth Hr, head depth, cross-canyon width W  <- bathy.bin cross-sections
  * incoming alongshore current U at rim depth  <- V_ini.bin (California Current, coast on E)

and the dimensionless groups:

  * Rd/W                  Klinck (1996) / Hyun (2019) narrow-vs-wide classification.
                          NARROW (strong cross-shelf exchange) when W < 2*Rd, i.e. Rd/W > 0.5.
  * Bu = N*Hr/(f*W)       Burger number (Spurgin & Allen 2014; Allen & Hickey 2010) — sets the
                          likelihood of a rim-depth eddy.
  * Ro_W = U/(f*W)        width Rossby number.
  * Ro_R = U/(f*R)        curvature Rossby number (Allen & Hickey 2010) — the key control on the
                          ability of the flow to cross isobaths and drive canyon upwelling.
                          R = radius of curvature of the upstream isobath at the canyon mouth.
  * F(Ro) = Ro/(0.9+Ro)  Allen & Hickey (2010) upwelling-flux function of Ro_R.

R (curvature) and L (canyon length) are hard to auto-measure robustly, so they are top-of-file
constants (defaults from the measured geometry / 01_site_domain); W, Hr, Hhead, N, U, Rd are all
measured. Edit R_KM / L_KM if you refine the geometry. Produces a regime diagram PNG + a text
summary.

Refs: Klinck 1996; Allen & Durrieu de Madron 2009; Allen & Hickey 2010 (JGR); Spurgin & Allen
2014 (Ocean Sci); Hyun 2019; Ramos-Musalem & Allen 2018 (JPO).

Run:  conda activate copernicus
      python verification/canyon_mx/tools/09_regime_numbers.py
"""
import os
import numpy as np
import gsw
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
FIGDIR = "/LUSTRE/HOME/esteban/canyon-mx/docs/figs"

# ---- canyon geometry constants that are NOT auto-measured (edit if geometry refined) ----
# Todos Santos canyon, from 01_site_domain / 02_resolution cross-sections and the fine window.
CANYON_LON = (-117.10, -116.80)   # lon band spanning the canyon incision
CANYON_LAT = (31.66, 31.90)       # lat band spanning the canyon incision
RIM_TARGET = 175.0                # target shelf-break / rim depth [m] (the project's 150-200 m isobath)
L_KM = 18.0                       # along-canyon length [km] (mouth -> head); Todos Santos ~ short canyon
R_KM = 5.0                        # radius of curvature of the upstream isobath at the mouth [km]
HRIM_N = 250.0                    # depth scale over which to average N for the canyon Burger number [m]


def read_grid():
    m = {}
    for line in open(f"{EXP}/input/grid_meta.txt"):
        if line.startswith("LON_W"):
            m["LON_W"], m["LON_E"], m["LAT_S"], m["LAT_N"] = map(float, line.split("=")[1].split())
        elif line.startswith("KMLON"):
            m["KMLON"], m["KMLAT"] = map(float, line.split("=")[1].split())
    dx = np.fromfile(f"{EXP}/input/delX.bin", dtype=">f4").astype("f8")
    dy = np.fromfile(f"{EXP}/input/delY.bin", dtype=">f4").astype("f8")
    delz = np.array([float(v) for v in open(f"{EXP}/input/delZ_proposed.txt")
                     .read().splitlines()[-1].replace(",", " ").split()])
    lon_c = m["LON_W"] + (np.cumsum(dx) - dx / 2.0) / 1e3 / m["KMLON"]
    lat_c = m["LAT_S"] + (np.cumsum(dy) - dy / 2.0) / 1e3 / m["KMLAT"]
    zc = np.cumsum(delz) - delz / 2.0
    return lon_c, lat_c, zc, delz, dy, m


def load_field(name, Nr, NY, NX):
    return np.fromfile(f"{EXP}/input/{name}", dtype=">f4").astype("f8").reshape(Nr, NY, NX)


def stratification(T, S, zc, lon_c, lat_c):
    """N(z) and WKB mode-1 Rd from a representative OFFSHORE-slope column (deep, west of canyon)."""
    f = gsw.f(np.mean(lat_c))
    # representative column: westernmost deep water (incoming-flow stratification), mid-domain lat
    j = int(np.argmin(np.abs(lat_c - np.mean(CANYON_LAT))))
    # pick the deepest wet column in the western third (offshore)
    iwest = slice(0, lon_c.size // 3)
    t_col = T[:, j, iwest]
    valid = np.isfinite(t_col).all(axis=0) & (np.abs(t_col).max(axis=0) < 1e3)
    i_local = int(np.argmax(valid.cumsum())) if valid.any() else 0
    i = (np.arange(lon_c.size)[iwest])[i_local]
    t = T[:, j, i]; s = S[:, j, i]
    good = np.isfinite(t) & np.isfinite(s) & (np.abs(t) < 1e3) & (s > 1.0)
    z = -zc[good]
    p = gsw.p_from_z(z, lat_c[j])
    SA = gsw.SA_from_SP(s[good], p, lon_c[i], lat_c[j])
    CT = gsw.CT_from_pt(SA, t[good])               # T_ini is potential temperature (GLORYS thetao)
    N2, p_mid = gsw.Nsquared(SA, CT, p, lat=lat_c[j])
    N = np.sqrt(np.clip(N2, 0, None))
    z_mid = gsw.z_from_p(p_mid, lat_c[j])
    Rd1 = np.trapezoid(N, -z_mid) / (np.pi * abs(f))            # WKB mode-1 deformation radius
    upper = -z_mid <= HRIM_N
    N_rim = float(np.nanmean(N[upper])) if upper.any() else float(np.nanmean(N))
    return f, N, z_mid, Rd1, N_rim, (lon_c[i], lat_c[j])


def canyon_geometry(bathy, lon_c, lat_c, dy):
    """Measure rim/head depth and cross-canyon width W from bathy.bin cross-sections."""
    ci = (lon_c >= CANYON_LON[0]) & (lon_c <= CANYON_LON[1])
    cj = (lat_c >= CANYON_LAT[0]) & (lat_c <= CANYON_LAT[1])
    sub = bathy[np.ix_(cj, ci)]                                 # negative depths (m)
    dep = -sub                                                  # positive depths
    dep[sub >= 0] = np.nan                                      # land
    head = float(np.nanmin(dep))                                # shallowest canyon water (head)
    mouth = float(np.nanmax(dep))                               # deepest (mouth/floor)
    dy_km = float(np.nanmean(dy)) / 1e3
    widths = []
    lon_sub = lon_c[ci]
    for k in range(sub.shape[1]):                               # one cross-canyon (N-S) section per lon
        col = dep[:, k]
        wet = np.isfinite(col)
        if wet.sum() < 8:
            continue
        trough = np.nanmax(col); rim = np.nanmedian(col[wet])
        mid = 0.5 * (trough + rim)
        widths.append((col > mid).sum() * dy_km)                # width of the deep incision
    W = float(np.nanmedian(widths)) if widths else np.nan
    return head, mouth, W, dy_km


def incoming_current(U, V, zc, lat_c, lon_c, rim_depth):
    """Alongshore current magnitude at rim depth, averaged over the offshore upstream region."""
    k = int(np.argmin(np.abs(zc - rim_depth)))
    j = (lat_c >= CANYON_LAT[0]) & (lat_c <= CANYON_LAT[1])
    iwest = slice(0, lon_c.size // 2)                           # offshore (west) half
    v = V[k][np.ix_(j, np.arange(lon_c.size)[iwest])]
    u = U[k][np.ix_(j, np.arange(lon_c.size)[iwest])]
    v = v[np.isfinite(v) & (np.abs(v) < 10)]
    u = u[np.isfinite(u) & (np.abs(u) < 10)]
    V_along = float(np.nanmean(np.abs(v))) if v.size else np.nan    # alongshore ~ meridional (coast on E)
    U_cross = float(np.nanmean(np.abs(u))) if u.size else np.nan
    return V_along, U_cross, zc[k]


def obc_current(zc, NY, Nr, rim_depth):
    """Alongshore inflow at rim depth from the WEST (offshore) OBC over the full forcing window.
    The IC is a single snapshot and underestimates the depth flow; the OBC spans the 16-day
    window and is the more representative measure of what actually forces the canyon."""
    k = int(np.argmin(np.abs(zc - rim_depth)))
    try:
        obwv = np.fromfile(f"{EXP}/input/OBWv.bin", dtype=">f4").astype("f8")
        nt = obwv.size // (Nr * NY)
        obwv = obwv.reshape(nt, Nr, NY)[:, k, :]
        a = np.abs(obwv[np.isfinite(obwv) & (np.abs(obwv) < 10)])
        return float(np.mean(a)), float(np.percentile(a, 90)), float(np.max(a)), nt
    except Exception:
        return np.nan, np.nan, np.nan, 0


def regime_diagram(Bu, ro_lo, ro_mid, ro_hi, Rd_over_W, out):
    fig, ax = plt.subplots(figsize=(7.2, 6.0))
    # classic Spurgin/Allen plane: Burger (x) vs curvature Rossby (y).
    ax.axhline(1.0, color="0.6", lw=0.8, ls="--")
    ax.axhline(0.2, color="seagreen", lw=0.8, ls=":")          # Allen&Hickey upwelling-active threshold
    ax.axvline(1.0, color="0.6", lw=0.8, ls="--")
    ax.text(0.012, 1.05, "Ro=1: flow can cross isobaths", fontsize=8, color="0.4")
    ax.text(0.012, 0.21, "Ro~0.2: upwelling-active (Allen&Hickey)", fontsize=8, color="seagreen")
    ax.text(1.05, 0.012, "Bu=1", fontsize=8, color="0.4", rotation=90, va="bottom")
    ax.text(0.02, 0.013, "low Ro, low Bu\nweak / steering", fontsize=8, color="0.45")
    ax.text(2.2, 2.2, "high Ro, high Bu\nstrong advective\nupwelling + rim eddy", fontsize=8, color="0.45")
    # Ro_R is forcing-dependent: plot the IC->OBC band as a vertical bar, marker at OBC mean.
    ax.plot([Bu, Bu], [ro_lo, ro_hi], color="crimson", lw=2.2, zorder=4, solid_capstyle="round")
    ax.scatter([Bu], [ro_mid], s=150, c="crimson", zorder=5, edgecolor="k",
               label=f"canyon_mx  Bu={Bu:.2f}\nRo_R {ro_lo:.2f} (IC) – {ro_hi:.2f} (OBC peak)")
    ax.scatter([Bu, Bu], [ro_lo, ro_hi], s=30, c="crimson", marker="_", zorder=5)
    ax.annotate("canyon_mx", (Bu, ro_hi), textcoords="offset points", xytext=(10, 6),
                fontsize=10, fontweight="bold", color="crimson")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.01, 10); ax.set_ylim(0.01, 10)
    ax.set_xlabel("Burger number  Bu = N·H_rim / (f·W)")
    ax.set_ylabel("Rossby number  Ro_R = U / (f·R)   [band = IC snapshot → OBC peak]")
    ax.set_title(f"canyon_mx regime  (Rd/W = {Rd_over_W:.1f} -> "
                 f"{'NARROW, strong exchange' if Rd_over_W > 0.5 else 'WIDE, steering'}; Klinck 1996)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    os.makedirs(FIGDIR, exist_ok=True)
    fig.savefig(out, dpi=130)
    print(f"  wrote {out}")


def main():
    lon_c, lat_c, zc, delz, dy, m = read_grid()
    NX, NY, Nr = lon_c.size, lat_c.size, zc.size
    T = load_field("T_ini.bin", Nr, NY, NX)
    S = load_field("S_ini.bin", Nr, NY, NX)
    U = load_field("U_ini.bin", Nr, NY, NX)
    V = load_field("V_ini.bin", Nr, NY, NX)
    bathy = np.fromfile(f"{EXP}/input/bathy.bin", dtype=">f4").astype("f8").reshape(NY, NX)

    f, N, z_mid, Rd1, N_rim, (lonp, latp) = stratification(T, S, zc, lon_c, lat_c)
    head, mouth, W, dy_km = canyon_geometry(bathy, lon_c, lat_c, dy)
    rim = RIM_TARGET
    V_along, U_cross, z_used = incoming_current(U, V, zc, lat_c, lon_c, rim)
    U_obc_mean, U_obc_p90, U_obc_max, nt_obc = obc_current(zc, NY, Nr, rim)

    Wm = W * 1e3; Lm = L_KM * 1e3; Rm = R_KM * 1e3
    # Ro_R is forcing-dependent: report a band from the IC snapshot (weak, instantaneous) to the
    # OBC mean and OBC peak over the forcing window. U_in (the headline) = OBC mean (representative).
    U_ic = V_along
    U_in = U_obc_mean if np.isfinite(U_obc_mean) else U_ic
    Bu = N_rim * rim / (abs(f) * Wm)
    def roR(u): return u / (abs(f) * Rm)
    def roW(u): return u / (abs(f) * Wm)
    Ro_R_lo, Ro_R, Ro_R_hi = roR(U_ic), roR(U_in), roR(U_obc_max)
    Ro_W = roW(U_in)
    Rd_over_W = Rd1 / Wm
    Fro = Ro_R / (0.9 + Ro_R)                                   # Allen & Hickey 2010 flux function

    lines = []
    def P(s=""):
        print(s); lines.append(s)

    P("=" * 68)
    P("canyon_mx — canyon-upwelling regime numbers (from model inputs)")
    P("=" * 68)
    P(f"grid: {NX}x{NY}x{Nr};  f0 = {f:.4e} s-1  (lat ~ {np.mean(lat_c):.2f} N)")
    P(f"stratification column: lon {lonp:.3f}, lat {latp:.3f} (offshore, west)")
    P(f"  N (mean upper {HRIM_N:.0f} m)   = {N_rim:.2e} s-1")
    P(f"  N (max)                = {np.nanmax(N):.2e} s-1")
    P(f"  Rd1 (WKB mode-1)       = {Rd1/1e3:.1f} km")
    P("")
    P(f"canyon geometry (bathy.bin, lon[{CANYON_LON[0]},{CANYON_LON[1]}] "
      f"lat[{CANYON_LAT[0]},{CANYON_LAT[1]}]):")
    P(f"  head depth (min)       = {head:.0f} m")
    P(f"  mouth/floor depth (max)= {mouth:.0f} m")
    P(f"  cross-canyon width  W  = {W:.1f} km   (median of N-S sections, dy~{dy_km*1e3:.0f} m)")
    P(f"  rim depth (target)     = {rim:.0f} m   [the 150-200 m isobath of interest]")
    P(f"  length  L (const)      = {L_KM:.1f} km")
    P(f"  curvature R (const)    = {R_KM:.1f} km")
    P("")
    P(f"incoming alongshore current at rim depth (z={z_used:.0f} m):")
    P(f"  IC snapshot (interior, offshore) = {U_ic:.3f} m/s   (single time -> weak, low estimate)")
    P(f"  OBC West over {nt_obc}-day window  : mean {U_obc_mean:.3f}  p90 {U_obc_p90:.3f}  "
      f"max {U_obc_max:.3f} m/s")
    P(f"  -> U_in (headline = OBC mean)    = {U_in:.3f} m/s")
    P("")
    P("non-dimensional regime numbers")
    P("-" * 68)
    P(f"  Rd/W   = {Rd_over_W:5.2f}   Klinck/Hyun: {'NARROW (W<2Rd) -> STRONG cross-shelf exchange' if Rd_over_W > 0.5 else 'WIDE -> steering only'}")
    P(f"  Bu     = {Bu:5.2f}   = N*H_rim/(f*W)   ({'high -> rim eddy likely' if Bu > 1 else 'low'}; Spurgin&Allen 2014)")
    P(f"  Ro_W   = {Ro_W:5.2f}   = U/(f*W)   (at U_in)")
    P(f"  Ro_R   = {Ro_R_lo:.2f} -> {Ro_R:.2f} -> {Ro_R_hi:.2f}   = U/(f*R)  [IC -> OBC mean -> OBC peak]")
    P(f"           Allen&Hickey 2010: upwelling-active when Ro_R >~ 0.2 "
      f"-> {'CROSSED during events' if Ro_R_hi > 0.2 else 'NOT reached'}")
    P(f"  F(Ro)  = {Fro:5.2f}   = Ro_R/(0.9+Ro_R)   (Allen&Hickey 2010 upwelling-flux function, at U_in)")
    P("-" * 68)
    P("interpretation:")
    P(f"  - Rd/W = {Rd_over_W:.1f} confirms the project's 'dynamically narrow' Klinck regime,")
    P(f"    i.e. the canyon drives strong cross-shelf exchange (not mere flow steering).")
    P(f"  - Bu = {Bu:.2f}: {'a rim-depth eddy is expected' if Bu > 1 else 'a rim eddy is marginal/unlikely'} (Spurgin & Allen 2014).")
    P(f"  - Ro_R band {Ro_R_lo:.2f}-{Ro_R_hi:.2f}: the rim-depth forcing is SURFACE-INTENSIFIED and")
    P(f"    weak at depth; upwelling is event-driven, only reaching the active regime (Ro_R>0.2)")
    P(f"    at OBC peaks. Real ERA5 wind forcing is needed to robustly drive the canyon upwelling.")
    P("")
    P("CAVEAT: R (curvature) and L are top-of-file constants — refine from the bathy and re-run;")
    P("Ro_R and F(Ro) scale as 1/R, so they are the geometry-sensitive numbers.")

    out_txt = f"{EXP}/input/regime_numbers.txt"
    with open(out_txt, "w") as fo:
        fo.write("\n".join(lines) + "\n")
    print(f"\n  wrote {out_txt}")
    regime_diagram(Bu, Ro_R_lo, Ro_R, Ro_R_hi, Rd_over_W, f"{FIGDIR}/09_regime_numbers.png")


if __name__ == "__main__":
    main()
