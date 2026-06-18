#!/usr/bin/env python3
"""
Phase 1 / Task 1.2 — fix horizontal resolution from a physical criterion.

Compute the first-mode baroclinic Rossby radius of deformation Rd from a representative
WOA23 T,S profile over the Todos Santos canyon/slope, then set the target dx (rule dx <= Rd/4;
sub-km for submesoscale canyon dynamics). Also proposes a stretched vertical grid (delZ)
refined near the surface and near the canyon-rim depth, and a CFL-based deltaT.

Data: local WOA23 monthly climatology in PAC_MEX/relax/WOA23 (no download needed).
Rd via WKB mode-1:  Rd1 = (1/(|f|*pi)) * integral( N dz )  over the water column.

Run:  conda activate copernicus
      python verification/canyon_mx/tools/02_resolution.py
"""
import numpy as np
import netCDF4 as nc
import gsw

WOA = "/LUSTRE/HOME/esteban/PAC_MEX/relax/WOA23"
GMRT = "/LUSTRE/HOME/esteban/batimetria_ensenada/gmrt_ensenada.grd"
# representative deep-slope point west of the canyon head (open-ocean stratification)
LON0, LAT0 = -117.05, 31.78
MONTHS = [1, 4, 7, 10]   # winter / spring-upwelling / summer / autumn
HDOM = 1750.0            # domain max depth -> cap the deformation-radius integral here
HRIM = 400.0             # canyon depth scale (rim -> upper floor) for the canyon-scale Rd


def profile(month):
    dt = nc.Dataset(f"{WOA}/WOA23_TEMP_m{month:02d}.nc")
    ds = nc.Dataset(f"{WOA}/WOA23_SALT_m{month:02d}.nc")
    lon = dt.variables["lon"][:]; lat = dt.variables["lat"][:]; dep = dt.variables["depth"][:]
    i = int(np.argmin(np.abs(lon - LON0))); j = int(np.argmin(np.abs(lat - LAT0)))
    t = np.array(dt.variables["TEMP"][:, j, i], dtype="f8")   # in-situ T [degC]
    s = np.array(ds.variables["SALT"][:, j, i], dtype="f8")   # practical salinity
    good = np.isfinite(t) & np.isfinite(s) & (dep <= HDOM)    # cap at domain depth
    return dep[good], t[good], s[good]


def rossby(month):
    z_dep, t, sp = profile(month)
    z = -z_dep                                   # height (negative down)
    p = gsw.p_from_z(z, LAT0)
    SA = gsw.SA_from_SP(sp, p, LON0, LAT0)
    CT = gsw.CT_from_t(SA, t, p)
    N2, p_mid = gsw.Nsquared(SA, CT, p, lat=LAT0)
    N = np.sqrt(np.clip(N2, 0, None))
    z_mid = gsw.z_from_p(p_mid, LAT0)
    f = gsw.f(LAT0)
    H = z_dep[-1]                                 # deepest valid level (<= HDOM)
    # WKB first-mode deformation radius over the domain depth
    Rd1 = np.trapezoid(N, -z_mid) / (np.pi * abs(f))
    # canyon-scale deformation radius: N over the upper HRIM m, times HRIM / |f|
    upper = -z_mid <= HRIM
    Ncan = np.nanmean(N[upper]) if upper.any() else np.nanmean(N)
    Rd_can = Ncan * HRIM / abs(f)
    c1 = abs(f) * Rd1                             # mode-1 internal phase speed
    return dict(month=month, H=H, f=f, Nmean=np.nanmean(N), Nmax=np.nanmax(N),
                Rd1=Rd1, Rd_can=Rd_can, c1=c1)


def canyon_arm_width():
    """Measure the cross-canyon (N-S) width of the incision from GMRT, at a few longitudes."""
    d = nc.Dataset(GMRT)
    xr = d.variables["x_range"][:]; yr = d.variables["y_range"][:]
    ncol, nrow = [int(v) for v in d.variables["dimension"][:]]
    z = np.array(d.variables["z"][:], dtype="f8").reshape(nrow, ncol)
    lon = np.linspace(xr[0], xr[1], ncol); lat = np.linspace(yr[1], yr[0], nrow)
    dy_km = abs(lat[1] - lat[0]) * 110.54
    widths = []
    for lon0 in (-116.85, -116.92, -117.00, -117.08):
        i = int(np.argmin(np.abs(lon - lon0)))
        col = z[:, i]
        wet = col < 0
        if wet.sum() < 20:
            continue
        trough = np.nanmin(col)
        # local "rim/shoulder" = median of the wet column; width where below the midpoint
        rim = np.nanmedian(col[wet])
        mid = 0.5 * (trough + rim)
        w = (col < mid).sum() * dy_km
        widths.append((lon0, -trough, w))
    return widths, dy_km


def vertical_grid(Htot=1750.0, dz_top=5.0, dz_bot=75.0, rim=200.0):
    """Stretched delZ: ~dz_top near surface, finer through the rim band, ~dz_bot at depth."""
    delz = []
    z = 0.0
    while z < Htot:
        # smooth tanh stretch from dz_top to dz_bot, with extra refinement around the rim
        frac = z / Htot
        dz = dz_top + (dz_bot - dz_top) * 0.5 * (1 + np.tanh((z - 350.0) / 250.0))
        if rim * 0.4 < z < rim * 1.6:            # keep cells <=25 m across the canyon rim band
            dz = min(dz, 25.0)
        delz.append(dz); z += dz
    return np.array(delz)


def main():
    print(f"Site profile point: lon {LON0}, lat {LAT0}  (Rd integral capped at {HDOM:.0f} m = domain depth)")
    res = [rossby(m) for m in MONTHS]
    print("\n month   H[m]   f[s-1]     Nmean[s-1]  Rd1(WKB)[km]  Rd_canyon[km]  c1[m/s]")
    for r in res:
        print(f"  {r['month']:2d}   {r['H']:6.0f}  {r['f']:.3e}   {r['Nmean']:.2e}"
              f"     {r['Rd1']/1e3:6.2f}        {r['Rd_can']/1e3:6.2f}      {r['c1']:.3f}")
    Rd1 = np.mean([r["Rd1"] for r in res])
    Rd_can = np.mean([r["Rd_can"] for r in res])
    c1max = max(r["c1"] for r in res)
    print(f"\n  mean Rd1 (WKB mode-1, to {HDOM:.0f} m) = {Rd1/1e3:.1f} km")
    print(f"  mean Rd_canyon (N over upper {HRIM:.0f} m) = {Rd_can/1e3:.1f} km")
    print(f"  -> dx <= Rd/4 gives {Rd1/4/1e3:.1f} km, trivially satisfied; NOT the binding criterion.")

    # measured canyon geometry sets the binding resolution criterion
    widths, dy_km = canyon_arm_width()
    print(f"\n  canyon cross-sections (native GMRT dy = {dy_km*1e3:.0f} m):")
    for lon0, dep, w in widths:
        print(f"    lon {lon0:7.2f}:  trough {dep:5.0f} m,  incision width ~ {w:.1f} km")
    Wmin = min(w for _, _, w in widths)
    print(f"  narrowest incision ~ {Wmin:.1f} km  ->  for >=8-10 cells across, dx <= {Wmin/9:.2f} km")
    print(f"  internal-tide floor (Aslam 2017, dendritic canyon): dx <= 1.5 km")
    print(f"  Rd >> canyon width ({Rd_can/1e3:.0f} km >> {Wmin:.1f} km): dynamically NARROW canyon "
          f"(Klinck 1996 strong-exchange regime).")

    # chosen resolution (sub-km, submesoscale canyon) -> binding = canyon geometry
    dx_km = 0.30
    print(f"\n  CHOSEN dx = {dx_km:.2f} km  (binding: resolve {Wmin:.1f} km arms with ~{Wmin/dx_km:.0f} "
          f"cells; << internal-tide floor; dx << Rd)")

    # domain grid count for the LON/LAT box of 01_site_domain.py
    latm = 31.785
    Lx = (-116.58 - -117.30) * 111.32 * np.cos(np.deg2rad(latm))
    Ly = (32.00 - 31.57) * 110.54
    Nx = int(np.ceil(Lx / dx_km)); Ny = int(np.ceil(Ly / dx_km))
    print(f"  domain {Lx:.1f} x {Ly:.1f} km  ->  Nx~{Nx}, Ny~{Ny} cells at dx={dx_km} km")

    # vertical grid
    delz = vertical_grid()
    print(f"\n  vertical: Nr={delz.size} levels to {delz.sum():.0f} m; "
          f"delZ {delz[0]:.0f} m (surf) .. {delz[-1]:.0f} m (bottom); "
          f"min in rim band = {delz.min():.0f} m")
    out = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx/input/delZ_proposed.txt"
    with open(out, "w") as fo:
        fo.write("# canyon_mx proposed delZ [m], Nr=%d, sum=%.1f m (02_resolution.py)\n"
                 % (delz.size, delz.sum()))
        fo.write(", ".join(f"{v:.2f}" for v in delz) + "\n")
    print(f"  wrote {out}")

    # CFL: implicit free surface assumed -> binding speed = advection + internal-wave/NH
    U = 0.6; cmax = max(c1max, 1.0)
    dt_cfl = 0.5 * dx_km * 1e3 / (U + cmax)
    print(f"\n  CFL (implicit free surface): U+c ~ {U+cmax:.2f} m/s -> deltaT <= {dt_cfl:.0f} s")
    print(f"  CHOSEN deltaT = 30 s (conservative for non-hydrostatic; refine via CFL monitor in Phase 2)")
    print(f"  NOTE: barotropic sqrt(gH)~{np.sqrt(9.81*1750):.0f} m/s requires IMPLICIT free surface "
          f"(implicitFreeSurface/nonlinFreeSurf), else explicit deltaT<{dx_km*1e3/np.sqrt(9.81*1750):.1f} s")


if __name__ == "__main__":
    main()
