#!/usr/bin/env python3
"""
Phase 2 (realistic upgrade) — build IC + time-varying OBC from GLORYS (one-way nesting).

Reads the GLORYS subset, fills land (NaN) by nearest-neighbour per level, interpolates to the
canyon_mx model grid, and writes:
  IC (day-0):  T_ini.bin S_ini.bin U_ini.bin V_ini.bin Eta_ini.bin
  OBC (16 daily records, W/N/S faces):  OB{W,N,S}{t,s,u,v}.bin
and rewrites input/data and input/data.obcs for the prescribed-boundary nested run.

Layout (MITgcm, f4 big-endian, readBinaryPrec=32):
  3D IC      : (Nr,Ny,Nx)   x fastest
  2D SSH     : (Ny,Nx)
  OBW[var]   : (Ntime,Nr,Ny)   ; OBN/OBS[var] : (Ntime,Nr,Nx)

Run:  conda activate copernicus
      python verification/canyon_mx/tools/07_gendata_glorys.py
"""
import numpy as np
import xarray as xr
from scipy.interpolate import RegularGridInterpolator, griddata

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
GLO = "/LUSTRE/HOME/esteban/canyon-mx/data_raw/glorys_canyon_2020-04.nc"
NX, NY = 240, 160
LAT_C = 31.783
DLON = 0.300 / (111.320 * np.cos(np.deg2rad(LAT_C)))
DLAT = 0.300 / 110.540
LON0 = -116.58 - NX * DLON
LAT0 = 31.566
F0 = 7.681e-5
DAYSEC = 86400.0


def model_grid():
    lon_c = LON0 + (np.arange(NX) + 0.5) * DLON
    lat_c = LAT0 + (np.arange(NY) + 0.5) * DLAT
    delz = np.array([float(v) for v in open(f"{EXP}/input/delZ_proposed.txt")
                     .read().splitlines()[-1].replace(",", " ").split()])
    zc = np.cumsum(delz) - delz / 2.0
    return lon_c, lat_c, zc, delz


def fill_level(field2d, glon, glat):
    """Nearest-neighbour fill of NaN (land) over a GLORYS level."""
    LO, LA = np.meshgrid(glon, glat)
    m = np.isfinite(field2d)
    if m.all():
        return field2d
    return griddata((LO[m], LA[m]), field2d[m], (LO, LA), method="nearest")


def interpolator(ds, var, t, glon, glat, gdep):
    """Return a RegularGridInterpolator over (depth,lat,lon) for filled GLORYS var at time t.
    Horizontal nearest-fill per level, then vertical fill: deep levels that are entirely land
    (below the local seabed -> all-NaN) inherit the deepest valid level above them."""
    cube = ds[var].isel(time=t).values.astype("f8")          # (depth,lat,lon)
    last = None
    for k in range(cube.shape[0]):
        if np.isfinite(cube[k]).any():
            cube[k] = fill_level(cube[k], glon, glat)
            last = cube[k]
        else:                                                # all-NaN level -> carry down
            cube[k] = last
    return RegularGridInterpolator((gdep, glat, glon), cube,
                                   bounds_error=False, fill_value=None)


def main():
    ds = xr.open_dataset(GLO)
    glon = ds.longitude.values; glat = ds.latitude.values; gdep = ds.depth.values
    nt = ds.sizes["time"]
    lon_c, lat_c, zc, delz = model_grid()
    Nr = zc.size

    # ---- target point sets -----------------------------------------------------------
    LON3, LAT3 = np.meshgrid(lon_c, lat_c)                    # (Ny,Nx)
    def pts3d(zlev):                                          # full-grid points at one level
        return np.column_stack([np.full(LON3.size, zlev), LAT3.ravel(), LON3.ravel()])
    # boundary horizontal point lists
    bnd = {
        "W": (lon_c[0] * np.ones(NY), lat_c),                # west: i=0, all j
        "N": (lon_c, lat_c[-1] * np.ones(NX)),               # north: j=Ny-1, all i
        "S": (lon_c, lat_c[0] * np.ones(NX)),                # south: j=0, all i
    }

    def w(arr, name):
        arr.astype(">f4").tofile(f"{EXP}/input/{name}")

    # ---- IC (t=0): full 3D interpolation --------------------------------------------
    vmap = {"T": "thetao", "S": "so", "U": "uo", "V": "vo"}
    for short, gv in vmap.items():
        itp = interpolator(ds, gv, 0, glon, glat, gdep)
        out = np.empty((Nr, NY, NX))
        for k, z in enumerate(zc):
            out[k] = itp(pts3d(z)).reshape(NY, NX)
        w(out, f"{short}_ini.bin")
    # SSH
    zos = fill_level(ds.zos.isel(time=0).values.astype("f8"), glon, glat)
    itp = RegularGridInterpolator((glat, glon), zos, bounds_error=False, fill_value=None)
    eta = itp(np.column_stack([LAT3.ravel(), LON3.ravel()])).reshape(NY, NX)
    w(eta, "Eta_ini.bin")
    print(f"IC written. SSH {eta.min():.3f}..{eta.max():.3f} m")

    # reference profiles (domain+time mean) for EOS/defaults
    tRef = np.array([interpolator(ds, "thetao", 0, glon, glat, gdep)(pts3d(z)).mean() for z in zc])
    sRef = np.array([interpolator(ds, "so", 0, glon, glat, gdep)(pts3d(z)).mean() for z in zc])

    # ---- OBC: all times, each face --------------------------------------------------
    nbnd = {"W": NY, "N": NX, "S": NX}
    buf = {f"OB{f}{v}": np.empty((nt, Nr, nbnd[f])) for f in "WNS" for v in "tsuv"}
    for t in range(nt):
        itps = {v: interpolator(ds, g, t, glon, glat, gdep)
                for v, g in [("t", "thetao"), ("s", "so"), ("u", "uo"), ("v", "vo")]}
        for f in "WNS":
            blon, blat = bnd[f]
            for v in "tsuv":
                for k, z in enumerate(zc):
                    pts = np.column_stack([np.full(blon.size, z), blat, blon])
                    buf[f"OB{f}{v}"][t, k] = itps[v](pts)
    for name, a in buf.items():
        w(a, f"{name}.bin")
    print(f"OBC written: {len(buf)} files, {nt} daily records each.")

    # ---- rewrite data (IC files + periodic OBC forcing) -----------------------------
    def fmt(a): return ",\n      ".join(", ".join(f"{v:.4f}" for v in a[k:k+8])
                                        for k in range(0, len(a), 8))
    endtime = 2 * DAYSEC
    data = f"""# canyon_mx forward (REALISTIC): GLORYS12-nested, Todos Santos canyon.
# Generated by tools/07_gendata_glorys.py  (window 2020-04, daily OBC)
 &PARM01
 viscAh=0.5,
 viscC2smag=2.2,
 viscAr=1.E-4,
 diffKhT=0.5,
 diffKrT=1.E-5,
 diffKhS=0.5,
 diffKrS=1.E-5,
 ivdc_kappa=10.,
 implicitDiffusion=.TRUE.,
 eosType='JMD95Z',
 rhoNil=1027.,
 gravity=9.81,
 implicitFreeSurface=.TRUE.,
 exactConserv=.TRUE.,
 nonHydrostatic=.FALSE.,
 staggerTimeStep=.TRUE.,
 tempAdvScheme=33,
 saltAdvScheme=33,
 no_slip_sides=.FALSE.,
 no_slip_bottom=.FALSE.,
 bottomDragQuadratic=2.1E-3,
 saltStepping=.TRUE.,
 readBinaryPrec=32,
 writeBinaryPrec=32,
 f0={F0:.4e},
 beta=0.,
 selectCoriScheme=1,
 tRef={fmt(tRef)},
 sRef={fmt(sRef)},
 useSingleCpuIO=.TRUE.,
 &

 &PARM02
 cg2dMaxIters=1000,
 cg2dTargetResidual=1.E-9,
 &

 &PARM03
 nIter0=0,
 startTime=0.,
 endTime={endtime:.0f}.,
 deltaT=30.,
 chkptFreq=86400.,
 dumpFreq=10800.,
 monitorFreq=1800.,
 monitorSelect=2,
 periodicExternalForcing=.TRUE.,
 externForcingPeriod={DAYSEC:.0f}.,
 externForcingCycle={nt*DAYSEC:.0f}.,
 &

 &PARM04
 usingCartesianGrid=.TRUE.,
 delX={NX}*300.,
 delY={NY}*300.,
 xgOrigin=0.,
 ygOrigin=0.,
 delR={fmt(delz)},
 &

 &PARM05
 bathyFile='bathy.bin',
 hydrogThetaFile='T_ini.bin',
 hydrogSaltFile='S_ini.bin',
 uVelInitFile='U_ini.bin',
 vVelInitFile='V_ini.bin',
 pSurfInitFile='Eta_ini.bin',
 &
"""
    open(f"{EXP}/input/data", "w").write(data)

    obcs = """# Open boundaries for canyon_mx (REALISTIC, GLORYS-prescribed + sponge).
# Coast on EAST -> East closed; West/North/South open and PRESCRIBED from GLORYS.
 &OBCS_PARM01
 OB_Iwest  = 160*1,
 OB_Jsouth = 240*1,
 OB_Jnorth = 240*-1,
 useOBCSprescribe=.TRUE.,
 OBWtFile='OBWt.bin', OBWsFile='OBWs.bin', OBWuFile='OBWu.bin', OBWvFile='OBWv.bin',
 OBNtFile='OBNt.bin', OBNsFile='OBNs.bin', OBNuFile='OBNu.bin', OBNvFile='OBNv.bin',
 OBStFile='OBSt.bin', OBSsFile='OBSs.bin', OBSuFile='OBSu.bin', OBSvFile='OBSv.bin',
 useOBCSsponge=.TRUE.,
 useLinearSponge=.FALSE.,
 OBCSsponge_Theta=.TRUE.,
 OBCSsponge_Salt=.TRUE.,
 useOBCSbalance=.TRUE.,
 OBCS_balanceFacW=1.,
 OBCS_balanceFacN=1.,
 OBCS_balanceFacS=1.,
 OBCS_monitorFreq=1800.,
 &

 &OBCS_PARM02
 &

# sponge: relax U/V (and T/S via the OBCSsponge_Theta/Salt flags, same timescales)
# toward the prescribed GLORYS fields over a ~15-cell margin.
 &OBCS_PARM03
 spongeThickness=15,
 Urelaxobcsinner=1800.E0,
 Urelaxobcsbound=120.E0,
 Vrelaxobcsinner=1800.E0,
 Vrelaxobcsbound=120.E0,
 &
"""
    open(f"{EXP}/input/data.obcs", "w").write(obcs)
    print("rewrote input/data and input/data.obcs (realistic nested config, endTime=2 d)")


if __name__ == "__main__":
    main()
