#!/usr/bin/env python3
"""
Phase 1bis / domain enlargement — IC + time-varying OBC from GLORYS on the STRETCHED grid.

Same one-way nesting method as 07_gendata_glorys.py, adapted to the enlarged NON-UNIFORM
grid: reads real cell centres from input/delX.bin, input/delY.bin + input/grid_meta.txt
(box origin), instead of a uniform 0.30 km lon/lat lattice. Writes IC (T/S/U/V/Eta_ini.bin),
OBC (OB{W,N,S}{t,s,u,v}.bin, 16 daily records), and rewrites input/data (delXFile/delYFile,
recomputed tRef/sRef) + input/data.obcs (OB indices NY/NX).

Run:  conda activate copernicus
      python verification/canyon_mx/tools/07b_gendata_glorys_stretch.py
"""
import numpy as np
import xarray as xr
from scipy.interpolate import RegularGridInterpolator, griddata

EXP = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx"
GLO = "/LUSTRE/HOME/esteban/canyon-mx/data_raw/glorys_canyon_2020-04.nc"
F0 = 7.681e-5
DAYSEC = 86400.0


def read_grid_meta():
    m = {}
    for line in open(f"{EXP}/input/grid_meta.txt"):
        if line.startswith("LON_W"):
            m["LON_W"], m["LON_E"], m["LAT_S"], m["LAT_N"] = map(float, line.split("=")[1].split())
        elif line.startswith("KMLON"):
            m["KMLON"], m["KMLAT"] = map(float, line.split("=")[1].split())
    dx = np.fromfile(f"{EXP}/input/delX.bin", dtype=">f4").astype("f8")
    dy = np.fromfile(f"{EXP}/input/delY.bin", dtype=">f4").astype("f8")
    return m, dx, dy


def model_grid():
    m, dx, dy = read_grid_meta()
    lon_c = m["LON_W"] + (np.cumsum(dx) - dx / 2.0) / 1e3 / m["KMLON"]
    lat_c = m["LAT_S"] + (np.cumsum(dy) - dy / 2.0) / 1e3 / m["KMLAT"]
    delz = np.array([float(v) for v in open(f"{EXP}/input/delZ_proposed.txt")
                     .read().splitlines()[-1].replace(",", " ").split()])
    zc = np.cumsum(delz) - delz / 2.0
    return lon_c, lat_c, zc, delz, dx, dy


def fill_level(field2d, glon, glat):
    LO, LA = np.meshgrid(glon, glat)
    mm = np.isfinite(field2d)
    if mm.all():
        return field2d
    return griddata((LO[mm], LA[mm]), field2d[mm], (LO, LA), method="nearest")


def interpolator(ds, var, t, glon, glat, gdep):
    cube = ds[var].isel(time=t).values.astype("f8")
    last = None
    for k in range(cube.shape[0]):
        if np.isfinite(cube[k]).any():
            cube[k] = fill_level(cube[k], glon, glat); last = cube[k]
        else:
            cube[k] = last
    return RegularGridInterpolator((gdep, glat, glon), cube,
                                   bounds_error=False, fill_value=None)


def main():
    ds = xr.open_dataset(GLO)
    glon = ds.longitude.values; glat = ds.latitude.values; gdep = ds.depth.values
    nt = ds.sizes["time"]
    lon_c, lat_c, zc, delz, dx, dy = model_grid()
    NX, NY, Nr = lon_c.size, lat_c.size, zc.size
    print(f"model grid {NX}x{NY}x{Nr}; lon[{lon_c[0]:.3f},{lon_c[-1]:.3f}] "
          f"lat[{lat_c[0]:.3f},{lat_c[-1]:.3f}]")

    LON3, LAT3 = np.meshgrid(lon_c, lat_c)
    def pts3d(z): return np.column_stack([np.full(LON3.size, z), LAT3.ravel(), LON3.ravel()])
    bnd = {"W": (lon_c[0]*np.ones(NY), lat_c),
           "N": (lon_c, lat_c[-1]*np.ones(NX)),
           "S": (lon_c, lat_c[0]*np.ones(NX)),
           "E": (lon_c[-1]*np.ones(NY), lat_c)}   # east col i=Nx (open only at SE corner)

    def w(arr, name): arr.astype(">f4").tofile(f"{EXP}/input/{name}")

    vmap = {"T": "thetao", "S": "so", "U": "uo", "V": "vo"}
    for short, gv in vmap.items():
        itp = interpolator(ds, gv, 0, glon, glat, gdep)
        out = np.empty((Nr, NY, NX))
        for k, z in enumerate(zc):
            out[k] = itp(pts3d(z)).reshape(NY, NX)
        w(out, f"{short}_ini.bin")
    zos = fill_level(ds.zos.isel(time=0).values.astype("f8"), glon, glat)
    itp = RegularGridInterpolator((glat, glon), zos, bounds_error=False, fill_value=None)
    eta = itp(np.column_stack([LAT3.ravel(), LON3.ravel()])).reshape(NY, NX)
    w(eta, "Eta_ini.bin")
    print(f"IC written. SSH {eta.min():.3f}..{eta.max():.3f} m")

    tRef = np.array([interpolator(ds, "thetao", 0, glon, glat, gdep)(pts3d(z)).mean() for z in zc])
    sRef = np.array([interpolator(ds, "so", 0, glon, glat, gdep)(pts3d(z)).mean() for z in zc])

    nbnd = {"W": NY, "N": NX, "S": NX, "E": NY}
    buf = {f"OB{f}{v}": np.empty((nt, Nr, nbnd[f])) for f in "WNSE" for v in "tsuv"}
    for t in range(nt):
        itps = {v: interpolator(ds, g, t, glon, glat, gdep)
                for v, g in [("t", "thetao"), ("s", "so"), ("u", "uo"), ("v", "vo")]}
        for f in "WNSE":
            blon, blat = bnd[f]
            for v in "tsuv":
                for k, z in enumerate(zc):
                    pts = np.column_stack([np.full(blon.size, z), blat, blon])
                    buf[f"OB{f}{v}"][t, k] = itps[v](pts)
    for name, a in buf.items():
        w(a, f"{name}.bin")
    print(f"OBC written: {len(buf)} files, {nt} daily records each.")

    def fmt(a): return ",\n      ".join(", ".join(f"{v:.4f}" for v in a[k:k+8])
                                        for k in range(0, len(a), 8))

    # OB index vectors masked by the bathymetry: a boundary point over LAND gets index 0
    # (no OB). The N boundary crosses the diagonal Baja coast -> its eastern half is land.
    bathy = np.fromfile(f"{EXP}/input/bathy.bin", dtype=">f4").reshape(NY, NX)
    wet = bathy < 0
    obW = np.where(wet[:, 0], 1, 0)              # west col i=0
    obS = np.where(wet[0, :], 1, 0)              # south row j=0
    obN = np.where(wet[NY - 1, :], -1, 0)        # north row j=Ny-1
    obE = np.where(wet[:, NX - 1], -1, 0)        # east col i=Nx-1 (-1 = east domain border)
    def rle(a):                                  # Fortran namelist run-length: n*val
        a = list(a); out = []; i = 0
        while i < len(a):
            j = i
            while j < len(a) and a[j] == a[i]:
                j += 1
            out.append(f"{j-i}*{a[i]}" if j - i > 1 else f"{a[i]}")
            i = j
        return ", ".join(out)
    print(f"OB masked: West wet {obW.astype(bool).sum()}/{NY}, "
          f"South wet {(obS!=0).sum()}/{NX}, North wet {(obN!=0).sum()}/{NX}, "
          f"East wet {(obE!=0).sum()}/{NY} (SE corner)")
    endtime = nt * DAYSEC                  # full ERA5/OBC window (16 days) to capture the upwelling event
    data = f"""# canyon_mx forward (REALISTIC, ENLARGED stretched grid): GLORYS12-nested.
# Generated by tools/07b_gendata_glorys_stretch.py  (window 2020-04, daily OBC)
 &PARM01
 viscAh=0.5,
 viscC2smag=2.2,
 viscAr=1.E-4,
 diffKhT=0.5,
 diffKhS=0.5,
 implicitViscosity=.TRUE.,
 implicitDiffusion=.TRUE.,
 eosType='JMD95Z',
 rhoNil=1027.,
 gravity=9.81,
 implicitFreeSurface=.TRUE.,
 exactConserv=.TRUE.,
 nonHydrostatic=.TRUE.,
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
 cg3dMaxIters=100,
 cg3dTargetResidual=1.E-7,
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
 delXFile='delX.bin',
 delYFile='delY.bin',
 xgOrigin=0.,
 ygOrigin=0.,
 delR={fmt(delz)},
 &

 &PARM05
 bathyFile='bathy.bin',
 diffKrFile='diffKr.bin',
 zonalWindFile='windx.bin',
 meridWindFile='windy.bin',
 hydrogThetaFile='T_ini.bin',
 hydrogSaltFile='S_ini.bin',
 uVelInitFile='U_ini.bin',
 vVelInitFile='V_ini.bin',
 pSurfInitFile='Eta_ini.bin',
 &
"""
    open(f"{EXP}/input/data", "w").write(data)

    obcs = f"""# Open boundaries for canyon_mx (REALISTIC ENLARGED, GLORYS-prescribed + sponge).
# Coast on EAST -> East closed; West/North/South open and PRESCRIBED from GLORYS.
 &OBCS_PARM01
 OB_Iwest  = {rle(obW)},
 OB_Jsouth = {rle(obS)},
 OB_Jnorth = {rle(obN)},
 OB_Ieast  = {rle(obE)},
 useOBCSprescribe=.TRUE.,
 OBWtFile='OBWt.bin', OBWsFile='OBWs.bin', OBWuFile='OBWu.bin', OBWvFile='OBWv.bin',
 OBNtFile='OBNt.bin', OBNsFile='OBNs.bin', OBNuFile='OBNu.bin', OBNvFile='OBNv.bin',
 OBStFile='OBSt.bin', OBSsFile='OBSs.bin', OBSuFile='OBSu.bin', OBSvFile='OBSv.bin',
 OBEtFile='OBEt.bin', OBEsFile='OBEs.bin', OBEuFile='OBEu.bin', OBEvFile='OBEv.bin',
 OBNptrFile(1)='OBNptr.bin', OBSptrFile(1)='OBSptr.bin',
 OBWptrFile(1)='OBWptr.bin', OBEptrFile(1)='OBEptr.bin',
 useOBCSsponge=.TRUE.,
 useLinearSponge=.FALSE.,
 OBCSsponge_Theta=.TRUE.,
 OBCSsponge_Salt=.TRUE.,
 useOBCSbalance=.TRUE.,
 OBCS_balanceFacW=1.,
 OBCS_balanceFacN=1.,
 OBCS_balanceFacS=1.,
 OBCS_balanceFacE=1.,
 OBCS_monitorFreq=1800.,
 &

 &OBCS_PARM02
 &

# sponge: relax U/V (and T/S via flags) toward GLORYS over a ~6-cell (~8 km) margin.
# THIN config (08_compare_obc.py study): 6 cells beats 15 on the stretched grid -- 15 cells
# fall in the large stretched cells (~22 km band) and impose coarse GLORYS far inside; 6 cells
# (~8 km) + softer bound relax keep the interior clean without the prescribe-only reflections.
 &OBCS_PARM03
 spongeThickness=6,
 Urelaxobcsinner=1800.E0,
 Urelaxobcsbound=600.E0,
 Vrelaxobcsinner=1800.E0,
 Vrelaxobcsbound=600.E0,
 &
"""
    open(f"{EXP}/input/data.obcs", "w").write(obcs)
    print(f"rewrote input/data (delXFile/delYFile) and input/data.obcs "
          f"(OB_Iwest={NY}, OB_Jsouth/north={NX}); endTime={nt} d")


if __name__ == "__main__":
    main()
