# 02 — Forcing & nesting (realistic upgrade)

Status of the three realistic-forcing components (plan spec: "anidada en ECCO/LLC4320,
forzada con vientos y mareas"). See [00_methods_canyon.md](00_methods_canyon.md) §3 for the
nesting methodology (Mason 2010 offline recipe; Chapman/Marchesiello OBC).

## 1. GLORYS nesting — DONE ✅

- **Product:** CMEMS GLORYS12V1 reanalysis, daily, 1/12° — `cmems_mod_glo_phy_my_0.083deg_P1D-m`
  (thetao, so, uo, vo, zos). Window **2020-04-01…16** (upwelling season). Subset box
  lon[-117.55,-116.40] lat[31.35,32.15], depth→2000 m. Download: `tools/06_download_glorys.py`
  → `data_raw/glorys_canyon_2020-04.nc` (16×40×9×14).
- **IC + OBC build:** `tools/07_gendata_glorys.py`. Fills GLORYS land NaN by **horizontal
  nearest-neighbour per level + vertical carry-down** of all-NaN deep levels (the deep GLORYS
  levels are entirely below the local seabed in this small box — missing this gave NaN in
  `tRef`/`T_ini` and an instant blow-up). Interpolates to the model grid:
  - IC (day-0): `T_ini S_ini U_ini V_ini Eta_ini .bin` (3D + SSH).
  - OBC: time-varying W/N/S faces `OB{W,N,S}{t,s,u,v}.bin`, 16 daily records each,
    cycled via `periodicExternalForcing` (`externForcingPeriod`=86400, `Cycle`=16 d).
- **OBC scheme:** `useOBCSprescribe=.TRUE.` + `useOBCSsponge` (relax T/S/U/V to GLORYS over a
  15-cell margin; T/S use the U/V relax timescales — there is **no** `Trelaxobcs` namelist
  param) + `useOBCSbalance`. East face is the coast (closed).
- **Result:** 2-day nested run **PASS** (`validate_fwd.py`): ended Normally, no NaN, ke_mean
  ~1.3×10⁻³ (settles), maintains the equatorward California Current (V~-0.3 m/s) with a coastal
  temperature front. Fig `docs/figs/05_glorys_nested.png`.
- **Gotchas:** `nonlinFreeSurf=3` needs the `NONLIN_FRSURF` cpp flag (not compiled) → use linear
  free surface. Start IC velocities/SSH from GLORYS works once the NaN fill is correct.

## 2. ERA5 winds (EXF) — UNBLOCKED, not yet wired ⚙️

- CDS API configured: `~/.cdsapirc` (url `https://cds.climate.copernicus.eu/api`), `cdsapi`
  installed in the `copernicus` env, client authenticates OK.
- TODO: add `exf`+`cal` to `packages.conf` (recompile), download ERA5 `10m_u/v_component_of_wind`
  (+ heat/freshwater fluxes if desired) over the box+window, write EXF input, set `useEXF`,
  `data.exf`. This adds the upwelling-driving wind on top of the GLORYS subtidal circulation.

## 3. Tides (TPXO/FES at OBC) — BLOCKED ⛔

- No local TPXO/FES data; needs registration (TPXO9-atlas, free academic, or FES2014 via AVISO).
- For a ~72 km coastal domain tides must enter through the **open boundaries** (the body-force
  tidal potential is negligible at this scale), via `ALLOW_OBCS_TIDES` (currently `#undef` in
  `OBCS_OPTIONS.h`) + `OBCS_tidalPeriod` + tidal elevation/velocity OB files from TPXO.
