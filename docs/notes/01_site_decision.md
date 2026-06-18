# 01 — Site decision: Todos Santos Canyon, off Ensenada (Baja California, Pacific)

> Site fixed at Phase-0 time (user decision). Grid dimensions (Nx, Ny, Nr, dx, deltaT)
> are finalized in **Phase 1** after the Rossby-radius computation; this note records the
> site, the available bathymetry, and the domain footprint. See [00_methods_canyon.md](00_methods_canyon.md).

## Site

**Cañón de Todos Santos** (Todos Santos / Ensenada submarine canyon system), Pacific
margin of Baja California, Mexico — a **dendritic, two-armed** shelf-incising canyon
(`brazo norte` ≈ 31.74–31.77 °N, `brazo sur` ≈ 31.68–31.74 °N off the head near
−116.7…−116.9 °E). Eastern-boundary upwelling regime, maximizing methodological
comparability with the Saldías/Connolly/Allen canyon literature (the basis of the Phase-0
methods notes).

**Selection criteria (plan Task 1.1):**
- *Reliable bathymetry:* ✔ — GMRT (Global Multi-Resolution Topography) tile already
  staged locally at native ~50 m resolution (see below), plus GEBCO 2023 as fallback.
- *Validation data:* Pacific EBUS / California Current System has CTD, satellite altimetry,
  and CMEMS reanalysis coverage (Phase 3). Detailed obs inventory deferred to Phase 3.
- *Dynamical regime:* upwelling-favorable equatorward wind (NW), an eastern-boundary jet,
  and internal-tide generation over the canyon — the target processes for the adjoint.

## Bathymetry on hand

`data_raw/gmrt_ensenada.grd` (symlink → `/LUSTRE/HOME/esteban/batimetria_ensenada/gmrt_ensenada.grd`)

| Property | Value |
|----------|-------|
| Source | GMRT (max resolution) |
| Lon range | −117.351 … −116.550 °E (≈ 0.801°, ~76 km @ 31.8 °N) |
| Lat range | 31.550 … 32.020 °N (≈ 0.470°, ~52 km) |
| Depth range | −1728.2 m (deep) … +1061.0 m (land) |
| Native grid | 1459 × 1007 pts, spacing ~0.00055° lon × 0.00047° lat (~50 m) |

Fallback / wider context: `data_raw/GEBCO_2023.nc` (global, ~15 arc-sec).

## Domain footprint (cropped — `tools/01_site_domain.py`)

Bounding box trimmed inside the GMRT footprint so the open boundaries (N, S, W) sit over
the slope/deep water, with the coast as the eastern wall:

| | value |
|---|---|
| LON | −117.30 … −116.58 °E (open W … coast E) |
| LAT | 31.57 … 32.00 °N |
| Extent | ≈ 68.1 km (E–W) × 47.5 km (N–S) |
| Max ocean depth | ~1728 m (canyon) |
| Output | `data_raw/bathy_site.nc`, map `docs/figs/01_domain_bathy.png` |

The map confirms the eastern-boundary geometry: Bahía de Todos Santos shelf in the east,
canyon incising westward into ~1500 m water where the W boundary sits.

## Grid decision (Phase 1 / Task 1.2 — `tools/02_resolution.py`, WOA23 profile @ −117.05, 31.78)

**Deformation radius (binding-criterion check):**
- mode-1 WKB Rossby radius (integrated to the 1750 m domain depth) **Rd₁ ≈ 24.8 km**;
  canyon-scale Rd (N over upper 400 m) **≈ 48 km**; f = 7.68×10⁻⁵ s⁻¹.
- `dx ≤ Rd/4 ≈ 6 km` is therefore **trivially satisfied and NOT binding**. Since
  Rd (≈25–48 km) ≫ canyon width, the canyon is **dynamically narrow** → Klinck-1996
  strong cross-shelf-exchange regime (the regime of interest).

**Binding criterion = canyon geometry + internal tide.** Measured cross-canyon incision
width 7.5–12 km (narrowest ~7.5 km) → for ≥8–10 cells across, `dx ≤ 0.83 km`; internal-tide
floor (Aslam 2017, dendritic canyon) `dx ≤ 1.5 km`.

| Parameter | Value | Justification |
|-----------|-------|---------------|
| **dx = dy** | **0.30 km** | resolves 7.5 km arms with ~25 cells; ≪ 1.5 km internal-tide floor; ≪ Rd |
| **Nx × Ny** | **240 × 160** (tile-friendly; box ≈228×159 at 0.3 km, rounded up → 72×48 km) | MPI: 240=2³·3·5, 160=2⁵·5 factor cleanly for `sNx/sNy` in Phase-2 SIZE.h |
| **Nr** | **43** stretched levels to ~1816 m | refined: 9 m at surface, ≤25 m through the 80–320 m canyon-rim band, →75 m at depth (`input/delZ_proposed.txt`) |
| **deltaT** | **30 s** | CFL (U+c≈2.6 m/s) allows ≤59 s; conservative for non-hydrostatic. **Requires implicit free surface** (barotropic √(gH)≈131 m/s ⇒ explicit dt<2.3 s) |

**Remaining (Phase 2) refinements:** smooth/condition bathymetry + shaved cells to avoid
pressure-gradient noise; smooth the one delZ jump (25→37 m) at the rim-band edge; set the
exact MPI `sNx/sNy/nPx/nPy` in SIZE.h; confirm deltaT against the live CFL monitor.
