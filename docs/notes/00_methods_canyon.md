# 00 — Methodological foundation: canyon modeling, exchange metric, nesting

> Phase 0 / Task 0.2 deliverable. Literature retrieved via Consensus on 2026-06-11.
> Three search threads → resolution & domain, cross-shelf exchange metric, OBC/nesting.
> Each finding carries its source URL. Decisions distilled at the bottom of each section,
> and consolidated in **Phase-0 decisions** at the end. See also [01_site_decision.md](01_site_decision.md).

---

## 1. Domain size, horizontal resolution, idealized vs. realistic

**Key findings**

- **Resolving the canyon's internal-tide field demands fine bathymetry.** A 500-m
  high-resolution model of the *dendritic* Whittard Canyon found that **≥1.5-km
  bathymetric resolution is required** to adequately resolve the semidiurnal internal
  tide in complex topography; progressively smoothing the grid reduced internal-tide
  generation and dissipation
  ([Aslam et al., 2017, *Prog. Oceanogr.*](https://consensus.app/papers/details/83b05c40650358fda8b10f6c9a8889ba/?utm_source=claude_desktop)).
  → Todos Santos is **two-armed (dendritic)**, so this lower bound applies directly.

- **The controlling dynamical ratio is canyon width / internal Rossby radius.** A
  *narrow* canyon (width ≲ Rd) drives strong cross-shelf exchange; a *wide* canyon
  merely steers the flow. Stratification limits the vertical extent of topographic
  influence
  ([Klinck, 1996, modeling study](https://consensus.app/papers/details/a19d01ad294a5a9484802d38b262ad17/?utm_source=claude_desktop)).
  → Resolution must resolve **both** the canyon width *and* the Rossby radius; sets the
  Phase-1 rule `dx ≤ Rd/4` and "≥O(10) cells across the canyon mouth".

- **Upwelling scaling hinges on isobath curvature at the upstream mouth.** Scale
  estimates for upwelling depth, deep vorticity and rim eddy depend on a Rossby number
  built from the **radius of curvature of the isobaths at the upstream canyon mouth**
  ([Allen & Hickey, 2010, *JGR*](https://consensus.app/papers/details/53e59788079b5141b8ab95042b8342b8/?utm_source=claude_desktop)).
  → The grid must resolve isobath curvature at the rim → argues for sub-km dx.

- **Non-hydrostatic effects are real over steep canyons.** A physical-vs-numerical
  (SCRUM) comparison over a simplified canyon found terrain-following truncation errors
  and **non-hydrostatic effects in the homogeneous case**
  ([Allen et al., 2003, *JGR*](https://consensus.app/papers/details/f6d2f83469c75e9ca34c9b4bbdc65007/?utm_source=claude_desktop)).
  → Confirms the plan's `nonHydrostatic=.TRUE.` choice for MITgcm (z-coordinate, avoids
  the terrain-following density-advection error entirely).

- **Idealized EBUS canyon configs run O(10–15 days) per event.** Eastern-boundary
  upwelling/downwelling canyon studies forced by alongshore wind, over three
  shelf-depth/slope bathymetries, analyzed transient→advective→relaxation phases and
  tracked particles over **15 days**
  ([Saldías & Allen, 2020, *JPO*](https://consensus.app/papers/details/646de205b12f597cb21a93a24720b4eb/?utm_source=claude_desktop);
  [Figueroa et al., 2025, *Ocean Sci.*](https://consensus.app/papers/details/3279c34bd1c456e28711d0e2bf58b3a2/?utm_source=claude_desktop)).
  The three-phase response (initial transient → "steady" advective → relaxation) is the
  canonical event structure
  ([Allen & Hickey, 2010](https://consensus.app/papers/details/53e59788079b5141b8ab95042b8342b8/?utm_source=claude_desktop)).

- **Realistic regional canyon models reproduce observed shelf exchange.** A realistic
  California Current System model (WA/BC) reproduced seasonal near-bottom density and
  along-shelf currents; canyon upwelling sourced water from **140–260 m**
  ([Connolly & Hickey, 2014, *JGR*](https://consensus.app/papers/details/c99fdee2e884568581efa4a561d10955/?utm_source=claude_desktop)).

**Decision (resolution & domain).** Target **dx ≈ 0.2–0.5 km** (sub-km, non-hydrostatic,
z-coordinate). Rationale: (a) ≥1.5-km floor to resolve the internal tide in dendritic
topography, then refine ~3–7× to resolve the two narrow arms with O(10) cells each and
the isobath curvature at the rim; (b) confirm against the baroclinic Rossby radius in
Phase 1 with `dx ≤ Rd/4`. Domain = the GMRT footprint (~76×52 km, see site note),
trimmed so open boundaries sit over the slope/deep water away from the canyon rim.
Event/analysis window **~10–15 days** of upwelling-favorable forcing after spin-up.

---

## 2. Cross-shelf exchange metric and the passive tracer

**Key findings**

- **Template study (MITgcm, idealized canyon, passive tracer).** A passive tracer with
  an **initially linear vertical profile** was upwelled by an idealized canyon;
  a canyon of width 5 % of the along-shelf length upwelled **25–89 % more tracer mass**
  onto the shelf than shelf-break upwelling, and **locally enhanced vertical diffusivity
  raised the canyon-upwelled tracer flux by up to 27 %**. They derive a scaling:
  tracer flux ∝ local concentration × vertical diffusivity × (scaled upwelling flux)
  ([Ramos-Musalem & Allen, 2018, *JPO*](https://consensus.app/papers/details/73c488e6565e5447a1805f6d83088b2e/?utm_source=claude_desktop)).
  Follow-ups show the **initial tracer profile shape** controls on-shelf distribution
  ([Ramos-Musalem & Allen, 2019, *JGR Oceans*](https://consensus.app/papers/details/503de398a3fa5bfc8508a9df1db3ca0a/?utm_source=claude_desktop))
  and the dissertation adds 10 nutrient/carbon/gas tracers + a downstream low-O₂/high-nutrient pool
  ([Ramos-Musalem, 2020, thesis](https://consensus.app/papers/details/244487c5ca5f55508ce0c770b10bc7ba/?utm_source=claude_desktop)).
  → **This is the exact methodological analogue of our project** (MITgcm + passive
  nutrient-proxy tracer + canyon upwelling), and the natural reference for the cost function.

- **Mechanism: canyons raise the local Rossby number → cross-isobath flow + mixing.**
  Review establishing that canyons reduce the local length scale, raise Ro, permit
  cross-isobath flow, and are hotspots of internal-tide-driven mixing; calls explicitly
  for **quantifying nutrient/carbon fluxes** through canyons
  ([Allen & Durrieu de Madron, 2009, *Ocean Sci.*](https://consensus.app/papers/details/1072764c008154ac9af3fa8668a64b22/?utm_source=claude_desktop)).

- **How fluxes are quantified in practice.** Onshore flux of saline slope water through a
  canyon raised volume-averaged shelf salinity by **0.1–0.2 psu**, and the canyon nitrate
  input was **30–60 % of locally wind-upwelled nitrate**
  ([Connolly & Hickey, 2014](https://consensus.app/papers/details/c99fdee2e884568581efa4a561d10955/?utm_source=claude_desktop)).
  A bulk model gives canyon-upwelling fluxes of **0.05–0.1 Sv**, scaling as forcing²,
  linearly with canyon depth, inversely with N
  ([Kämpf, 2007, *Cont. Shelf Res.*](https://consensus.app/papers/details/8947c0c134905832a069e399720e7617/?utm_source=claude_desktop)).
  Cross-shelf flow is the dominant pathway for shelf material budgets and is rotation-limited
  ([Brink, 2016, *Ann. Rev. Mar. Sci.*](https://consensus.app/papers/details/471f14f4f19d560bb3dbc5f9c8d9e26d/?utm_source=claude_desktop)).

**Decision (tracer + cost function).** Passive tracer = **nutrient proxy with an initial
linear profile increasing with depth** (low at surface, high over the slope), exactly as
Ramos-Musalem & Allen. Cost / objective functional:

> **ω = ∫∫ c · u⊥ dA dt** — the canyon-upwelled tracer transport through the shelf-break
> isobath section (target **~150–200 m** isobath, matching the 140–260 m upwelling source
> depths of Connolly & Hickey), integrated over the upwelling-event window.

This ω is the quantity the adjoint differentiates in Phase 5. Formalized in
`docs/notes/05_costfunction.md` (Phase 4).

---

## 3. Open-boundary conditions and nesting into a global product

**Key findings**

- **Best transparency = sponge + Orlanski radiation.** Comparing seven cross-shelf OBCs,
  the most wave-transparent was a **sponge at the outer edge with an Orlanski radiation
  condition** at the sponge's outer edge; the interior response is *highly sensitive* to
  the OBC implementation
  ([Chapman, 1985, *JPO*](https://consensus.app/papers/details/22df96fecfc855aaad50038e92e23c5e/?utm_source=claude_desktop);
  [Røed & Cooper, 1986](https://consensus.app/papers/details/c3291b17aad05061ae0a05b9ab6a0e34/?utm_source=claude_desktop)).

- **Adaptive radiation + nudging + barotropic volume constraint → multi-year-stable.**
  The foundational regional-OBC recipe: separate inward/outward fluxes, oblique radiation
  for outflow, adaptive nudging for inflow, and a **global correction of the normal
  barotropic velocity to conserve volume**
  ([Marchesiello, McWilliams & Shchepetkin, 2001, *Ocean Modelling*, ~1000 cites](https://consensus.app/papers/details/d0214a7c6dfa52d7a54b70f931a86805/?utm_source=claude_desktop)).

- **Offline one-way nesting recipe (directly transferable).** Build child boundary
  forcing by: **matching child topography to parent over a narrow transition zone**,
  correcting normal baroclinic+barotropic velocities for **volume conservation**, and
  using **high-frequency boundary updates** with careful parent-data interpolation; this
  minimizes rim currents and false reflections. Sensitivity tests cover wind-stress and
  density-structure perturbations in the boundary forcing
  ([Mason et al., 2010, *Ocean Modelling*](https://consensus.app/papers/details/b9a4cc98eef35b4d80bca516db7201d7/?utm_source=claude_desktop)).

- **Spin-up: expect a lateral "spin-up belt" and mixing-related biases.** A spatial
  spin-up belt extends **up to ~300 km / ~120 grid points** from inflow boundaries in
  CPM downscaling
  ([Roberge et al., 2024, *GMD*](https://consensus.app/papers/details/46fab40841125cf398178b17fc4cf142/?utm_source=claude_desktop));
  coupled regional MITgcm work warns that **too-large vertical mixing** degrades nutrient
  and oxygen fields
  ([Reale et al., 2020, *JAMES*](https://consensus.app/papers/details/f00671517eab513d97b856bd40ece6ce/?utm_source=claude_desktop)).
  → Keep open boundaries well away from the canyon rim; budget a spin-up before the
  analysis window; watch vertical-mixing tuning (relevant since κ_v is a control variable).

**Decision (nesting & OBC).**
- **Parent product:** **CMEMS Global Ocean Physics** (GLORYS reanalysis / analysis-forecast)
  via the already-installed `copernicusmarine` client, for IC + T/S/U/V/SSH open-boundary
  fields. This is the practical, locally-available equivalent of the plan's "ECCO/LLC4320"
  for a Mexican-margin downscaling. **Tides** added separately at the boundaries from
  TPXO/FES (M2, S2, K1, O1) — see `03_tides_notes.md` (Phase 2). LLC4320 noted as the
  submesoscale+tide alternative if higher-frequency boundaries are later needed.
- **OBC scheme in MITgcm:** `pkg/obcs` with **Orlanski radiation + OBCS sponge**
  (`useOBCSsponge=.TRUE.`), sponge width ~10–20 grid cells, **high-frequency boundary
  updates**, and an `OBCS_balance` volume correction. One-way (offline) nesting.

---

## Phase-0 decisions (consolidated — gate items)

| Item | Decision | Primary support |
|------|----------|-----------------|
| Coordinate / physics | z-coordinate, **non-hydrostatic** | Allen 2003; Allen & Hickey 2010 |
| Target horizontal resolution | **dx ≈ 0.2–0.5 km**, confirm `dx ≤ Rd/4` in Phase 1 | Aslam 2017; Klinck 1996; Allen & Hickey 2010 |
| Cells across canyon / internal tide | ≥O(10) across each arm; bathy floor ≤1.5 km | Aslam 2017 |
| Event/analysis window | ~10–15 days upwelling-favorable, post spin-up | Saldías 2020; Figueroa 2025 |
| **Exchange metric ω** | tracer transport ∫∫ c·u⊥ dA dt through the **~150–200 m isobath** | Ramos-Musalem 2018; Connolly 2014 |
| Tracer | passive nutrient proxy, **linear profile increasing with depth** | Ramos-Musalem 2018/2019 |
| Parent / nesting | CMEMS GLORYS via `copernicusmarine`, one-way offline; tides from TPXO/FES | Mason 2010; Marchesiello 2001 |
| OBC scheme | Orlanski radiation **+** OBCS sponge (~10–20 cells), HF updates, volume balance | Chapman 1985; Marchesiello 2001; Mason 2010 |
| Boundary placement / spin-up | boundaries over the slope, far from rim; budget spin-up; watch κ_v mixing | Roberge 2024; Reale 2020 |

**≥6 papers cited with URLs:** ✔ (14 distinct papers above).
