# canyon\_mx — Todos Santos Canyon: non-hydrostatic MITgcm + Tapenade adjoint

<p align="center">
  <img src="docs/figs/13_canyon_run.gif" width="700" alt="16-day forward simulation — surface speed and SSH over Todos Santos Canyon"/>
</p>

<p align="center">
  <em>16-day forward run: surface speed (m/s) and sea-surface height over the Todos Santos Canyon domain. Coastal upwelling develops on day 2; canyon-trapped waves modulate the along-shore jet throughout the simulation.</em>
</p>

---

High-resolution, **non-hydrostatic** regional MITgcm configuration of the **Todos Santos
submarine canyon** off Ensenada, Baja California (Pacific margin of Mexico). The model is
nested in GLORYS12 reanalysis, forced by ERA5 wind stress and tides, and carries a
**passive nutrient-proxy tracer**. An **adjoint built with Tapenade** maps the sensitivity
of cross-canyon deep tracer transport (the cost function **ω**) to wind stress,
stratification, and vertical diffusivity.

**Author:** Esteban Cruz Isidro  
**Platform:** ometeotl.atmosfera.unam.mx · Intel oneAPI 2022 · Intel MPI 2021.5  
**MITgcm:** checkpoint 68i (git.ecco-group.org)  
**Tapenade:** 3.16 (INRIA, reverse-mode AD)

---

## Table of contents

1. [Domain & bathymetry](#1-domain--bathymetry)
2. [Forward simulation](#2-forward-simulation)
3. [Passive tracer & cost function ω](#3-passive-tracer--cost-function-ω)
4. [Adjoint sensitivities](#4-adjoint-sensitivities)
5. [Repository structure](#5-repository-structure)
6. [Quick start](#6-quick-start)
7. [Build — forward model](#7-build--forward-model)
8. [Run — forward model](#8-run--forward-model)
9. [Tapenade adjoint tutorial](#9-tapenade-adjoint-tutorial)
10. [Pipeline phases & status](#10-pipeline-phases--status)

---

## 1. Domain & bathymetry

<p align="center">
  <img src="docs/figs/01_domain_bathy.png" width="680" alt="Domain bathymetry"/>
</p>

| Parameter | Value |
|-----------|-------|
| Domain | 252 × 288 × 56 (Nx × Ny × Nr) |
| Resolution | Δx = Δy = 300 m (stretched grid) |
| Depth range | 0 – 1728 m |
| MPI partition | 6 × 4 = 24 ranks (sNx=42, sNy=72) |
| Vertical levels | 56 z-levels, Δz 2 m (surface) → 100 m (deep) |
| Forcing | GLORYS12 IC + OBC · ERA5 wind stress |
| Nesting | 4 open boundaries (N, S, E, W) with OBCS sponge 6 cells |

<p align="center">
  <img src="docs/figs/03b_bathy_stretch.png" width="680" alt="Bathymetry after smoothing and rx0 conditioning"/>
</p>

> **Bathymetry processing** (`tools/03b_bathy_smooth_stretch.py`): GMRT 50 m
> bathymetry smoothed to rx0 < 0.25 via a diffusion-based operator, then
> linearly stretched to the 300 m grid. The steep canyon head is preserved;
> the rx0 slope parameter drops from 0.96 to 0.21.

---

## 2. Forward simulation

<p align="center">
  <img src="docs/figs/04_fwd_upwelling.png" width="680" alt="Day-1 coastal cooling — upwelling signature"/>
</p>

<p align="center">
  <img src="docs/figs/20_tracer_run.gif" width="700" alt="16-day tracer evolution"/>
</p>

<p align="center">
  <em>Passive tracer (nutrient proxy) injected at the canyon mouth (depth > 150 m).
  Canyon-funneled upwelling events episodically deliver tracer to the shelf.</em>
</p>

Key namelist choices (`input/data`):

| Parameter | Value | Rationale |
|-----------|-------|-----------|
| `nonHydrostatic` | `.TRUE.` | Resolves overturning in the canyon head |
| `viscC2smag` | 2.2 | Smagorinsky horizontal viscosity |
| `diffKhT/S` | 0.5 m²/s | Horizontal diffusion |
| `implicitViscosity` | `.TRUE.` | Stability at steep topo |
| `eosType` | JMD95Z | UNESCO equation of state |
| `deltaT` | 30 s | Timestep (CFL ≈ 0.3) |
| `endTime` | 16 days | 46 080 steps |
| `pChkptFreq` | 11 days | Permanent pickup at step 31 680 for adjoint |

---

## 3. Passive tracer & cost function ω

<p align="center">
  <img src="docs/figs/17_tracer_section.png" width="680" alt="Tracer depth section across the canyon axis"/>
</p>

<p align="center">
  <img src="docs/figs/19_omega_canyon.png" width="680" alt="Canyon geomorphometric curtain and omega time series"/>
</p>

The cost function **ω** measures up-canyon deep tracer transport through the
geomorphometric curtain — a surface normal to the canyon axis at the 150 m isobath:

```
ω(t) = Σ_{curtain cells w>0} Σ_{k: z_k < −150 m}
         (cnx·U + cny·V) · C · w(i,j) · ΔzF(k) · hFacC(i,j,k)
```

where (cnx, cny) = (0.667, 0.746) is the onshore unit normal (from `tools/18_canyon_geometry.py`)
and w(i,j) is the curtain weight mask (`input_ad/curtain_w.bin`, built by `tools/21_curtain_cost_mask.py`).

The adjoint cost is time-averaged over the **event window** (days 12.5–15.5):

```fortran
! cost.h:  mult_omega = deltaT / lastinterval = 30 / 259200 = 1.157e-4
! Normalizes objf_omega to a time-mean flux [m⁴/s · tracer_unit]
```

Source: `code_ad/cost_omega.F`

---

## 4. Adjoint sensitivities

<p align="center">
  <img src="docs/figs/22_adjoint_sensitivity.png" width="700" alt="Adjoint sensitivity fields: d(omega)/d(T) and d(omega)/d(kv)"/>
</p>

<p align="center">
  <img src="tools/anim_sensitivity_depth.gif" width="680" alt="Adjoint sensitivity to initial temperature at successive depths"/>
</p>

The adjoint writes four sensitivity maps:

| Output file | Meaning |
|-------------|---------|
| `adxx_theta.0000000000.data` | dω/dT₀ — initial temperature |
| `adxx_diffkr.0000000000.data` | dω/dκᵥ — vertical diffusivity |
| `adxx_fu.0000000000.data` | dω/dτₓ — zonal wind stress |
| `adxx_fv.0000000000.data` | dω/dτᵧ — meridional wind stress |

<p align="center">
  <img src="tools/sens_wind_geo.png" width="680" alt="Wind-stress sensitivity on geomorphometric curtain"/>
</p>

> Visualize with `tools/22_plot_adjoint_sensitivity.py` and
> `tools/25_anim_sensitivity_depth.py`.

---

## 5. Repository structure

```
canyon_mx/                         ← clone here: MITgcm/verification/canyon_mx
├── code/                          ← forward model overrides (SIZE.h, CPP options)
│   ├── SIZE.h                     ←   252×288×56, MPI 6×4
│   ├── CPP_OPTIONS.h
│   ├── OBCS_OPTIONS.h
│   └── packages.conf
├── code_ad/                       ← adjoint overrides + custom cost function
│   ├── cost_omega.F               ←   geomorphometric transport cost
│   ├── cost_omega_ad_diff.list    ←   Tapenade diff spec (files to differentiate)
│   ├── cost_tile.F
│   ├── cost_init_varia.F
│   ├── cost_readparms.F
│   ├── cost.h / COST_OPTIONS.h
│   ├── CTRL_OPTIONS.h / CTRL_SIZE.h
│   └── packages.conf
├── input/                         ← forward inputs (namelists + binary fields)
│   ├── data, data.diagnostics, data.kpp, data.obcs, data.pkg, data.ptracers
│   ├── bathy.bin  (gitignored — generated by tools/03b)
│   ├── delX.bin / delY.bin        ←   stretched grid spacing
│   └── *.bin  (IC, OBC, diffKr…)
├── input_ad/                      ← adjoint inputs
│   ├── data, data.autodiff, data.cost, data.ctrl, data.grdchk, data.obcs
│   ├── data.optim, data.pkg
│   └── curtain_w.bin              ←   geomorphometric curtain weight (gitignored)
├── tools/                         ← Python pre/post-processing pipeline
│   ├── 01_site_domain.py          ←   GMRT crop + domain
│   ├── 02b_stretch_grid.py        ←   stretched-grid spacing
│   ├── 03b_bathy_smooth_stretch.py←   bathymetry smoothing + rx0
│   ├── 04_gendata.py              ←   namelists + IC
│   ├── 07b_gendata_glorys_stretch.py← GLORYS12 IC + time-varying OBC
│   ├── 11_gendata_era5_wind.py    ←   ERA5 wind-stress forcing
│   ├── 13_animate.py / 20_animate_tracer.py  ← GIF animations
│   ├── 18_canyon_geometry.py      ←   canyon axis + onshore normal
│   ├── 19_omega_canyon.py         ←   post-hoc ω from model output
│   ├── 21_curtain_cost_mask.py    ←   curtain_w.bin for adjoint
│   ├── 22_plot_adjoint_sensitivity.py ← sensitivity maps
│   └── ...
├── docs/
│   ├── figs/                      ← PNG and GIF gallery (README images)
│   └── notes/                     ← Consensus methods + site decisions
├── build/                         ← (gitignored) forward build
├── build_ad/                      ← (gitignored) adjoint build
├── run/                           ← (gitignored) forward output
├── run_ad/                        ← (gitignored) adjoint output
├── submit_canyon_fwd.slurm        ← forward 16-day run (from scratch)
├── submit_canyon_fwd_restart.slurm← forward restart from ckptA
├── submit_canyon_adjoint.slurm    ← production adjoint run
├── submit_verify_ckp.slurm        ← grdchk gradient verification
├── environment.yml                ← conda environment
└── README.md
```

---

## 6. Quick start

### Prerequisites

| Tool | Version | Notes |
|------|---------|-------|
| MITgcm | checkpoint 68i | [ecco-group/MITgcm](https://github.com/MITgcm/MITgcm) |
| Intel Fortran | oneAPI 2022 (ifort) | `module load intel/2022u2/compilers` |
| Intel MPI | 2021.5 (mpiifort) | sourced from oneAPI env |
| NetCDF-C | 4.4.1.1 | `NETCDF_ROOT=/opt/librerias/intel/netcdf-4.4.1.1` |
| Tapenade | 3.16 | Built from source (see §9.0) — adjoint only |
| Python | 3.10+ | conda env `copernicus` (see `environment.yml`) |
| GLORYS12 | — | `tools/06_download_glorys.py` (Copernicus Marine) |
| ERA5 | — | `tools/10_download_era5_wind.py` (CDS) |

### Clone inside MITgcm

```bash
# 1. Get MITgcm (if not already on the cluster)
git clone https://github.com/MITgcm/MITgcm.git
# On ometeotl: MITgcm is already at /LUSTRE/HOME/esteban/MITgcm/

# 2. Clone this experiment into verification/
cd $MITGCM_ROOT/verification
git clone https://github.com/YOUR_USER/canyon_mx.git

# 3. Set the environment
source $MITGCM_ROOT/setup_env.sh
# Exports: ROOTDIR, MITGCM_OF, NetCDF paths, Intel MPI

# 4. Activate the Python environment
conda activate copernicus
export PYTHONNOUSERSITE=1        # avoid broken ~/.local numpy on ometeotl
```

> **Path adjustment**: the SLURM scripts hardcode
> `EXP=/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx`.
> Edit the `EXP=` line to match your installation before submitting.

### Generate binary inputs

```bash
cd $EXP/tools

# Bathymetry → input/bathy.bin
python 03b_bathy_smooth_stretch.py

# Namelists + IC (ideal: no GLORYS)
python 04_gendata.py

# GLORYS12 IC + time-varying OBC (requires Copernicus credentials)
python 06_download_glorys.py
python 07b_gendata_glorys_stretch.py

# ERA5 wind stress (requires CDS API key)
python 10_download_era5_wind.py
python 11_gendata_era5_wind.py

# Adjoint curtain mask
python 21_curtain_cost_mask.py   # → input_ad/curtain_w.bin
```

---

## 7. Build — forward model

```bash
EXP=$MITGCM_ROOT/verification/canyon_mx
source $MITGCM_ROOT/setup_env.sh

mkdir -p $EXP/build && cd $EXP/build

# Configure Makefile (genmake2)
../../../tools/genmake2 \
    -mods=../code \
    -mpi \
    -of $MITGCM_OF        # linux_amd64_ifort+impi_ometeotl

# Build
make depend
make -j 8                 # → mitgcmuv
```

The resulting executable is `build/mitgcmuv`.

---

## 8. Run — forward model

```bash
mkdir -p $EXP/run && cd $EXP/run

# Link inputs
for f in $EXP/input/*; do ln -sf "$f" .; done
ln -sf $EXP/build/mitgcmuv mitgcmuv

# Submit (ometeotl SLURM, 24 MPI ranks, ~6–8 h)
sbatch $EXP/submit_canyon_fwd.slurm

# Check completion
grep "NORMAL END" run_fwd.log && echo "SUCCESS"
```

The forward run produces:
- `diag_*.data/.meta` — 3-hourly diagnostics (T, S, U, V, SSH, tracer)
- `pickup.0000031680.{data,meta}` — day-11 permanent checkpoint for the adjoint
- `pickup_ptracers.0000031680.{data,meta}` — tracer checkpoint

---

## 9. Tapenade adjoint tutorial

### 9.0 What is Tapenade?

[Tapenade](https://team.inria.fr/ecuador/en/tapenade/) is an **algorithmic differentiation
(AD)** tool for Fortran and C developed by INRIA. Given source code that computes a scalar
cost function *J(x)*, Tapenade generates the **reverse-mode (adjoint) code** that computes
∂J/∂x exactly (to machine precision), without finite-difference approximation.

In this configuration Tapenade differentiates `the_main_loop` — the top-level MITgcm
time-stepping routine — to produce the sensitivity of **ω** (up-canyon tracer transport)
with respect to the initial temperature field, vertical diffusivity, and wind stress.

```
Forward:   the_main_loop( x  ) → fc    (cost function value)
Adjoint:   the_main_loop_b( x, fc_b=1 ) → x_b   (dfc/dx)
```

### 9.1 Install Tapenade on ometeotl

Tapenade requires **Java ≥ 11** and is compiled from source with Gradle:

```bash
# Clone the Tapenade source
git clone https://gitlab.inria.fr/tapenade/tapenade.git ~/tapenade_src
cd ~/tapenade_src

# Build (requires internet access or pre-downloaded jars)
./gradlew          # first build: ~5 min, downloads Gradle + Java deps
./gradlew clean && ./gradlew   # if you modified Java source

# Verify
./bin/tapenade -version
# Expected: Tapenade 3.16 () - <date> - Java 11.x Linux

# Add to PATH (put in ~/.bashrc or setup_env.sh)
export PATH=$HOME/tapenade_src/bin:$PATH
```

> On ometeotl the compiled distribution lives at
> `/LUSTRE/HOME/esteban/tapenade/` (v3.16). Source + installer at
> `/LUSTRE/HOME/esteban/tapenade_install/`.
> Simply export the path:
> ```bash
> export PATH=/LUSTRE/HOME/esteban/tapenade_install/tapenade-e89660a5921a1ccf68b4afc331b3b0910878a179/bin:$PATH
> ```

### 9.2 Cost function — `code_ad/cost_omega.F`

The custom cost function accumulates ω in `objf_omega` every timestep:

```fortran
subroutine cost_omega( bi, bj, myThid )
!  omega = sum_{curtain} (cnx*U + cny*V) * C * w(i,j) * drF(k) * hFacC
!  cnx=0.667  cny=0.746  (onshore unit normal from tools/18)
!  zdeep=150 m            (deep curtain threshold)
!  w(i,j) from curtain_w.bin (tools/21)
```

The cost function is **differentiable by design**: it uses only additions and
multiplications (no `min`/`max`/`abs`) so Tapenade can differentiate it without
flow directives.

**Activation:** `ALLOW_COST_OMEGA` defined in `code_ad/COST_OPTIONS.h`.

### 9.3 Tapenade diff spec — `adjoint_tap` and `cost_omega_ad_diff.list`

MITgcm's adjoint build is controlled by two files:

**`$MITGCM_ROOT/tools/adjoint_options/adjoint_tap`** — sets Tapenade flags:

```bash
DIFF_FLAGS="-ext $(TOOLSDIR)/TAP_support/flow_tap \
            -head 'the_main_loop(fc)/(xx_genarr3d_dummy, xx_genarr2d_dummy, xx_gentim2d_dummy)'"
```

- `-head 'the_main_loop(fc)/(controls)'` — Tapenade differentiates `the_main_loop`,
  treating `fc` as the dependent (output) variable and the `xx_*_dummy` arrays as
  independent (input) variables.
- `-ext flow_tap` — external flow definitions that tell Tapenade how MITgcm's
  communication/checkpointing calls transform gradients.

**`code_ad/cost_omega_ad_diff.list`** — lists the extra source files to include in
the differentiation (one per line):

```
cost_omega.f
```

This file is appended to the default MITgcm diff list so Tapenade also differentiates
`cost_omega` (the custom cost function). Files are lowercase `.f` (post-preprocessed
by `cpp`).

### 9.4 Compile the adjoint (`make adAll`)

```bash
EXP=$MITGCM_ROOT/verification/canyon_mx
source $MITGCM_ROOT/setup_env.sh
export PATH=/LUSTRE/HOME/esteban/tapenade_install/tapenade-e89660a5921a1ccf68b4afc331b3b0910878a179/bin:$PATH

mkdir -p $EXP/build_ad && cd $EXP/build_ad

# Configure Makefile for the ADJOINT build
# -mods: code_ad overrides first, then code (order matters)
# -adof: selects adjoint_tap options file (Tapenade mode)
# -of:   same hardware optfile as forward build
../../../tools/genmake2 \
    -mods='../code_ad ../code' \
    -adof adjoint_tap \
    -mpi \
    -of $MITGCM_OF

make depend

# adAll = preprocess all .F → .f, run Tapenade, compile differentiated code
make adAll -j 8
# Runtime: ~20 min first build (Tapenade + Fortran compilation)
# Output:  build_ad/mitgcmuv_tap_adj
```

#### What `make adAll` does internally

```
.F files → cpp → .f files        (Fortran preprocessing)
       ↓
   Tapenade 3.16                  (reverse-mode differentiation)
     input:  the_main_loop.f + cost_omega.f + all dependencies
     output: the_main_loop_b.f (the adjoint routine)
       ↓
   mpiifort + NetCDF              (compilation)
     → mitgcmuv_tap_adj           (adjoint executable)
```

> **Tapenade stack memory**: the adjoint stores forward-sweep values for reverse
> recomputation. On ometeotl the in-core stack is capped at **512 MB/rank** via
> `build_options/linux_amd64_ifort+impi_ometeotl_avx2`; excess overflows to disk.
> This is configured in the optfile by:
> ```fortran
> DEFINES += -DADSTACK_MAXSIZE=67108864   ! 512 MB / 8 bytes = 64M doubles/rank
> ```

### 9.5 Gradient check (grdchk)

Before a production adjoint run, verify correctness with **grdchk**: MITgcm's built-in
finite-difference gradient checker.

```bash
mkdir -p $EXP/run_verify && cd $EXP/run_verify

# Link the grdchk-specific namelists
for f in $EXP/verify_ckp/data.*; do ln -sf "$f" .; done
ln -sf $EXP/input_ad/curtain_w.bin .
ln -sf $EXP/build_ad/mitgcmuv_tap_adj mitgcmuv_tap_adj

# Submit gradient check (24 MPI ranks, ~20 min)
sbatch $EXP/submit_verify_ckp.slurm
```

**`input_ad/data.grdchk`** specifies the perturbed control element:

```fortran
&GRDCHK_NML
  grdchk_eps    = 1.d-2,        ! perturbation size
  grdchkvarname = "xx_theta",   ! control variable to perturb
  iGloTile = 5,  jGloTile = 2,  ! MPI tile (global index)
  iGloPos  = 24, jGloPos  = 46, ! tile-local (i,j) position
  kGloPos  = 15,                ! vertical level (depth ≈ 348 m)
  nstep = 1, nend = 4,          ! perturb elements 1–4
/
```

**Interpreting grdchk output** — look for this pattern in `run_verify/STDOUT.0000`:

```
GRDCHK_RESULT:  id=     1  TLM=+2.34e-06  ADJ=+2.34e-06  RATIO=1.000001  ← PASS
GRDCHK_RESULT:  id=     2  TLM=+1.87e-06  ADJ=+1.87e-06  RATIO=0.999998  ← PASS
```

A relative error `|1 − TLM/ADJ| < 1×10⁻⁴` confirms the adjoint is correct.

> **The grdchk was verified for this configuration**: controls
> `xx_theta`, `xx_diffkr`, `xx_fu`/`xx_fv` all pass at ε = 10⁻².

### 9.6 Production adjoint run

Once grdchk passes, submit the production adjoint:

```bash
# Edit submit_canyon_adjoint.slurm: verify EXP= path and email
sbatch $EXP/submit_canyon_adjoint.slurm
# Runtime: ~12–18 h (binomial checkpointing recomputes forward ~3×)
```

The script:
1. Links the day-11 forward pickup (`run/pickup.0000031680.*`) as the adjoint initial condition
2. Links `input_ad/curtain_w.bin` (cost function mask)
3. Runs `mitgcmuv_tap_adj` with MPI (24 ranks)
4. Writes sensitivity fields to `run_ad/adxx_*.data`

**Check success:**

```bash
grep "NORMAL END" run_ad/run_adj.log && echo "ADJOINT OK"
grep "global fc" run_ad/STDOUT.0000 | tail -1
# Expected: fc = <some negative value, units: m⁴/s · tracer_unit · s>
```

> **Note on `NORMAL END`**: in the Tapenade adjoint build, `NORMAL END` is written
> to `run_adj.log` (stdout of the MPI launch), **not** to `STDOUT.0000` (per-rank
> log). Always check `run_adj.log` for success, not `STDOUT.0000`.

### 9.7 Visualize sensitivities

```bash
cd $EXP/tools

# Static sensitivity maps (dω/dT, dω/dkv, dω/dwind)
python 22_plot_adjoint_sensitivity.py
# → tools/sens_theta.png, sens_diffkr.png, sens_wind_geo.png

# Animated depth profiles of dω/dT
python 25_anim_sensitivity_depth.py
# → tools/anim_sensitivity_depth.gif

# Normalized boundary sensitivity
python 26_sens_scaled_boundary.py
# → tools/sens_scaled.png, sens_boundary.png
```

<p align="center">
  <img src="tools/sens_theta.png" width="45%"/>
  <img src="tools/sens_diffkr.png" width="45%"/>
</p>

<p align="center">
  <em>Left: dω/dT₀ at 150 m — warm anomaly in the canyon head increases up-canyon transport.
  Right: dω/dκᵥ — enhanced vertical mixing just above the canyon rim promotes transport.</em>
</p>

---

## 10. Pipeline phases & status

| Phase | Description | Gate |
|-------|-------------|------|
| **0** | Scaffold, env setup, Consensus methods review | ✅ PASS |
| **1** | Site domain, GMRT bathymetry, grid design (Rossby radius → Δx, Nr) | ✅ PASS |
| **2** | Forward model: compile, run, health check (no NaN, stable KE) | ✅ PASS |
| **3** | GLORYS12 nesting, ERA5 wind, non-hydrostatic + KPP | ✅ PASS |
| **4** | Passive tracer + Nr=56 regrid + 3D canyon κᵥ | ✅ PASS |
| **5** | Tapenade adjoint: build → grdchk → production run | ✅ PASS |
| **6** | Sensitivity analysis: dω/d(wind, κᵥ, T₀); cross-check vs FD | ✅ PASS |
| **7** | Reproducibility: full README + tag | ⬜ (this PR) |

---

## Acknowledgements

- MITgcm development team (MIT/ECCO)
- Tapenade team (INRIA Ecuador)
- GLORYS12 reanalysis (EU Copernicus Marine Service)
- ERA5 reanalysis (ECMWF / Copernicus Climate Change Service)
- Cluster ometeotl — Centro de Ciencias de la Atmósfera, UNAM
