# LIS_GridComp: TODO

Noted 2026-11-26, updated 2026-12-02. Re-check each item against the current source before fixing.

## Documents that predate the LIS merge

These documents were written before LIS was merged into `GEOSgcm_GridComp` (`3d353b60`, PR #1513) and leave LIS out entirely. `AGENTS.md` asks for documents to be kept current when a child list, build option or `components.yaml` entry changes.

Paths are relative to the `GEOSgcm_GridComp` root; `SURF/` abbreviates `GEOSagcm_GridComp/GEOSphysics_GridComp/GEOSsurface_GridComp/`.

### In `GEOSgcm_GridComp`

- [ ] `SURF/ARCHITECTURE.md`, section 2: says `CMakeLists.txt` builds Surface "with the five child directories as subcomponents". With `-DBUILD_LIS=On`, `SURF/CMakeLists.txt` appends `LIS_GridComp` as a sixth.
- [ ] `SURF/ARCHITECTURE.md`, section 2: the "Also in this directory" list omits `LIS_GridComp/`.
- [ ] `SURF/ARCHITECTURE.md`, section 9: lists one nested repository (`Topo`); `LIS_GridComp/@LISF` is a second.
- [ ] `SURF/ARCHITECTURE.md`: no link to [`LIS_GridComp/ARCHITECTURE.md`](ARCHITECTURE.md), which names Surface as its parent.
- [ ] `docs/ARCHITECTURE.md`: the Surface row of the directory table ("land, lake, landice, route, saltwater, `Shared/`, `Utils/`") omits LIS.
- [ ] `docs/ARCHITECTURE.md`: the nested-repository table lists `@ncar_topo` but not `@LISF`.
- [ ] `AGENTS.md`: the documents table does not list `LIS_GridComp/ARCHITECTURE.md`.

### In the GEOSgcm fixture (separate repository, needs its own branch)

- [ ] `docs/ARCHITECTURE.md`: the nested-repository table has Topo but not LISF (`components.yaml` entry `LISF`, sparse checkout `config/LISF.sparse`). *Unverified:* whether `BUILD_LIS` is mentioned anywhere.
- [ ] `AGENTS.md`: says "about 44 nested repositories". *Unverified:* whether that count includes LISF.

## Reusing LISF's GEOS coupling run mode (`@LISF/lis/runmodes/geos_cpl_mode`)

Read on 2026-11-26 at `@LISF` `27a6f95c`; nothing built or run. Paths below starting with `lis/` are inside `@LISF`.

### Exports through the geos_cpl export path (done 2026-12-02, not built yet)

- [x] Replaced `GetDiagnostic` (MOC history entries) with LISF's export routine. `Run` now calls `NoahMP50_setgeosexport(NEST)` directly and grids each requested export from `LISGEOS_export(NEST)%<name>_t` with `LIS_tile2grid` (`FillExport`); `Initialize` calls `LISGEOS_alloc_states`, `Finalize` calls `LISGEOS_dealloc_states` (`ARCHITECTURE.md`, sections 3.2–3.4).
- [x] Not done as first planned (`LIS_surfaceModel_setexport` + `LISGEOS_GetExportVar`): the setexport lookup is keyed by run mode and needs `"GEOS coupling"`, for which NoahMP 5.0's f2t is not registered; it also grids the unallocated `LISWRF_export` and skips `qh`, `rootmoist`, `ustar`; `GetExportVar` has no `ustar` case (`ARCHITECTURE.md`, section 8).
- [x] Coverage: 37 of the 38 exports are filled, all but `SWD` (no member in `LISGEOS_export`). `USTAR` and `VAI` work because `Initialize` allocates `ustar_t` and `vai_t` itself (below).
- [x] Gains: no `MODEL_OUTPUT_LIST` or time-averaging requirements; derived fields come from `NoahMP50_convert_to_GEOSexport`.
- [ ] Check differences from the RAR catalog comments: `qh_t` comes from `hfx`, `avgsurft_t` from `tsfcmean` (the catalog comment says `tg`), and `landcover` is a raw NoahMP `vegetype` passthrough.
- [ ] Check units against `LIS_StateSpecs.rc`: `totalrunoff` is `(runsf + runsb) / soiltimestep` (`NoahMP50_convert_to_GEOSexport`). The spec file declares `TOTALRUNOFF` as `kg m-2` per soil time step. *Unverified:* the units of `runsf`, `runsb`, `soiltimestep`, and of `sfcrunoff` and `udrrunoff` (`qs_t`, `qsb_t`). Asked in NASA-LIS/LISF#1882 (item 13).
- [ ] Build and run the export change (not built yet).

### LISF bugs that block reuse (fix in `@LISF`, branch `feature/GEOS-LIS-cpl`, own PR)

- [ ] `LISGEOS_alloc_states` (`LISGEOSGridCompMod.F90`) never allocates `ustar_t`, `vai_t`, `sh2o4_t`, or the 2-D `ustar` and `vai`. `NoahMP50_setgeosexport` writes `ustar_t`, `vai_t` and `sh2o4_t`, and `surfaceModel_setexport_noesmf` grids `vai`/`vai_t` and `sh2o4`/`sh2o4_t`. So the first call touches unallocated arrays. Worked around in `LIS_GridComp.F90` `Initialize` (guarded allocation of the three tile arrays); remove the workaround once LISF allocates them.
- [ ] `LISGEOS_reset_states` omits `ustar`/`ustar_t` and `vai`/`vai_t`, but sets the unallocated `sh2o4_t`. `LISGEOS_dealloc_states` only deallocates the outer arrays.
- [ ] `surfaceModel_setexport_noesmf` grids `avgsurft`, `emiss`, `qle`, `evap`, `greenness`, `landcover`, `nee`, `canopint` and `tair_t2m` twice (harmless, but redundant).
- [ ] `lis/surfacemodels/land/noahmp.5.0/cpl_geos/README.md` describes `NoahMP50_geosCplMod.F90` and `NoahMP50_geoscpl_init`, which do not exist. The fields are now members of `NoahMP50_struc`. `noahMP50_setgeosexport.F90` has a commented-out `!!call NoahMP50_struc_init(n)`.

### Configuration needed

- [x] `lsm_setexport_noesmf` (`lis/core/LIS_lsmMod.F90`) looks up the routine by `trim(LIS_rc%lsm)//"+"//trim(LIS_rc%runmode)`, and `NoahMP50_setgeosexport` is registered only under `"GEOS coupling"`. Not needed now: the wrapper calls `NoahMP50_setgeosexport` directly. `Running mode:` must instead be one for which `noahmp50_f2t` is registered, for example `"retrospective"` (`ARCHITECTURE.md`, section 5).
- [x] `RM_GEOS_COUPLING` is defined and `runmodes/geos_cpl_mode` and `surfacemodels/land/noahmp.5.0/cpl_geos` are in the `LIS` source list: checked in the generated `LIS_plugins.h` and `Filepath` of the `build/ifort/Debug` build (2026-12-02).

### Not reusable as is

The target is to use these (thin design: `ARCHITECTURE.md`, section 8; draft `LIS_GridComp_thin.F90`). The gaps are filed as NASA-LIS/LISF#1882 (2026-12-02); track the fixes there.

- [ ] `lisgeosinit_coupled.F90`:
  - It calls `LIS_config_init(nx=, ny=, comm=)` instead of the `vm=`/`comm=` form used here. That sets `LIS_init_esmf = .true.`, so LIS calls `ESMF_Initialize`, and `LIS_finalize` calls `ESMF_Finalize`; `vm=` cannot be combined with `nx`/`ny`/`comm`.
  - It passes an uninitialized `coupled` to `LIS_metforcing_init` (harmless: `metforcing_init_coupled` does not use its argument).
  - It hard-codes `LIS_rc%met_nf(:) = 17`. On this path that fixes `LIS_rc%nf` at 17 (`create_forcing_structures` resets `nf` to `max(met_nf)`; its own count of selected forcings is inside `#if 0`); `nf` only sizes arrays in `forcingPerturbSetup`.
  - It pulls in data assimilation, perturbation and irrigation.
  - The GEOS coupling run mode is not registered in `lis/plugins/LIS_runmode_pluginMod.F90` (not needed for a direct call).
  - It calls `LIS_surfaceModel_readrestart` unconditionally; `NoahMP50_readrst.F90` calls `NoahMP50_coldstart` when `Start mode:` is `"coldstart"`.
  - Only one surface model type works in `"GEOS coupling"` mode: open water f2t is registered only for the retrospective, AGRMET and forecast run modes (`lis/plugins/LIS_openwatermodel_pluginMod.F90`).
  - A standalone MPI test driver for it (`tests/lisgeos_init/`) was drafted and then removed on 2026-12-02, without having been built or run.
- [ ] `lisgeosrun_coupled.F90`:
  - `noahmp50_f2t` is not registered for `"GEOS coupling"` (`lis/plugins/LIS_lsm_pluginMod.F90`), so `LIS_surfaceModel_f2t` fails in that run mode.
  - It fills forcings from its own `LISGEOS_import` buffers, including `Emiss`, `Ch`, `Chs2`, `Cqs2`, `Q2sat`, `Forc_Hgt`, `Cosz`, `XICE` and `TMN`, which the RAR catalog does not import.
  - It reads `data_chs2`, `data_cqs2` and `data_xice`, which `LISGEOS_alloc_states` never allocates.
  - It divides precipitation by `LIS_rc%nts(n)`, treating it as an accumulated total in mm. This wrapper's `PRCP` is a rate (`kg m-2 s-1`).
  - It calls `ESMF_FieldGet` for `tmnField` twice.

### LIS team answers on the imports (email, recorded 2026-12-02)

Answers to our questions on `lisgeosrun_coupled`'s imports. LISF had not changed at `27a6f95c` when this was recorded.

- [ ] **Forcings NoahMP 5.0 does not use** (`Emiss`, `Ch`, `Chs2`, `Cqs2`, `Q2sat`, `Forc_Hgt`, `Cosz`, `XICE`, `TMN`): NoahMP solves for these itself, so they will be removed from the GEOS run mode (they can be added back later if needed). Until LISF makes that change, `lisgeosrun_coupled` still stops if they are missing from `LIS_FORC_State`.
- [ ] **Unallocated `data_chs2`, `data_cqs2`, `data_xice`**: resolved by the same removal.
- [ ] **Phase-split precipitation** (`convective_precipitation`, `shallow_convective_precipitation`, `liquid_water_large_scale_precipitation`, `freezing_rain_fall`, `icefall`): to be kept in the catalog but commented out. The first working version uses NoahMP's simpler rain-snow partitioning options, which take total precipitation only; phase-split forcing may be added later. Once the catalog changes, remove `RAINFCONV_F`, `RAINFSHCONV_F`, `RAINFLS_F`, `GRAUPELF` and `HAILF` from `LIS_StateSpecs.rc` (`Run` does not use them).
- [ ] **Snowfall: not answered.** The catalog still imports `snowfall_flux`, and with total precipitation in Rainf, filling Snowf counts snow twice (`ARCHITECTURE.md`, Observation 3). Ask whether `snowfall_flux` should be dropped from the catalog.
- [ ] **Precipitation units.** The LIS team: NoahMP inside LIS expects precipitation in mm per time step (= `kg m-2`), and the NoahMP LIS driver converts it to mm/s (`lis/surfacemodels/land/noahmp.5.0/phys/noahmp/drivers/lis/ForcingVarInTransferMod.F90`, `RAINBL / DTBL`), so GEOS should pass `kg m-2`. Checked in the source:
  - `NoahMP50_main.F90` sets `RAINBL = ts * prcp / forc_count`, where `prcp` is accumulated from LIS's Rainf forcing in `NoahMP50_f2t.F90`. So the Rainf field in `LIS_FORC_State` holds a rate (`kg m-2 s-1`), and the amount per step is formed in `NoahMP50_main`.
  - `lisgeosrun_coupled` writes `data_prcp / LIS_rc%nts(n)` into Rainf. That is consistent only if `LISGEOS_import%data_prcp` is an amount (`kg m-2` per step), which matches the answer for the GEOS run mode.
  - This wrapper writes `PRCP` straight into Rainf, so its `kg m-2 s-1` import (GEOS `TPREC` units) is correct for this path. If the wrapper switches to `lisgeosrun_coupled`, it must pass `TPREC` times the time step.
  - The catalog's `kg/m2s` for `total_precipitation` matches this wrapper's path, not `data_prcp`. Ask the LIS team which one the catalog should describe.
  - `LIS_rc%nts(n)` starts at 86400 (`lis/core/LIS_readConfig.F90`) and `LIS_update_timestep` lowers it to the smallest model time step, so with NoahMP 5.0 as the only model it equals `NoahMP50_struc(n)%ts`. An amount per GEOS heartbeat is then converted correctly only if the heartbeat equals the NoahMP time step (`ARCHITECTURE.md`, Observations 13 and 14).

### Steps this wrapper skips (investigate)

- [ ] `LIS_setDynparams(n)` before `LIS_surfaceModel_f2t`: `lisgeosrun_coupled` calls it; `Run` here does not. *Unverified:* which NoahMP 5.0 parameters then stay fixed (for example greenness or LAI climatology).
- [ ] `LIS_core_init` (updates the clock, dekadal alarms and alarm setups; `lis/core/LIS_coreMod.F90`): `lisgeosinit_coupled` calls it; `LIS_GridComp.F90` imports it but `Initialize` never calls it. *Unverified:* the effect.
- [ ] Output and restart order: `lisgeosrun_coupled` calls `LIS_surfaceModel_output` and `LIS_surfaceModel_writerestart` before the physics on every step except the first, following GEOS's write-then-run order (comment in that routine). Here, restarts are written only in `Record` (and then only when `"NoahMP50 restart alarm"` rings or `LIS_rc%endtime == 1`, `NoahMP50_writerst.F90`), and `LIS_surfaceModel_output` is never called.
