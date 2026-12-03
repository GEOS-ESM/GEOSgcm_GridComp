# LIS_GridComp (LIS): architecture

**Audience:** coding agents and developers working on the GEOS wrapper around the Land Information System (LISF), and on its state specs.
**Describes:** the MAPL2 line; `GEOSgcm_GridComp` checked out on branch `feature/pchakrab/lis-rar-state-specs`, based on `develop` (the fixture's `components.yaml` pins tag `v3.1.1`), with `@LISF` on branch `feature/GEOS-LIS-cpl`.
**Verified against:** `GEOSgcm_GridComp` branch `feature/pchakrab/lis-rar-state-specs`, the commit after `b9662190`: the export change of 2026-12-02 in `LIS_GridComp.F90` (sections 3.2–3.4) and the draft `LIS_GridComp_thin.F90` (section 8); `@LISF` @ `27a6f95c` (fetched 2026-12-02, no newer commits). Checked 2026-12-02.
**Placement:** as in the GEOSgcm fixture (`components.yaml`): `src/Components/@GEOSgcm_GridComp/GEOSagcm_GridComp/GEOSphysics_GridComp/GEOSsurface_GridComp/LIS_GridComp`.
Other fixtures (for example GEOSadas, GEOSldas) may place this repository elsewhere; paths inside this repository do not change.

Paths below are relative to `LIS_GridComp/` unless they start with `@LISF/` (the nested LISF clone in this directory) or `SURF/` (`GEOSagcm_GridComp/GEOSphysics_GridComp/GEOSsurface_GridComp/`).
Parent document: [Surface](../ARCHITECTURE.md). Build details: [`LISF_cmake/README.md`](LISF_cmake/README.md). Repository overview: [../../../../docs/ARCHITECTURE.md](../../../../docs/ARCHITECTURE.md).

## 1. Purpose
`LIS_GridComp` (module `LIS_GridComp`, `LIS_GridComp.F90`) is a MAPL/ESMF gridded component that runs LISF's land surface model inside GEOS. It calls LISF's core Fortran API directly (`LIS_config_init`, `LIS_domain_init`, `LIS_surfaceModel_run`, ...), the same routines that LISF's offline driver (`@LISF/lis/offline/lisdrv.F90`) and its retrospective run mode (`@LISF/lis/runmodes/retrospective/retrospective_runMod.F90`) use. It moves GEOS fields to and from LIS tile space with LIS's own `LIS_grid2tile` and `LIS_tile2grid`. The exports come from the NoahMP 5.0 export routine of LISF's GEOS coupling run mode, `NoahMP50_setgeosexport` (`@LISF/lis/surfacemodels/land/noahmp.5.0/cpl_geos/noahMP50_setgeosexport.F90`), called directly. No NUOPC layer is involved (module header comment). The source comments call it "the Plug".

The land model must be NoahMP 5.0: the field catalog targets it (`@LISF/lis/surfacemodels/land/noahmp.5.0/cpl_geos/reference/LIS_FieldCatalog_RAR.F90`), and `Initialize` asserts it because the export routine is NoahMP 5.0's (section 3.2).

The target design is a thinner component that only calls LISF's GEOS coupling run mode; it is blocked by gaps in LISF (section 8, "Target design: thin LIS_GridComp").

## 2. Place in the hierarchy and build
- **Not yet a child of anything at run time.** `SURF/GEOS_SurfaceGridComp.F90` `SetServices` adds `SALTWATER`, `LAKE`, `LANDICE`, `LAND` and `ROUTE` with `MAPL_AddChild`, but not LIS. No other `MAPL_AddChild` for `LIS_GridComp` was found in this repository. See Observation 1.
- **Built only on request.** `SURF/CMakeLists.txt` appends `LIS_GridComp` to the Surface library's `SUBCOMPONENTS` only `if (BUILD_LIS)`. `BUILD_LIS` has no `option()`; it is set on the command line (`-DBUILD_LIS=On`, `LISF_cmake/README.md`).
- **Libraries.** `CMakeLists.txt` builds the shared library `LIS_GridComp` from `LIS_GridComp.F90` alone, depending on `MAPL` and `LIS`. `LISF_cmake/CMakeLists.txt` builds `LIS` from the `@LISF` sources under CMake, using LISF's own plugin selector (`LISF_cmake/README.md`, "How the source list is derived").
- **State specs.** `CMakeLists.txt` runs `mapl_acg` on `LIS_StateSpecs.rc` with `IMPORT_SPECS EXPORT_SPECS`, generating `LIS_Import___.h` and `LIS_Export___.h`, which `SetServices` includes. No internal specs (section 4.3).
- **Nested repository.** `@LISF` is the `LISF` entry in the fixture `components.yaml`: remote `https://github.com/NASA-LIS/LISF.git`, branch `feature/GEOS-LIS-cpl`, sparse checkout `config/LISF.sparse` (excludes `docs`, `env`, `ldt`, `lvt`, `lis/utils`, `lis/configs`, `lis/testcases`). Edit it only in its own repository.
- **LISF code this component needs in the `LIS` library.** `LISGEOSGridCompMod` (`@LISF/lis/runmodes/geos_cpl_mode`) and `NoahMP50_setgeosexport` (`@LISF/lis/surfacemodels/land/noahmp.5.0/cpl_geos`). Both are built because `[GEOS coupling]` is `enabled: True` in `@LISF/lis/make/default.cfg` and not turned off in the `user.cfg` that `LISF_cmake/CMakeLists.txt` writes; the generated `Filepath` and `LIS_plugins.h` of the `build/ifort/Debug` build (2026-12-02) list both directories and define `RM_GEOS_COUPLING`.
- **Files not compiled.** `LIS_GridComp_thin.F90`, a draft of the target design (section 8).

## 3. Entry points
Registered in `SetServices` (`LIS_GridComp.F90`): `ESMF_METHOD_INITIALIZE` = `Initialize`, `ESMF_METHOD_RUN` = `Run`, `ESMF_METHOD_FINALIZE` = `Finalize`, `ESMF_METHOD_WRITERESTART` = `Record`. One run phase. One LIS nest: the module parameter `NEST = 1`.

### 3.1 SetServices
Sets the entry points, includes the generated import and export specs, adds the timers `INITIALIZE`, `RUN` and `FINALIZE`, and calls `MAPL_GenericSetServices`.

### 3.2 Initialize
1. `MAPL_GenericInitialize`.
2. Reads resource `LISF_CONFIG_FILE:` (default `lis.config`) into `LIS_rc%lis_config_file`.
3. Hands LIS the GEOS VM and its MPI communicator (`ESMF_VMGet(..., mpiCommunicator=comm)`), so LIS runs on the same PETs as its parent.
4. Calls, in this order: `LIS_config_init(cmd_args=.false., vm=vm, comm=comm)`, `LIS_domain_init`, `LIS_param_init`, `LIS_surfaceModel_init`, `LIS_surfaceModel_setup`, `LIS_metforcing_init`. This is `LIS_init_retrospective` minus data assimilation, routing, RTM, irrigation and the application model. The code comment says the run-mode dispatch `lisinit(...)` is avoided on purpose, because it would pull in those subsystems and follow the `RUNMODE:` in the config file.
   Because `vm=` is passed, `lisconfig_generic` sets `LIS_init_esmf = .false.`, so LIS neither initializes nor finalizes ESMF (`spmd_init_generic`, `spmd_finalize` in `@LISF/lis/core/LIS_coreMod.F90`).
5. Asserts that the LIS local domain size equals the GEOS local grid: `LIS_rc%lnc(NEST) == local_counts(1)` and `LIS_rc%lnr(NEST) == local_counts(2)`.
6. Asserts that the land model is NoahMP 5.0: `trim(LIS_rc%lsm) == trim(LIS_noahmp50Id)` (`LIS_pluginIndices`, `"Noah-MP.5.0"`).
7. Allocates the GEOS coupling buffers with `LISGEOS_alloc_states`, then allocates `LISGEOS_export(NEST)%ustar_t`, `vai_t` and `sh2o4_t` (size `LIS_rc%ntiles(NEST)`, filled with `LIS_rc%udef`) if they are not allocated yet. `NoahMP50_setgeosexport` writes these three on every call, and `LISGEOS_alloc_states` does not allocate them at LISF `27a6f95c` (Observation 12). The allocations are guarded by `.not. allocated`, so they do nothing once LISF allocates the arrays itself.
8. If `LIS_rc%startcode == "restart"`, calls `LIS_surfaceModel_readrestart`.
9. Sets the LIS clock from the ESMF clock (`LIS_timemgr_set`).

### 3.3 Run
1. Gets import pointers `TAIR`, `QAIR`, `SWD`, `LWD`, `U`, `V`, `PSURF`, `PRCP`, `SNOWF_F`.
2. Sets the LIS clock to the current GEOS time.
3. Puts each forcing into LIS's forcing state with `PutForcing`:

   | LIS forcing (`LIS_FORC_AttributesMod`) | GEOS import |
   |---|---|
   | `LIS_FORC_Tair` | `TAIR` |
   | `LIS_FORC_Qair` | `QAIR` |
   | `LIS_FORC_SWdown` | `SWD` |
   | `LIS_FORC_LWdown` | `LWD` |
   | `LIS_FORC_Wind_E` | `U` |
   | `LIS_FORC_Wind_N` | `V` |
   | `LIS_FORC_Psurf` | `PSURF` |
   | `LIS_FORC_Rainf` | `PRCP` (Observation 3) |
   | `LIS_FORC_Snowf` | `SNOWF_F` |

4. `LIS_surfaceModel_f2t(NEST)`, then `LIS_surfaceModel_run(NEST)`.
5. Calls `NoahMP50_setgeosexport(NEST)` (declared `external`). It calls `NoahMP50_convert_to_GEOSexport`, which computes the derived fields (for example `totalrunoff`, `ch_f`, `cm_f`, root-zone soil moisture, canopy water, band albedos, `vai`, grid-mean `ustar`), and copies NoahMP state into the tile arrays `LISGEOS_export(NEST)%<name>_t` with `LIS_patch2tile`. It is called directly rather than through `LIS_surfaceModel_setexport` (decision in section 8).
6. Fills each requested export with `FillExport`, from the tile array of the same name in lower case:

   | Exports | Tile array `LISGEOS_export(NEST)%…` |
   |---|---|
   | `QS`, `QSB`, `TOTALRUNOFF`, `AVGSURFT`, `AVGSURFQ`, `SNOW`, `TAIR_T2M`, `QH`, `Z0`, `CH_F`, `CM_F`, `EVAP`, `ZPD`, `EMISS` | `qs_t`, `qsb_t`, `totalrunoff_t`, `avgsurft_t`, `avgsurfq_t`, `snow_t`, `tair_t2m_t`, `qh_t`, `z0_t`, `ch_f_t`, `cm_f_t`, `evap_t`, `zpd_t`, `emiss_t` |
   | `ALBEDOVISDIR`, `ALBEDOVISDIF`, `ALBEDONIRDIR`, `ALBEDONIRDIF` | `albedovisdir_t`, `albedovisdif_t`, `albedonirdir_t`, `albedonirdif_t` |
   | `USTARVEG`, `USTARBARE`, `USTAR`, `TAUX`, `TAUY` | `ustarveg_t`, `ustarbare_t`, `ustar_t`, `taux_t`, `tauy_t` |
   | `LAI`, `SAI`, `VAI`, `GREENNESS`, `LANDCOVER`, `QLE`, `CANOPINT`, `NEE` | `lai_t`, `sai_t`, `vai_t`, `greenness_t`, `landcover_t`, `qle_t`, `canopint_t`, `nee_t` |
   | `STC1`, `SMC1`, `ROOTMOIST`, `SNOWH`, `SNOCVR`, `RHOS` | `stc1_t`, `smc1_t`, `rootmoist_t`, `snowh_t`, `snocvr_t`, `rhos_t` |

   The `SWD` export is not filled: `LISGEOS_export` has no SWD member (Observation 2).

**Helpers** (module procedures, both return `rc`):
- `PutForcing(varname, gridvar, rc)`: finds the field `varname` in `LIS_FORC_State(NEST)` and scatters the grid array into it with `LIS_grid2tile`.
- `FillExport(export, name, tilevar, rc)`: gets the MAPL export pointer `name`; if it is associated (the export is requested), gathers `tilevar` into it with `LIS_tile2grid`.

### 3.4 Finalize and Record
- `Finalize`: `LISGEOS_dealloc_states`, `LIS_finalize`, then `MAPL_GenericFinalize`.
- `Record` (write restart): `LIS_surfaceModel_writerestart(NEST)`. LIS writes its own restart files (section 4.3).

## 4. State
All fields are 2-D (`xy`), no vertical location (`N`), from `LIS_StateSpecs.rc`. The field set comes from LISF's NoahMP 5.0 reference catalog (section 6). Names are the catalog's `stateName` upper-cased; long names are its `stdName`.

### 4.1 Imports (14)
- **Used by `Run`:** `PSURF`, `TAIR`, `QAIR`, `LWD`, `SWD`, `U`, `V`, `SNOWF_F`, `PRCP`.
- **Declared, not used:** `RAINFCONV_F`, `RAINFSHCONV_F`, `RAINFLS_F`, `GRAUPELF`, `HAILF`. The catalog marks these as not mapped in NoahMP50_main.F90.

### 4.2 Exports (38)
- **Filled by `Run`** (when requested): all except `SWD`, 37 in total (section 3.3, step 6).
- **Declared, not filled:** `SWD` (Observation 2).
- `SWD` is both an import and an export (decision in section 8).

### 4.3 Internal state and restarts
There is no MAPL internal state: the catalog has no `directConn` fields. LIS keeps its model state in its own structures and writes and reads its own restarts (`Record`, `Initialize` step 8).

## 5. Configuration
- `LISF_CONFIG_FILE:` (MAPL resource, default `lis.config`): the LIS configuration file.
- In the LIS configuration file, *Inferred from the code*:
  - `Land surface model: "Noah-MP.5.0"` (asserted in `Initialize`).
  - A `Running mode:` for which NoahMP 5.0's f2t is registered: `LIS_surfaceModel_f2t` looks it up by `LIS_rc%lsm` plus `LIS_rc%runmode` (`lsmf2t` in `@LISF/lis/core/LIS_lsmMod.F90`), and `noahmp50_f2t` is registered for `"retrospective"`, AGRMET, smoother DA (`LIS_lsm_pluginMod.F90`) and parameter estimation (`LIS_lsmoptue_pluginMod.F90`), not for `"GEOS coupling"`. The same applies to the f2t of any other surface model type configured (open water, lake, glacier).
  - The start mode (`Start mode:`, `LIS_rc%startcode`; `"restart"` triggers a restart read).
  - A single nest whose local domain equals the GEOS local grid.
- The exports no longer depend on LIS's `MODEL_OUTPUT_LIST` or its time-averaging options.

## 6. Field catalog and state-spec history
- **Rules for sorting catalog fields into states** (`LIS_StateSpecs.rc` header): IMPORT = `adImport` and not `directConn`; EXPORT = `adExport` and not `directConn`; INTERNAL = `directConn`.
- **Old source:** `LIS_FieldCatalog.F90`, a copy of the field list and roles in `@LISF/lis/runmodes/nuopc_cpl_mode/LIS_NUOPC_Gluecode.F90` (`LIS_FieldList`, `LIS_HookupInit`), default build only. `LIS_Fields.F90` sorted it into states at run time. Both were replaced by `LIS_StateSpecs.rc` and dropped from the build (commit `8d008e5f`), then deleted on 2026-12-02.
- **Current source:** `@LISF/lis/surfacemodels/land/noahmp.5.0/cpl_geos/reference/LIS_FieldCatalog_RAR.F90`, last changed in LISF commit `600c6bbe` (2026-11-17, "additional geos_cpl bug fixes"). That commit renamed most `stateName`s (for example `Qsum`→`totalrunoff`, `SWE`→`snow`, `t2_f`→`tair_t2m`, `Tair_f`→`tair`) and removed `QairT2m` (`2m_specific_humidity`); the earlier `6fc91f27` still has the old names. It is reference only and not compiled (`@LISF/lis/surfacemodels/land/noahmp.5.0/cpl_geos/README.md`, "Files moved").
- **Spec update of 2026-11-25** (also recorded in the `LIS_StateSpecs.rc` header):
  - Field set replaced by the RAR catalog: 42 imports, 24 exports and 12 internals became 14 imports and 38 exports.
  - INTERNAL category removed (the soil fields `SMLIQFRACL1-4`, `SMFRACL1-4` and `SOILTEMPL1-4`). `INTERNAL_SPECS` was dropped from `mapl_acg` in `CMakeLists.txt`, and `#include "LIS_Internal___.h"` from `SetServices`.
  - Imports renamed in `Run`: `TAIR_F`→`TAIR`, `QAIR_F`→`QAIR`, `SWDOWN_F`→`SWD`, `LWDOWN_F`→`LWD`, `EWIND_F`→`U`, `NWIND_F`→`V`, `PSURF_F`→`PSURF`, `RAINF_F`→`PRCP`. Export `SWE`→`SNOW`.
  - Units converted to MAPL style: `kg/m2s`→`kg m-2 s-1`, `W/m2`→`W m-2`, `m/s`→`m s-1`, `N/m2`→`N m-2`, `g/m2s`→`g m-2 s-1`, `kg/kg`→`kg kg-1`, `kg/m2`→`kg m-2`, `m3/m3`→`m3 m-3`, `-`→`1`, and `mm/soil_timestep`→`kg m-2` (per LIS soil time step).
  - `SWD` kept as both import and export, as in the catalog.
- **Check of 2026-12-02:** after `git fetch`, `origin/feature/GEOS-LIS-cpl` is still at `27a6f95c` and no ref has a newer commit to the catalog than `600c6bbe`. All 51 `LIS_Field` entries of the catalog at `600c6bbe` match `LIS_StateSpecs.rc` (names, long names, units after the conversions above, and import/export roles; none is `directConn`).

## 7. Dependencies
- Fortran: `ESMF`, `MAPL`, and from LISF `LIS_coreMod`, `LIS_domainMod`, `LIS_paramsMod`, `LIS_surfaceModelMod`, `LIS_metforcingMod`, `LIS_FORC_AttributesMod`, `LIS_historyMod`, `LIS_timeMgrMod`, `LIS_pluginIndices` and `LISGEOSGridCompMod` (`use` list in `LIS_GridComp.F90`), plus the external subroutine `NoahMP50_setgeosexport` (section 2, "LISF code this component needs").
- CMake: `MAPL`, `LIS` (`CMakeLists.txt`). Toolchain limits (ifort stack only, HDF4 Fortran interface, linker driver, `-z notext`): `LISF_cmake/README.md` and `CMakeLists.txt` comments.

## 8. Decisions
### Call LISF's core API directly
- Pattern: the wrapper calls LIS's init, run and finalize routines itself instead of using LISF's NUOPC cap or the `lisinit` run-mode dispatch.
- Reason (code comments in `LIS_GridComp.F90`, and in the deleted `LIS_FieldCatalog.F90`): avoids building and linking the NUOPC cap and its dependencies, and fixes the init sequence regardless of `RUNMODE:` in the config file.
- Status: interim. The target is the thin design below, which hands this work to LISF's GEOS coupling run mode.

### Exports from `NoahMP50_setgeosexport`, called directly
- Pattern (2026-12-02): after `LIS_surfaceModel_run`, `Run` calls `NoahMP50_setgeosexport(NEST)` itself and grids each requested export from its `LISGEOS_export(NEST)%<name>_t` tile array with `LIS_tile2grid` (section 3.3). It replaced reading LIS's model-output (MOC) history entries (`GetDiagnostic`), which filled only `QH`, `QLE`, `QS` and `SNOW` and required those fields in `MODEL_OUTPUT_LIST` with time-averaging option 0 or 2.
- Reason: reuses LISF's GEOS export code (derived fields in `NoahMP50_convert_to_GEOSexport`) and fills 37 of the 38 exports.
- Why not `LIS_surfaceModel_setexport` + `LISGEOS_GetExportVar` (checked at LISF `27a6f95c`):
  - `LIS_surfaceModel_setexport` finds the export routine by `trim(LIS_rc%lsm)//"+"//trim(LIS_rc%runmode)` (`lsm_setexport_noesmf`, `@LISF/lis/core/LIS_lsmMod.F90`). `NoahMP50_setgeosexport` is registered only under `"GEOS coupling"` (`@LISF/lis/plugins/LIS_lsmcpl_pluginMod.F90`), where NoahMP 5.0's f2t is not registered; under `"retrospective"` the lookup finds `noahmp50_setwrfexport`.
  - With `RM_WRF_COUPLING` also defined, `surfaceModel_setexport_noesmf` grids `LISWRF_export`, which nothing allocates in a GEOS run.
  - Its `RM_GEOS_COUPLING` block never grids `qh`, `rootmoist` or `ustar`, and `LISGEOS_GetExportVar` only copies the gridded arrays and has no `ustar` or `swd` case.
- Workaround kept here: `Initialize` allocates `ustar_t`, `vai_t` and `sh2o4_t` if LISF has not (Observation 12).

### State specs from the RAR catalog, generated by MAPL ACG
- Pattern: `LIS_StateSpecs.rc` is written by hand from the catalog and turned into specs by `mapl_acg`. It replaced building the specs at run time from `LIS_FieldCatalog`/`LIS_Fields` (commit `8d008e5f`); those two files were deleted on 2026-12-02.
- The 2026-11-25 update follows LISF's NoahMP 5.0 GEOS catalog rather than the NUOPC glue-code list.

### No MAPL internal state
- Pattern: LIS owns its state and restarts; the MAPL internal state is empty.
- Reason: the catalog has no `directConn` fields, and LIS writes its own restarts (`Record`; restarts are written only when `"NoahMP50 restart alarm"` rings, `NoahMP50_writerst.F90`).

### `SWD` as both import and export
- Pattern: `SWD` is in both states, as in the catalog (`adImport=.true.`, `adExport=. true.`).
- Reason: maintainer decision of 2026-11-25 to follow the catalog literally. It is recorded because the catalog's comment for `SWD` describes converting GEOS's partitioned shortwave fluxes into the bulk forcing NoahMP needs (a forcing step), and NoahMP does not change the downwelling shortwave, so the export would only return the import.

### Target design: thin LIS_GridComp
- Pattern (target, not yet in effect; maintainer decision of 2026-12-02): LIS_GridComp stays minimal and leaves the LIS work to LISF's GEOS coupling run mode (`@LISF/lis/runmodes/geos_cpl_mode`). Its entry points only make these calls:
  - Initialize: set `LIS_rc%lis_config_file` from `LISF_CONFIG_FILE:`, then `lisgeosinit_coupled(nx, ny, comm)`.
  - Run: fill `LISGEOS_import(1)` (time fields `yr`…`ss`, and `data_tair`, `data_qair`, `data_swd`, `data_lwd`, `data_u`, `data_v`, `data_psurf`, `data_prcp`) from the clock and the MAPL imports, with `PRCP` converted from a rate to an amount per step; then `lisgeosrun_coupled(1)`; then `LISGEOS_GetExportVar(1, name, ptr, status)` for each allocated export.
  - Finalize: `lisgeosfinalize_coupled()`, then `LIS_finalize`.
  - No write-restart method: LIS writes its restarts on its own alarm.
- Draft: `LIS_GridComp_thin.F90` (not compiled; `CMakeLists.txt` builds `LIS_GridComp.F90` only). It declares the same module name, `LIS_GridComp`, so it is meant to replace `LIS_GridComp.F90`, not to be built beside it.
- Reason: the init sequence, grid/tile mapping, export computation and restarts are then maintained in one place, in LISF, instead of being duplicated here. Today's `LIS_GridComp.F90` (section 8, "Call LISF's core API directly") reproduces LIS's init sequence and grid/tile mapping and calls `NoahMP50_setgeosexport` itself.
- Blocked by gaps in LISF at `27a6f95c` (each checked against the source; filed as NASA-LIS/LISF#1882 on 2026-12-02):
  - Initialize and Finalize: `lisgeosinit_coupled` calls `LIS_config_init(nx=, ny=, comm=)`, which sets `LIS_init_esmf = .true.`, so LIS calls `ESMF_Initialize` and `LIS_finalize` calls `ESMF_Finalize` (`lisconfig_generic`, `spmd_init_generic`, `spmd_finalize` in `@LISF/lis/core/LIS_coreMod.F90`); `vm=` cannot be combined with `nx`/`ny`/`comm`. LIS decomposes its own domain (`decompose_nx_ny` in `LIS_domainMod.F90`), and `LISGEOS_import(n)%data_*` are `lnc × lnr`, which must equal this component's local grid. The coupling routines return no status; errors end in `LIS_endrun`.
  - Run: `noahmp50_f2t` is not registered for `"GEOS coupling"` (`LIS_lsm_pluginMod.F90`), and `lisgeosrun_coupled` still requires nine forcings NoahMP 5.0 does not use, three of them read from unallocated buffers (`data_chs2`, `data_cqs2`, `data_xice`).
  - Exports: `LISGEOS_alloc_states` does not allocate `ustar_t`, `vai_t`, `sh2o4_t`, `ustar` or `vai`; the `RM_GEOS_COUPLING` block of `surfaceModel_setexport_noesmf` (`LIS_surfaceModelMod.F90`) never grids `qh`, `rootmoist` or `ustar`; with `RM_WRF_COUPLING` also defined it grids the unallocated `LISWRF_export`; `LISGEOS_GetExportVar` has no `ustar` or `swd` case.
  - API: `lisgeosinit_coupled`, `lisgeosrun_coupled` and `lisgeosfinalize_coupled` are external subroutines, each in its own file, so there is no module to `use`. The draft assumes they become module procedures of a new module (`LISGEOS_CouplingMod` in the draft, a placeholder name); they cannot go into `LISGEOSGridCompMod`, because `LIS_surfaceModelMod` uses that module and all three routines use `LIS_surfaceModelMod`.
  - Coupling contract: NoahMP runs on its own alarm, and `lisgeosrun_coupled` converts precipitation with `data_prcp / LIS_rc%nts(n)`, so the conversion is right only if the GEOS heartbeat equals the NoahMP time step; units of `LISGEOS_import%data_*` are not documented; `totalrunoff` is computed as a rate while the catalog gives an amount; LIS restarts follow LIS's restart alarm and `Start mode:`, not GEOS checkpoints.
- Not passed by the draft: `SNOWF_F` and the phase-split precipitation imports (the run mode has no members for them), and the `SWD` export (`LISGEOS_export` has no SWD member).
- *Unverified* in the draft: that the `NX:`/`NY:` resources are visible to this component, and that every import is connected (the draft asserts it).

## 9. Observations (noted, not fixed) and open questions
1. **Not wired into the model.** No component adds `LIS_GridComp` as a child (section 2), so building with `BUILD_LIS` does not run LIS.
2. **The `SWD` export is never written.** `LISGEOS_export` has no SWD member, so `Run` leaves it unset; a consumer would read uninitialized values. NoahMP does not change the downwelling shortwave, so the export could only return the import (section 8, "`SWD` as both import and export").
3. **Snowfall is counted twice, or `Run` fails.** `PRCP` (total precipitation, rain plus snow) goes into `LIS_FORC_Rainf` and `SNOWF_F` into `LIS_FORC_Snowf` (`Run`). NoahMP 5.0 does not keep rain and snow forcings apart. `NoahMP50_f2t` (`@LISF/lis/surfacemodels/land/noahmp.5.0/NoahMP50_f2t.F90`) adds Rainf to its `prcp` and, when `LIS_FORC_Snowf%selectOpt == 1` and the value is not `LIS_rc%udef`, adds Snowf as well. `NoahMP50_main` then passes `prcp` as total precipitation (`RAINBL`), and NoahMP splits it into rain and snow itself (`IOPT_SNF`; `noahmp_driver_50.F90` sets the frozen fraction `SR = 0` and stops for `IOPT_SNF = 4`). That gives two cases, set by `Snowf:` in LIS's forcing variables list file (`get_forcingvar_attributes`, `add_forcing_fields` in `@LISF/lis/core/LIS_metforcingMod.F90`):
   - `Snowf:` selected: NoahMP receives `PRCP + SNOWF_F`, which is rain plus twice the snow.
   - `Snowf:` not selected: no Snowf field is created and its name is `NOT_SPECIFIED`, so `PutForcing` for `LIS_FORC_Snowf` fails at `ESMF_StateGet` and `Run` returns an error.

   For comparison, LISF's own GEOS run mode puts GEOS total precipitation into Rainf only and never sets Snowf (`@LISF/lis/runmodes/geos_cpl_mode/lisgeosrun_coupled.F90`). Since forcing fields start as `LIS_rc%udef` (`add_forcing_fields`) and `NoahMP50_f2t` skips undefined snowfall, leaving Snowf unset is safe. On the GEOS side, Surface imports `TPREC` (`total_precipitation`, from Moist; `SURF/GEOS_SurfaceGridComp.F90`). Catchment gets the precipitation split up instead (`PCU`, `PLS`, `SNO`, `ICE`, `FRZR`; `GEOSland_GridComp/GEOScatch_GridComp/GEOS_CatchGridComp.F90`). *Inferred:* the phase split GEOS provides is lost in NoahMP 5.0 as configured here, so the `RAINFCONV_F`, `RAINFSHCONV_F`, `RAINFLS_F`, `GRAUPELF` and `HAILF` imports (meant for `IOPT_SNF = 4`) cannot be used without changing `noahmp_driver_50.F90`.

   LIS team answer (email, recorded 2026-12-02): the first working version uses NoahMP's rain-snow partitioning from total precipitation, and the phase-split fields will be commented out of the catalog. Whether `snowfall_flux` should stay a catalog import was not answered.
4. **Runoff units may not match the specs.** `QS`, `QSB` and `TOTALRUNOFF` are declared `kg m-2` per LIS soil time step, from the catalog's `mm/soil_timestep`. `NoahMP50_convert_to_GEOSexport` computes `totalrunoff = (runsf + runsb) / soiltimestep`, a rate. *Unverified:* the units of `sfcrunoff` and `udrrunoff`, which `NoahMP50_setgeosexport` copies into `qs_t` and `qsb_t`.
5. **`RHOS` (`surface_air_density`) has units `-` in the catalog**, declared here as `1`; expected `kg m-3`.
6. **The RAR catalog is not valid Fortran:** there is a stray `&.` after `adImport` for `2m_air_temperature`, and `. true.` for the `SWD` `adExport`. It is reference only, so this does not break the build.
7. *Resolved 2026-12-02:* `LIS_FieldCatalog.F90` and `LIS_Fields.F90` described the old field set and no longer matched `LIS_StateSpecs.rc`; both were deleted.
8. **Two GEOS coupling paths exist.** LISF has its own GEOS run mode, `@LISF/lis/runmodes/geos_cpl_mode` (`lisgeosinit_coupled`, `lisgeosrun_coupled`, `lisgeosfinalize_coupled`, `LISGEOSGridCompMod.F90`, `LISGEOS_ExportAPIMod.F90`), compiled into `LIS` (section 2). Nothing in LISF or this repository calls its init, run or finalize routines, and `@LISF/lis/plugins/LIS_runmode_pluginMod.F90` does not register it, so they are meant for an outside caller. This wrapper uses only its export buffers and `NoahMP50_setgeosexport` (section 8); using the whole run mode is the target design, blocked by the gaps listed there.
9. **The build README describes LISF differently from `components.yaml`.** `LISF_cmake/README.md` describes LISF as "unmodified" and `GEOSgcm_GridComp` as on branch `feature/pchakrab/integrate-lis-into-v11`. `components.yaml` pins `LISF` to branch `feature/GEOS-LIS-cpl`, which carries GEOS coupling commits, and this checkout of `GEOSgcm_GridComp` is on `feature/pchakrab/lis-rar-state-specs`.
10. **Generic import names.** `U` and `V` are very generic. *Unverified:* whether they clash with other fields when the component is connected in Surface.
11. **`Record` replaces MAPL's write-restart method.** *Unverified:* whether replacing `ESMF_METHOD_WRITERESTART` skips MAPL's generic restart handling. With no internal state this probably has no effect.
12. **LISF writes export tile arrays it does not allocate.** At LISF `27a6f95c`, `NoahMP50_setgeosexport` writes `LISGEOS_export(n)%ustar_t`, `vai_t` and `sh2o4_t`, but `LISGEOS_alloc_states` (`@LISF/lis/runmodes/geos_cpl_mode/LISGEOSGridCompMod.F90`) allocates none of them, nor the 2D `ustar` and `vai`. `Initialize` allocates the three tile arrays as a workaround (section 3.2, step 7). Fixing it in LISF is item 7 of NASA-LIS/LISF#1882 (section 8, target design).
13. **Precipitation is a rate here and an amount in LISF's GEOS run mode.** `Run` writes `PRCP` (`kg m-2 s-1`) straight into `LIS_FORC_Rainf`, which holds a rate: `NoahMP50_main.F90` forms the amount per step as `RAINBL = ts * prcp / forc_count`, and the NoahMP LIS driver converts it back to mm/s (`ForcingVarInTransferMod.F90`, `RAINBL / DTBL`). `lisgeosrun_coupled` instead expects `LISGEOS_import%data_prcp` as an amount (`kg m-2` per step; confirmed by the LIS team by email, recorded 2026-12-02) and writes `data_prcp / LIS_rc%nts(n)` into Rainf. `LIS_rc%nts(n)` starts at 86400 (`LIS_readConfig.F90`) and `LIS_update_timestep` lowers it to the smallest model time step, which is NoahMP's when it is the only model. The catalog gives `total_precipitation` in `kg/m2s`.
14. **NoahMP runs and writes restarts on its own alarms.** `NoahMP50_main` runs only when `"NoahMP50 model alarm"` rings, on `Noah-MP.5.0 model timestep:`, and `NoahMP50_writerst` writes only when `"NoahMP50 restart alarm"` rings or `LIS_rc%endtime == 1`. So a `Run` call at a GEOS heartbeat shorter than the NoahMP time step only accumulates forcing (`NoahMP50_f2t` adds to the forcing sums and increments `forc_count`; `NoahMP50_main` averages them when the alarm rings), and LIS restarts follow LIS's restart interval, not GEOS checkpoints: `Record` calls `LIS_surfaceModel_writerestart`, which writes only under those conditions. *Unverified:* when MAPL calls `Record`.

### Open questions for maintainers
- Where in the Surface tree should LIS run (a child of `LAND`, a replacement for `CATCH`, or a child of Surface), and on which grid or tile space?
- Must the GEOS heartbeat equal the NoahMP 5.0 time step (Observations 13, 14)?
- How should LIS restarts and `Start mode:` line up with GEOS checkpoints and restarts (Observation 14)?
- The LISF gaps that block the target design (section 8) are filed as NASA-LIS/LISF#1882 (2026-12-02), including the questions above (items 11 and 14 there).
