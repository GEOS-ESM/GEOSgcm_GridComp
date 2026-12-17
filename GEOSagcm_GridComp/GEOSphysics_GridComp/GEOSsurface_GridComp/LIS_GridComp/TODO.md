# LIS_GridComp: TODO

Noted 2026-11-26, updated 2026-12-02. Re-check each item against the current source before fixing.

## Domain-decomposition plug plan

Recorded 2026-12-16 for item 2 of [NASA-LIS/LISF#1882](https://github.com/NASA-LIS/LISF/issues/1882). Status: transfer skeleton added to the library source list and compiled, linked, and installed in the user's build; neither wrapper calls it, and no runtime or remapping verification has been performed. The geometry requirements below are agreed but not implemented. Remaining field-policy decisions, algorithms, runtime integration, and remedies for the open issues still require approval.

### Scope and placement

Fold the plug into `LIS_GridComp`, rather than introducing a separate GridComp. Its public boundary accepts fields on the Surface-facing 1D land-tile representation; internally it remaps and redistributes them to LIS's independently decomposed 2D equidistant latitude/longitude domain and transfers LIS exports back to the original land-tile ordering and ownership. This is not a local reshape, and the reverse mapping is not assumed to be an exact inverse. Keep spatial conversion out of `../GEOS_SurfaceGridComp.F90`; eventual LAND/LIS selection requires targeted Surface wiring changes.

Source placement: `LIS_Transfer.F90` in this directory, outside `@LISF`, defines the internal transfer module `LIS_Transfer`, not a separate component or lifecycle. `CMakeLists.txt` now includes it in the `LIS_GridComp` library source list alongside `LIS_GridComp.F90`; this source-list integration is build-verified, but does not provide runtime wiring. The active wrapper `LIS_GridComp.F90`, uncompiled thin wrapper `LIS_GridComp_thin.F90`, Surface, LAND, LISF, and state specs remain unchanged. Eventual integration changes LIS's public fields from the current 2D representation to Surface-facing tile fields, retaining 2D LIS buffers internally.

Intended placement: LAND and LIS are alternatives at the same level under Surface, not parent and child and not simultaneously active:

```text
Surface
  `-- either LAND
      or     LIS_GridComp [internal plug] -> LISF
```

The plug adapts the Surface-to-LIS boundary, not the LAND model boundary. No LAND selection or field forwarding changes are proposed. Surface can select one implementation for its existing land-surface child slot, preserving the child count. The initial interface-only work leaves Surface unchanged; runtime wiring is a later step requiring implementation approval.

### Surface wiring assessment

The selection change is expected to be localized; physical compatibility is the larger task. Surface stores the index returned by `MAPL_AddChild` in `LAND` and uses that index for the land mask, ROUTE connection, and LocStream sharing (`../GEOS_SurfaceGridComp.F90`, `SetServices`, `Initialize`). The index could identify whichever land-surface implementation is selected, preserving the existing child count, `MAPL_LAND` mask, tile transforms, and loops over children. Retaining the ROUTE connection requires LIS to expose the expected `RUNOFF` field with compatible units and timing.

Recommended selection mechanism, pending approval: a separate LAND-versus-LIS resource, leaving `LSM_CHOICE` for the existing LAND implementations. Its name and values remain undecided. Surface would conditionally register LAND or LIS, with build guards to preserve builds without LIS and a clear error if LIS is requested but unavailable. Do not simply add another `LSM_CHOICE` value: Surface currently rejects unsupported values and uses `LSM_CHOICE > 1` to enable Catchment-CN diagnostics (`SetServices`, `Run2`).

Surface also calls `SurfParams_init(LAND_PARAMS, LSM_CHOICE)` (`Initialize`; `../Shared/SurfParams.F90`). The LIS path needs an explicit decision about these Catchment-specific parameter choices and diagnostic branches, not an arbitrary existing model value. Keeping the remapping inside LIS avoids rewriting Surface's tile-distribution machinery, but the unresolved field and two-phase contracts determine the remaining physics-facing changes. This is a source-based scope assessment, not a validated runtime integration.

### Completed skeleton and intended calls

The current API in `LIS_Transfer.F90` consists of geometry containers, private transfer state, and four stubs, not Surface lifecycle entry points or internal `Run1`/`Run2` methods:

- `SurfaceTileGeometry`: allocatable global tile IDs, original owners and local indices, longitude/latitude in degrees, area in square metres, and land mask.
- `LISGridGeometry`: owner, global/owned/buffer column and row bounds, allocatable longitude/latitude arrays in degrees, and a 2D land mask.
- `LISTransferState`: private Surface and LIS geometry members and a mapping-policy placeholder initialized to `LIS_MAPPING_UNSPECIFIED`. The agreed ownership and index requirements below are not implemented by these declarations; communicator representation, a separate active-cell mask, and mapping-policy selection remain implementation gaps.

```fortran
SetupTransfer(surface_geometry, lis_geometry, transfer_state, rc)
SurfaceToLIS(transfer_state, source_name, source_tiles, destination_name, destination_buffer, rc)
LISToSurface(transfer_state, source_name, source_buffer, destination_name, destination_tiles, rc)
CleanupTransfer(transfer_state, rc)
```

`SetupTransfer` accepts both geometry objects as inputs. The forward and reverse interfaces accept separate source/destination field names and `real(real32)` arrays: 1D tiles to a 2D buffer and a 2D buffer to 1D tiles, respectively. All four stubs return the explicit `LIS_TRANSFER_NOT_IMPLEMENTED` status and preserve transfer state and any destination arrays; even setup and cleanup perform no work. No LIS-domain extraction, transfer algorithms, interpolation, redistribution, conversions, field adaptation, LIS execution, or phase scheduling is implemented.

Intended later wrapper call sequence: call `SetupTransfer` during initialization after both geometries are available; in each coupling exchange, call `SurfaceToLIS` before LIS and `LISToSurface` after LIS; call `CleanupTransfer` during finalization. These are intended integration points, not current calls. The exact schedule across Surface's two run phases, including when LIS advances, remains undecided.

### Agreed requirements, not implemented

These are AGREED REQUIREMENTS, NOT IMPLEMENTED behavior. They define the geometry contract for later approved implementation; they do not authorize source or wrapper changes. Source paths in this subsection are relative to this directory.

- Surface ordering and identity: use the land-child LocStream assigned by Surface, not the full Surface stream. All tile geometry arrays and transferred tile fields share that child-stream order. `global_tile_id` is the child's `LOCAL_ID`; `original_local_index` is its 1-based child-stream position, not a full Surface-stream position. Surface assigns masked child streams before initializing its children ([../GEOS_SurfaceGridComp.F90](../GEOS_SurfaceGridComp.F90), `Initialize`); MAPL preserves the selected IDs while packing child entries ([../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90](../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90), `MAPL_LocStreamCreateFromStream`, `MAPL_LocStreamGet`).
- Communicator and owners: initially Surface and LIS must use common communicator membership and rank ordering, while retaining independent spatial decompositions. `original_owner` and LIS `owner` are zero-based ranks in this communicator; do not assume they are MPI world ranks. The state borrows the communicator and must not free it. How to represent and pass this communicator, and how to validate membership and rank ordering, remains an implementation gap in [LIS_Transfer.F90](LIS_Transfer.F90), `LISTransferState` and `SetupTransfer`.
- LIS bounds and buffers: global, owned, and buffer column/row bounds are inclusive global indices. Local field buffers and masks are 1-based; `global_column = buffer_column_bounds(1) + local_column - 1` and likewise for rows. Halo cells are copies, not additional owners. Derive these bounds from LIS's actual domain and decomposition, not Surface's local dimensions or processor layout. LIS distinguishes halo-inclusive sizes from owned sizes ([./@LISF/lis/core/LIS_domainMod.F90](./@LISF/lis/core/LIS_domainMod.F90), `dom_quilt`).
- LIS coordinates: `longitude_degrees` and `latitude_degrees` contain flattened buffer-cell coordinates, including halos, with column varying fastest: `flat_index = local_column + (local_row - 1) * buffer_column_count`. They are not separate longitude and latitude axis arrays. This matches the local `LIS_domain` coordinate indexing in [./@LISF/lis/core/LIS_domainMod.F90](./@LISF/lis/core/LIS_domainMod.F90). Retain the initial equidistant latitude/longitude restriction and validate the extracted geometry against it; do not infer it from array dimensions. Both geometry containers store degrees: explicitly convert MAPL coordinate inputs supplied in radians, and verify the LIS input units before normalization. The extraction path and its unit checks remain unimplemented.
- Physical areas: `area_m2` means physical square metres, normalized using verified input provenance. Reject missing or ambiguous areas at geometry setup; never guess units or a normalization factor. MAPL can return a null `TILEAREA` when its area-validity flag is false ([../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90](../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90), `MAPL_LocStreamGet`); a non-null array alone does not establish the required unit provenance. Extraction, normalization, and rejection checks remain unimplemented.
- Masks: `land_mask` denotes physical land, distinct from active computational membership. Do not overload it with `gindex > 0`; LIS populates `gindex` using domain-mask and valid-surface-point selection ([./@LISF/lis/core/LIS_domainMod.F90](./@LISF/lis/core/LIS_domainMod.F90)). A separate active-cell mask requires a later type change; it is absent from [LIS_Transfer.F90](LIS_Transfer.F90), `LISGridGeometry`. Transfer eligibility remains a field-policy decision, not an automatic consequence of either mask.
- Ownership and lifetime: `LISTransferState` owns copies of both geometries and its mapping resources, but borrows the communicator. Capture geometry only after both Surface and LIS geometries are available; release state-owned geometry and mappings before LIS/MAPL finalization. Rebuild them when either geometry or decomposition changes. These are requirements for [LIS_Transfer.F90](LIS_Transfer.F90), `SetupTransfer` and `CleanupTransfer`, not current behavior: the stubs copy nothing, allocate or release nothing, and still return `LIS_TRANSFER_NOT_IMPLEMENTED`; there are no current callers.
- Precision and unresolved policy: retain the current `real(real32)` geometry and transfer-array representation in [LIS_Transfer.F90](LIS_Transfer.F90). Do not silently change the precision contract; conversions from source default-real arrays are a future implementation detail. Field mappings and units, halo filling, conservation, uncovered-cell handling, and the Surface phase schedule remain unresolved. Agreement on geometry does not select a transfer backend or resolve those policies.

### Confirmed initialization blocker

The active [LIS_GridComp.F90](LIS_GridComp.F90), `Initialize`, calls `LIS_config_init(cmd_args=.false., vm=vm, comm=comm)`. [./@LISF/lis/core/LIS_coreMod.F90](./@LISF/lis/core/LIS_coreMod.F90), `LIS_config_init` / `lisconfig_generic`, explicitly rejects `vm` together with `comm` or either `nx` or `ny` and calls `LIS_endrun`. This is an existing source-confirmed blocker, not a runtime result from the transfer skeleton.

Proposed remedy, NOT an approved fix: use VM-only initialization, `LIS_config_init(cmd_args=.false., vm=vm)`. The VM-only branch reuses the incoming VM and sets `LIS_init_esmf = .false.` in `lisconfig_generic`. This proposal does not validate the common-communicator requirement or make the wrapper runnable; no wrapper edit is authorized here.

### Implementation status and remaining steps

1. Completed: the internal transfer skeleton, its addition to the library source list, and compilation, linking, and installation in the user's build. The user ran `make -j8 install` and reported success; the fixture's `build/ifort/Debug/log.build` records `LIS_Transfer` compilation, `LIS_GridComp` target completion, and installation. Neither wrapper calls the transfer module, no Surface lifecycle signatures or run-phase methods were added, and no runtime or remapping verification has been performed.
2. Geometry, ownership, and index requirements are agreed above, but their implementation remains future work requiring approval: represent the borrowed communicator, add a separate active-cell mask, extract LIS's actual domain and decomposition and the assigned Surface child stream, and validate ordering, bounds, coordinates, units, and area provenance. The containers and stub signatures do not yet fulfill those requirements. Field policy remains unresolved, and the private mapping-policy placeholder has no selection interface or implementation. Implement setup, cleanup, and named-field transfers only after the relevant implementation and policy decisions are approved; do not claim successful transfers from placeholders.
3. Before runtime integration, obtain approval for the selector and coupling decisions below. Then wire mutually exclusive LAND/LIS registration in Surface, add the required build guards, and handle the approved parameter, diagnostic, routing, and phase differences. This later stage is not part of the current skeleton or source-list integration.
4. After each approved implementation stage, perform a read-only correctness and completeness audit, then a separate quality review. Report findings and await approval before implementing remedies. The user's completed build verification does not establish runtime coupling or remapping correctness; do not configure, compile, run tests, or run the model as part of this documentation correction.

### Open issues requiring decisions

- Runtime wiring: approve the LAND-versus-LIS selector and conditional registration/build handling described above. Only one occupies Surface's existing land-surface child slot, so no increase in child count is needed. Do not route LIS through LAND or register the internal plug separately.
- Surface parameters and diagnostics: decide the LIS treatment of `LAND_PARAMS`, `SurfParams_init`, and Catchment/Catchment-CN-specific branches. A separate selector does not by itself remove these assumptions.
- Routing: establish the Surface-facing `RUNOFF` mapping, units, timing, and land-tile ownership before retaining the existing connection to ROUTE.
- Field contract: Surface supplies names such as `PS`, `TA`, and `QA`, whereas the LIS draft consumes `PSURF`, `TAIR`, and `QAIR`; Surface also requests exports not provided by the LIS draft (`../GEOS_SurfaceGridComp.F90`, `Run1`/`DOCDS`, `Run2`/`DOTYPE`; `LIS_GridComp_thin.F90`, `Run`). Names alone do not establish equivalent physical quantities. Mapping, aggregation, unit conversion, and missing exports remain unresolved.
- Run phases: Surface invokes phases 1 and 2 for its existing land child, while the LIS draft registers one run method. Decide the sibling LIS branch's phase contract, when LIS advances, and what the plug returns in each phase; do not advance LIS twice merely to satisfy both calls.
- Geometry implementation: the agreed requirements above settle child-stream ordering, owner/rank numbering, bounds and indexing, coordinate layout, units, and resource lifetime, but do not implement them. Communicator representation, the separate active-cell mask, geometry extraction, and validation still need approved implementation; derive the target domain and decomposition from LIS. The existing initialization blocker above needs a separately approved remedy before runtime integration.
- Halo handling: `LIS_rc%lnc` and `%lnr` include halos, whereas `%lnc_red` and `%lnr_red` describe owned cells (`@LISF/lis/core/LIS_domainMod.F90`, `dom_quilt`). Distinguish owned bounds from buffer bounds, arrange forcing coverage for halos, and avoid double-counting halos on export.
- Mapping policy: decide conservation requirements, land-mask treatment, unmapped-cell behavior, categorical-field handling, and the acceptable loss of tile-level variability. The inspected ESMF implementation rejects conservative regridding with an ESMF LocStream source (`ESMF_FieldRegrid.F90`); do not silently select nearest-neighbor interpolation or assume a MAPL LocStream provides conservative ESMF geometry. Leave the backend unspecified.
- Performance: transfers in both directions may require communication and interpolation. Transfer-state setup and application should be separate interfaces so reusable mappings are possible; no performance claim has been measured.
- Other LIS blockers: this plan addresses domain decomposition only. The lifecycle, coupling API, forcing/export, timestep, and restart issues in #1882 remain outside this change; the thin wrapper is not made runnable by this skeleton.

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
