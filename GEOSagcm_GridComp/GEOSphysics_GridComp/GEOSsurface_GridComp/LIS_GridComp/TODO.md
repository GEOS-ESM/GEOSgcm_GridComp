# LIS_GridComp: TODO

Noted 2026-11-26, updated 2026-12-02. Re-check each item against the current source before fixing.

## Domain-decomposition plug plan

Recorded 2026-12-16 for item 2 of [NASA-LIS/LISF#1882](https://github.com/NASA-LIS/LISF/issues/1882). Status: the original transfer skeleton was added to the library source list and compiled, linked, and installed in the user's build. The current geometry foundation is partially implemented: extraction routines, an active-cell mask, and communicator state declarations are present, but the new declarations, extraction code, and naming edits have not been built or tested; only static checks have been performed. Neither wrapper calls the module, and no runtime or remapping verification has been performed. Setup, cleanup, full geometry validation, field-policy decisions, transfer algorithms, runtime integration, and remedies for the open issues remain pending approval and implementation.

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

### Partial geometry foundation and intended calls

The current API in [LIS_Transfer.F90](LIS_Transfer.F90) consists of geometry containers, private transfer state, two public snake_case extraction routines, and four stubs, not Surface lifecycle entry points or internal `Run1`/`Run2` methods:

- `SurfaceTileGeometry`: allocatable global tile IDs, original owners and local indices, longitude/latitude in degrees, area in square metres, and land mask.
- `LISGridGeometry`: owner, global/owned/buffer column and row bounds, allocatable longitude/latitude arrays in degrees, and separate 2D physical `land_mask` and computational `active_mask` arrays.
- `LISTransferState`: private Surface and LIS geometry members, a mapping-policy placeholder initialized to `LIS_MAPPING_UNSPECIFIED`, an integer `borrowed_communicator` initialized to `MPI_COMM_NULL`, and `geometry_initialized` initialized to `.false.`. These declarations do not implement setup or resource lifetime management; the communicator remains null and the flag false until future setup is implemented.

```fortran
extract_surface_tile_geometry(land_child_stream, communicator, area_convention, geometry, rc)
extract_lis_grid_geometry(nest, communicator, geometry, rc)
```

The Surface routine takes a `type(MAPL_LocStream), intent(in)` child stream and mandatory integer `intent(in)` communicator and area convention; the LIS routine takes integer `intent(in)` nest and communicator. Their outputs are respectively `type(SurfaceTileGeometry), intent(out)` and `type(LISGridGeometry), intent(out)`, with integer `intent(out)` status `rc`. Each returns `LIS_TRANSFER_SUCCESS` after assigning owned geometry copies on success, or `LIS_TRANSFER_INVALID_GEOMETRY` on its explicit validation failures. Because `geometry` is `intent(out)`, prior output is not preserved on failure. Geometry storage remains `real(real32)`; these routines do not populate `LISTransferState`.

Surface extraction checks a recognized `area_convention`, a non-null communicator and successful rank query, stream association, getter status, nonnegative local tile count, associated ID/coordinate/area arrays with matching sizes, finite source coordinates and areas, positive source areas, finite converted coordinates and areas, and converted latitudes within 90 degrees. It copies `LOCAL_ID` and child-stream ordering, records the communicator rank and 1-based local indices, and sets every `land_mask` entry true, assuming the caller supplies the land-only child stream; it does not check tile types. MAPL coordinate inputs are converted from radians to degrees. Mandatory `LIS_AREA_STERADIANS` multiplies areas by `MAPL_RADIUS**2`, where `MAPL_RADIUS` is 6371000 m ([../../../../../../Shared/@MAPL/shared/Constants/PhysicalConstants.F90](../../../../../../Shared/@MAPL/shared/Constants/PhysicalConstants.F90)); `LIS_AREA_SQUARE_METRES` leaves values unchanged apart from conversion to `real32`. Unknown area conventions and missing area arrays are rejected. The caller must verify area provenance; the actual runtime input and its convention have not been identified, and selecting a convention does not validate its truth.

The coordinate units above and LIS's degree-valued source coordinates are verified source API contracts, not validation of actual runtime input units. [../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90](../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90), `MAPL_LocStreamGet`, returns allocated longitude/latitude copies under `__GFORTRAN__`; extraction frees those copies after use. The non-GNU coordinate pointers and ID/area pointers are aliases and are not freed.

LIS extraction checks domain, mask, size-array and coordinate allocation; nest and decomposition-array rank bounds; an initialized `PROJ_LATLON` projection with positive finite `dlon` and `dlat`; a non-null communicator and successful rank query; and equality of that rank with `LIS_localPet`. It does not compare communicator membership or rank ordering. It checks positive global dimensions, nonempty positive inclusive decomposition bounds, buffer containment in the global domain, owned containment in the buffer, agreement with local/owned sizes and projection dimensions, cell-count overflow, coordinate lengths, mask shapes, finite coordinates and physical mask values, and latitudes within 90 degrees. It copies actual LIS bounds and flattened source coordinates, sets physical `land_mask` from `LIS_LMLC(nest)%landmask == 1.0`, and sets separate `active_mask` from `LIS_domain(nest)%gindex > 0`. The projection and increment checks do not verify actual coordinate spacing or full equidistant geometry consistency.

```fortran
setup_transfer(surface_geometry, lis_geometry, transfer_state, rc)
surface_to_lis(transfer_state, source_name, source_tiles, destination_name, destination_buffer, rc)
lis_to_surface(transfer_state, source_name, source_buffer, destination_name, destination_tiles, rc)
cleanup_transfer(transfer_state, rc)
```

`setup_transfer` accepts both geometry objects as inputs. The forward and reverse interfaces accept separate source/destination field names and `real(real32)` arrays: 1D tiles to a 2D buffer and a 2D buffer to 1D tiles, respectively. All four stubs return the explicit `LIS_TRANSFER_NOT_IMPLEMENTED` status and preserve transfer state and any destination arrays; even setup and cleanup perform no work. Geometry extraction and the coordinate/area normalization described above are implemented, but transfer algorithms, interpolation, redistribution, field-unit conversions, field adaptation, LIS execution, and phase scheduling are not implemented in this module.

Intended later wrapper call sequence: call `setup_transfer` during initialization after both geometries are available; in each coupling exchange, call `surface_to_lis` before LIS and `lis_to_surface` after LIS; call `cleanup_transfer` during finalization. These are intended integration points, not current calls. The exact schedule across Surface's two run phases, including when LIS advances, remains undecided.

### Agreed requirements and partial implementation

These are agreed geometry requirements, only partly implemented by the extraction routines and declarations above. They are not a claim that all requirements are met and do not authorize further source or wrapper changes. Source paths in this subsection are relative to this directory.

- Surface ordering and identity: use the land-child LocStream assigned by Surface, not the full Surface stream. All tile geometry arrays and transferred tile fields must share that child-stream order. Extraction copies `global_tile_id` from the supplied stream's `LOCAL_ID` and sets `original_local_index` to its 1-based position, not a full Surface-stream position; selecting the correct stream remains the caller's responsibility, with no current caller. Surface assigns masked child streams before initializing its children ([../GEOS_SurfaceGridComp.F90](../GEOS_SurfaceGridComp.F90), `Initialize`); MAPL preserves the selected IDs while packing child entries ([../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90](../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90), `MAPL_LocStreamCreateFromStream`, `MAPL_LocStreamGet`).
- Communicator and owners: initially Surface and LIS must use common communicator membership and rank ordering, while retaining independent spatial decompositions. Extraction records `original_owner` and LIS `owner` as zero-based ranks in the supplied communicator, not necessarily MPI world ranks. Both extraction APIs accept the communicator, and `LISTransferState` now declares a borrowed handle, which must not be freed. It remains `MPI_COMM_NULL`: `setup_transfer` neither accepts nor stores a communicator yet. LIS extraction checks rank equality with `LIS_localPet` only; compatibility, membership, and rank-order validation remain pending.
- LIS bounds and buffers: global, owned, and buffer column/row bounds are inclusive global indices. Local field buffers and masks are 1-based; `global_column = buffer_column_bounds(1) + local_column - 1` and likewise for rows. Extraction now derives global bounds from `LIS_rc%gnc/gnr` and owned/buffer bounds from LIS's actual decomposition index arrays using private helper `extract_bounds`, with the checks described above, not from Surface's dimensions or processor layout. Halo cells must remain copies, not additional owners; transfer handling is not implemented. LIS distinguishes halo-inclusive sizes from owned sizes ([./@LISF/lis/core/LIS_domainMod.F90](./@LISF/lis/core/LIS_domainMod.F90), `LIS_quilt_domain`).
- LIS coordinates: extraction copies the actual `LIS_domain` longitude/latitude arrays as flattened buffer-cell coordinates, including halos, with column varying fastest: `flat_index = local_column + (local_row - 1) * buffer_column_count`. They are not separate longitude and latitude axis arrays; this matches [./@LISF/lis/core/LIS_domainMod.F90](./@LISF/lis/core/LIS_domainMod.F90). Both geometry containers store degrees: MAPL radians are converted, and LIS degree-valued coordinates are copied under their source API contracts, without detecting actual input units. The initial equidistant latitude/longitude restriction is only partly checked through projection metadata and positive finite increments; actual coordinate spacing and full geometry validation remain pending.
- Physical areas: `area_m2` means physical square metres. Surface extraction now requires explicit `area_convention`: `LIS_AREA_STERADIANS` multiplies by `MAPL_RADIUS**2` (radius 6371000 m), while `LIS_AREA_SQUARE_METRES` leaves areas unchanged apart from `real32` conversion. Unknown conventions and missing arrays are rejected, with the numeric checks listed above. MAPL can return a null `TILEAREA` when its area-validity flag is false ([../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90](../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90), `MAPL_LocStreamGet`). Neither a non-null array nor the caller's convention establishes provenance: the caller must verify it, and the actual runtime input is not identified. Setup-level validation remains pending; never guess units or a normalization factor.
- Masks: LIS extraction now fills physical `land_mask` from `LIS_LMLC(nest)%landmask == 1.0` and separate computational `active_mask` from `LIS_domain(nest)%gindex > 0`. LIS populates `gindex` using domain-mask and valid-surface-point selection ([./@LISF/lis/core/LIS_domainMod.F90](./@LISF/lis/core/LIS_domainMod.F90)). Surface extraction sets `land_mask` true for every entry, assuming the supplied child stream is land-only, without checking tile types. Transfer eligibility remains a field-policy decision, not an automatic consequence of either mask.
- Ownership and lifetime: extraction returns owned geometry copies on success through `intent(out)` arguments, so prior output is not preserved on failure. Future `LISTransferState` setup must own copies of both geometries and mapping resources while borrowing the communicator. Capture state geometry only after both Surface and LIS geometries are available; release state-owned geometry and mappings before LIS/MAPL finalization and rebuild them when either geometry or decomposition changes. These remain requirements for [LIS_Transfer.F90](LIS_Transfer.F90), `setup_transfer` and `cleanup_transfer`: the stubs copy nothing, allocate or release nothing, and still return `LIS_TRANSFER_NOT_IMPLEMENTED`; the borrowed handle and initialized flag remain null/false, and there are no current callers.
- Precision and unresolved policy: the current `real(real32)` geometry and transfer-array representation in [LIS_Transfer.F90](LIS_Transfer.F90) is retained; extraction explicitly converts source default-real arrays to `real32`. Field mappings and units, halo filling, conservation, uncovered-cell handling, and the Surface phase schedule remain unresolved. Partial geometry implementation does not select a transfer backend or resolve those policies.

### Confirmed initialization blocker

The active [LIS_GridComp.F90](LIS_GridComp.F90), `Initialize`, calls `LIS_config_init(cmd_args=.false., vm=vm, comm=comm)`. [./@LISF/lis/core/LIS_coreMod.F90](./@LISF/lis/core/LIS_coreMod.F90), `LIS_config_init` / `lisconfig_generic`, explicitly rejects `vm` together with `comm` or either `nx` or `ny` and calls `LIS_endrun`. This is an existing source-confirmed blocker, not a runtime result from the transfer skeleton.

Proposed remedy, NOT an approved fix: use VM-only initialization, `LIS_config_init(cmd_args=.false., vm=vm)`. The VM-only branch reuses the incoming VM and sets `LIS_init_esmf = .false.` in `lisconfig_generic`. This proposal does not validate the common-communicator requirement or make the wrapper runnable; no wrapper edit is authorized here.

### Implementation status and remaining steps

1. Build-verified earlier: the original internal transfer skeleton and its addition to the library source list. The user ran `make -j8 install` and reported success; the fixture's `build/ifort/Debug/log.build` records `LIS_Transfer` compilation, `LIS_GridComp` target completion, and installation. That build does not cover the new geometry declarations, extraction routines, or naming edits, which have not been built or tested. Current verification is static only. Neither wrapper calls the transfer module, no Surface lifecycle signatures or run-phase methods were added, and no runtime or remapping verification has been performed.
2. Partially implemented: both public extraction APIs, copies of actual Surface/LIS geometry, explicit Surface area-convention handling, separate physical/active masks, and borrowed-communicator/initialized-state declarations. Their checks and limits are described above; the agreed requirements are not all met. Setup/cleanup, communicator compatibility and membership/rank-order validation, full geometry validation including actual coordinate spacing, and runtime area-provenance identification remain pending. Field policy remains unresolved, and the private mapping-policy placeholder has no selection interface or implementation. Implement setup, cleanup, and named-field transfers only after the relevant implementation and policy decisions are approved; do not claim successful transfers from placeholders.
3. Before runtime integration, obtain approval for the selector and coupling decisions below. Then wire mutually exclusive LAND/LIS registration in Surface, add the required build guards, and handle the approved parameter, diagnostic, routing, and phase differences. This later stage is not part of the current skeleton or source-list integration.
4. After each approved implementation stage, perform a read-only correctness and completeness audit, then a separate quality review. Report findings and await approval before implementing remedies. The user's completed build verification does not establish runtime coupling or remapping correctness; do not configure, compile, run tests, or run the model as part of this documentation correction.

### Open issues requiring decisions

- Runtime wiring: approve the LAND-versus-LIS selector and conditional registration/build handling described above. Only one occupies Surface's existing land-surface child slot, so no increase in child count is needed. Do not route LIS through LAND or register the internal plug separately.
- Surface parameters and diagnostics: decide the LIS treatment of `LAND_PARAMS`, `SurfParams_init`, and Catchment/Catchment-CN-specific branches. A separate selector does not by itself remove these assumptions.
- Routing: establish the Surface-facing `RUNOFF` mapping, units, timing, and land-tile ownership before retaining the existing connection to ROUTE.
- Field contract: Surface supplies names such as `PS`, `TA`, and `QA`, whereas the LIS draft consumes `PSURF`, `TAIR`, and `QAIR`; Surface also requests exports not provided by the LIS draft (`../GEOS_SurfaceGridComp.F90`, `Run1`/`DOCDS`, `Run2`/`DOTYPE`; `LIS_GridComp_thin.F90`, `Run`). Names alone do not establish equivalent physical quantities. Mapping, aggregation, unit conversion, and missing exports remain unresolved.
- Run phases: Surface invokes phases 1 and 2 for its existing land child, while the LIS draft registers one run method. Decide the sibling LIS branch's phase contract, when LIS advances, and what the plug returns in each phase; do not advance LIS twice merely to satisfy both calls.
- Geometry implementation: extraction, separate active-cell masking, and communicator state declarations are present, but setup/cleanup and full geometry validation remain pending. Confirm common communicator membership/rank ordering, verify actual coordinate spacing against the equidistant restriction, identify runtime area provenance, and wire the correct Surface child stream after approval. Existing rank equality and projection/increment checks do not establish all these requirements. The initialization blocker above still needs a separately approved remedy before runtime integration.
- Halo handling: `LIS_rc%lnc` and `%lnr` include halos, whereas `%lnc_red` and `%lnr_red` describe owned cells (`@LISF/lis/core/LIS_domainMod.F90`, `LIS_quilt_domain`). Distinguish owned bounds from buffer bounds, arrange forcing coverage for halos, and avoid double-counting halos on export.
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
