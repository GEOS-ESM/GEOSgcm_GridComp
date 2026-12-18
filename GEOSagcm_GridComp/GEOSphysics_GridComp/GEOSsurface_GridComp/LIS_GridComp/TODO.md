# LIS_GridComp: TODO

Updated 2026-12-18. Coupling issues are tracked in [NASA-LIS/LISF#1882](https://github.com/NASA-LIS/LISF/issues/1882). Historical observations below need rechecking before fixes.

## Domain Decomposition

### Current Status

[LIS_Transfer.F90](LIS_Transfer.F90) contains `SurfaceTileField` and `LISGridField` argument bundles and two transfer stubs. Surface values are borrowed 1D pointers with a LocStream and field name; LIS values are borrowed 2D pointers with a field name. Neither bundle copies field arrays. Both routines return failure without modifying destination values:

```fortran
redistribute_surface_to_lis(source, destination, communicator, rc)
redistribute_lis_to_surface(source, destination, communicator, rc)
```

The field types and transfer routines are public; the module remains default-private. The compiled [LIS_GridComp.F90](LIS_GridComp.F90) calls them: `set_lis_forcing` redistributes each Surface tile import into a local LIS-grid buffer and scatters it into the LIS forcing tile array with `LIS_grid2tile`; `set_geos_export` gathers each requested LIS tile export with `LIS_tile2grid` and redistributes it to the Surface tiles. Both use the component LocStream and the current VM communicator, allocate a local LIS-grid buffer per call, and propagate transfer failures. [LIS_StateSpecs.rc](LIS_StateSpecs.rc) declares all fields as tile fields (`DIMS` `t`). `LIS_Transfer.F90` also holds `surface_locstream_coords_to_lis_cells`, a private helper that maps LocStream coordinates to global LIS cell IDs for equidistant lat/lon grids; nothing calls it yet. [LIS_GridComp_thin.F90](LIS_GridComp_thin.F90) remains an uncompiled draft and does not use the transfer module. The original skeleton was previously reported built by the user, but the current interfaces and wiring have not been built or tested. Both redistribution routines still fail, so no remapping or runtime coupling exists or has been verified.

### Requirements

- Keep remapping inside LIS_GridComp. The intended Surface-facing representation is 1D land tiles; LIS uses its independently decomposed 2D latitude/longitude grid. Redistribution is not a local reshape, and the reverse mapping is not assumed to be an exact inverse.
- Use the land-child LocStream, preserving tile IDs, order, and ownership. Read existing LIS coordinates and owned/halo decomposition metadata for the relevant nest rather than duplicating geometry arrays. Relevant sources: [../GEOS_SurfaceGridComp.F90](../GEOS_SurfaceGridComp.F90), `Initialize`; [./@LISF/lis/core/LIS_domainMod.F90](./@LISF/lis/core/LIS_domainMod.F90), `LIS_quilt_domain`.
- The initial coupling assumes common communicator membership and rank ordering, not a common spatial decomposition. Distinguish owned cells from halo copies to avoid double-counting exports.
- Borrowed value targets and metadata must remain valid while used. Do not modify source pointer targets; derived-type `intent(in)` does not enforce that. Allocate workspace only when needed. `MAPL_LocStreamGet` allocates coordinate copies under GNU Fortran, which consumers must release; other coordinate pointers and ID/area pointers are aliases. See [../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90](../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90).
- MAPL coordinates are radians; LIS coordinates are degrees. Assume Surface areas are steradians and convert with `MAPL_RADIUS**2` only if square metres are needed. Revisit this assumption for square-metre inputs such as MAPL's EASE path. Runtime area provenance remains unverified, and MAPL may return no tile areas.
- Distinguish physical land (`LIS_LMLC(nest)%landmask == 1.0`) from computational activity (`LIS_domain(nest)%gindex > 0`). Field eligibility and conservation requirements determine mask handling.

### Open Tasks

- [ ] Revisit the cost of allocating a local LIS-grid buffer for each forcing and requested export once redistribution can be measured.
- [x] Expose the field types and routines for the intended LIS_GridComp caller, retaining default-private module visibility.
- [x] Wire redistribution calls in the compiled [LIS_GridComp.F90](LIS_GridComp.F90) (`set_lis_forcing`, `set_geos_export`).
- [x] Change [LIS_StateSpecs.rc](LIS_StateSpecs.rc) from xy fields to Surface-facing tile fields. Child selection, field contracts, and phase scheduling remain unresolved below.
- [ ] Decide whether to wire the transfer module into [LIS_GridComp_thin.F90](LIS_GridComp_thin.F90) or retire the draft.
- [ ] Use or remove `surface_locstream_coords_to_lis_cells`, and verify it against a real LIS domain, including cell-center coordinate conventions and its tolerance-based match check.
- [ ] Choose and implement the mapping method. Resolve conservation, categorical fields, uncovered cells, halo coverage, and tile-level variability before choosing interpolation. Recheck backend capabilities, including ESMF LocStream support, against the selected library; no backend is selected.
- [ ] Define field mappings and units. Previously noted Surface names include `PS`, `TA`, and `QA`, while LIS uses `PSURF`, `TAIR`, and `QAIR`; recheck contracts in [../GEOS_SurfaceGridComp.F90](../GEOS_SurfaceGridComp.F90), `Run1`/`Run2`, and the LIS wrappers. Names alone do not establish equivalence.
- [ ] Wire LAND and LIS as mutually exclusive alternatives in Surface's existing land-child slot. Decide the selector and build guards; check `LSM_CHOICE`, Catchment-CN diagnostics, and `SurfParams_init(LAND_PARAMS, LSM_CHOICE)` before reusing an existing LAND choice. Relevant source: [../GEOS_SurfaceGridComp.F90](../GEOS_SurfaceGridComp.F90), `SetServices`, `Initialize`, `Run2`.
- [ ] Preserve the ROUTE connection only after defining compatible `RUNOFF` units, timing, and ownership.
- [ ] Resolve the two-phase Surface contract and when LIS advances. Do not advance LIS twice merely to satisfy two calls. Introduce persistent mappings or lifecycle interfaces only if needed.
- [ ] After implementation, validate spatial mapping, MPI redistribution, units, and phase scheduling. A successful build alone does not establish coupling correctness.

## Initialization Blocker

Rechecked 2026-12-17: [LIS_GridComp.F90](LIS_GridComp.F90), `Initialize`, passes both `vm` and `comm` to `LIS_config_init`. [./@LISF/lis/core/LIS_coreMod.F90](./@LISF/lis/core/LIS_coreMod.F90), `lisconfig_generic`, rejects that combination and calls `LIS_endrun`.

- [ ] Resolve initialization before runtime integration. Candidate: pass `vm` only; that path uses the incoming VM and sets `LIS_init_esmf = .false.`. This has not been implemented or runtime-validated.

## Wrapper And LISF Follow-Up

The observations below were recorded on 2026-11-26 and 2026-12-02. Except for the current export calls explicitly noted below, they were not reverified during this cleanup. Treat them as investigation tasks, not confirmed current defects. Paths beginning with `lis/` are inside [@LISF](./@LISF).

### Exports

Current source rechecked: the active wrapper calls `LISGEOS_alloc_states`, `NoahMP50_setgeosexport`, and `LISGEOS_dealloc_states`. Earlier notes recorded replacement of MOC `GetDiagnostic` access with this export path. See [ARCHITECTURE.md](ARCHITECTURE.md), sections 3 and 8.

- [ ] Verify export coverage. Earlier notes counted 37 of 38 fields, with no LISGEOS member for `SWD`; recheck against [LIS_StateSpecs.rc](LIS_StateSpecs.rc) and `LISGEOS_export` before relying on that count.
- [ ] Reconcile catalog descriptions: earlier inspection found `qh_t` from `hfx`, `avgsurft_t` from `tsfcmean` rather than the catalog's `tg`, and `landcover` as raw NoahMP vegetation type.
- [ ] Verify runoff units. Earlier inspection found `totalrunoff = (runsf + runsb) / soiltimestep`, while the state spec described an amount per soil step. Check `runsf`, `runsb`, `soiltimestep`, `qs_t`, and `qsb_t` in `NoahMP50_convert_to_GEOSexport`; see issue item 13.
- [ ] Recheck missing allocations in `LISGEOS_alloc_states` for `ustar_t`, `vai_t`, `sh2o4_t`, and 2D `ustar`/`vai`; inspect `LISGEOS_reset_states` and `LISGEOS_dealloc_states` too. The wrapper contains guarded tile-array allocation workarounds; remove them only after the LISF allocation path is fixed.
- [ ] Recheck duplicate gridding in `surfaceModel_setexport_noesmf` for `avgsurft`, `emiss`, `qle`, `evap`, `greenness`, `landcover`, `nee`, `canopint`, and `tair_t2m`.
- [ ] Correct stale routine names in `lis/surfacemodels/land/noahmp.5.0/cpl_geos/README.md` if still present: earlier notes identified references to nonexistent `NoahMP50_geosCplMod.F90` and `NoahMP50_geoscpl_init`.
- [ ] Build and validate the current export path; old notes did not establish runtime correctness.

### GEOS Coupling Run Mode

These tasks concern possible reuse of `lis/runmodes/geos_cpl_mode`, not a decision to replace the active wrapper with the thin draft.

- [ ] Verify plugin registration and compatible `Running mode`. Earlier inspection found `NoahMP50_setgeosexport` registered for `"GEOS coupling"`, but `noahmp50_f2t` not registered there; the direct wrapper used a compatible mode such as `"retrospective"`. Recheck `LIS_lsmMod.F90` and `LIS_lsm_pluginMod.F90`. The alternative setexport path also referenced `LISWRF_export` and omitted fields; do not assume it is interchangeable with the active direct export call.
- [ ] Verify `RM_GEOS_COUPLING` and required sources in the current build configuration. Earlier generated `LIS_plugins.h` and `Filepath` included them, but that is not a current build result.
- [ ] Inspect `lisgeosinit_coupled.F90`: its recorded `nx`/`ny`/`comm` initialization creates an ESMF lifetime issue when embedded in GEOS. Also recheck runmode registration, the uninitialized `coupled` argument, hard-coded `met_nf = 17`, and assimilation/perturbation/irrigation initialization requirements.
- [ ] Check restart and model support. Earlier notes found unconditional `LIS_surfaceModel_readrestart` (NoahMP's cold-start path handled this) and no GEOS-mode f2t registration for open water. Sources: `lisgeosinit_coupled.F90`, `NoahMP50_readrst.F90`, `LIS_openwatermodel_pluginMod.F90`.
- [ ] Inspect `lisgeosrun_coupled.F90` for unallocated `data_chs2`, `data_cqs2`, and `data_xice`, unsupported forcing requirements, and duplicate `ESMF_FieldGet` for `tmnField`. Recheck against the LIS-team changes below.

### LIS-Team Answers And Precipitation

Email answers recorded 2026-12-02 are communication history, not proof that promised changes have landed.

- [ ] Track removal of forcings NoahMP computes internally: `Emiss`, `Ch`, `Chs2`, `Cqs2`, `Q2sat`, `Forc_Hgt`, `Cosz`, `XICE`, and `TMN`. The LIS team said these would be removed from the GEOS run mode, also addressing the unallocated forcing buffers above.
- [ ] Track the agreed initial use of total precipitation rather than phase-split forcing. The team said phase-split entries would remain commented in the catalog. Reconcile `RAINFCONV_F`, `RAINFSHCONV_F`, `RAINFLS_F`, `GRAUPELF`, and `HAILF` in [LIS_StateSpecs.rc](LIS_StateSpecs.rc) with the final catalog.
- [ ] Ask whether `snowfall_flux` should be removed when total precipitation includes snow. This was unanswered; see [ARCHITECTURE.md](ARCHITECTURE.md), Observation 3.
- [ ] Resolve rate-versus-amount contracts separately for the direct wrapper and GEOS run mode. The team described GEOS-mode input as an amount in `kg m-2` per step. Earlier inspection found `lisgeosrun_coupled` divides `data_prcp` by `LIS_rc%nts(n)`, while the direct wrapper passes a rate into Rainf. `NoahMP50_main.F90` forms `RAINBL = ts * prcp / forc_count`, and `ForcingVarInTransferMod.F90` divides `RAINBL` by `DTBL`. Recheck this chain before changing units; do not apply an amount conversion to both paths indiscriminately.
- [ ] Reconcile catalog `total_precipitation` units with the intended path and confirm GEOS heartbeat versus NoahMP timestep. Earlier notes found `LIS_update_timestep` reduces `LIS_rc%nts(n)` from its initial 86400 to the model timestep; amount-per-heartbeat and amount-per-model-step inputs are interchangeable only when the intervals match. See [ARCHITECTURE.md](ARCHITECTURE.md), Observations 13 and 14.

### Missing Lifecycle Work

- [ ] Determine whether the direct wrapper needs `LIS_setDynparams(n)` before `LIS_surfaceModel_f2t`. Earlier notes found the GEOS run mode calls it but the wrapper does not; the effect on greenness/LAI and other parameters remains unverified.
- [ ] Determine whether `LIS_core_init` is required for clock and alarm setup. Earlier notes found it imported but not called by the wrapper; compare `lisgeosinit_coupled` and `lis/core/LIS_coreMod.F90`.
- [ ] Reconcile output/restart ordering. Earlier notes found `lisgeosrun_coupled` writes before physics except on the first step, while the wrapper writes restarts in `Record` and does not call `LIS_surfaceModel_output`. Check `NoahMP50_writerst.F90` alarm/endtime handling before changing the schedule.

## Documentation Follow-Up

Historical observations from November; omissions have not been reverified during this cleanup.

- [ ] Check [../ARCHITECTURE.md](../ARCHITECTURE.md) for the LIS child directory, optional build behavior, nested LISF repository, and link to [ARCHITECTURE.md](ARCHITECTURE.md).
- [ ] Check the GEOSgcm_GridComp architecture and agent guide for LIS placement and the nested LISF repository.
- [ ] Check the fixture architecture and agent guide against its component list, including LISF and optional LIS build documentation. These are separate repository edits, not part of transfer implementation.