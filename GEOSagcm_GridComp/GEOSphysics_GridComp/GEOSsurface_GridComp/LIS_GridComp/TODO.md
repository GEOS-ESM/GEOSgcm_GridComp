# LIS_GridComp: TODO

Updated 2026-12-22. Coupling issues are tracked in [NASA-LIS/LISF#1882](https://github.com/NASA-LIS/LISF/issues/1882). Historical observations below need rechecking before fixes.

## Domain Decomposition

### Current Status

[GeosLisTransfer.F90](GeosLisTransfer.F90) exposes two transfer routines taking caller-owned arrays and retained ESMF geometry directly. GEOS tile values are 1D arrays and LIS grid values are 2D arrays. Source arrays have `intent(in)`; callers must treat destination values as undefined on failure. `lis_to_geos` is implemented with a stored route; `geos_to_lis` still returns failure:

```fortran
geos_to_lis(geos_esmf_locstream, geos_tile_values, lis_grid, lis_grid_values, rc)
lis_to_geos(route, lis_grid, lis_grid_values, geos_esmf_locstream, geos_tile_values, rc)
```

[tests/test_lis_to_geos.F90](tests/test_lis_to_geos.F90) exercises `create_lis_grid`, `make_lis_to_geos_route` and `lis_to_geos` on synthetic LIS metadata: a column-decomposed grid with asymmetric halos, a LocStream in reverse cell order, and four transfers on one route. Its ctests (label `GEOS-LIS`: 1 PET, 2 PETs, 2 PETs with an empty PET) passed on 2026-12-22 (`make build-tests && ctest -L GEOS-LIS --output-on-failure`). They do not cover `convert_mapl_locstream_to_esmf`, radians input, a real LIS domain or cells without tiles.

The transfer routines are public; the module remains default-private. In the active [LIS_GridComp.F90](LIS_GridComp.F90), `Run` retrieves `COUPLING_GEOMETRY` once and passes its ESMF LocStream and Grid through the forcing/export helpers. `set_lis_forcing` calls the GEOS-tile-to-LIS-grid transfer before `LIS_grid2tile`; `set_geos_export` calls `LIS_tile2grid` before the LIS-grid-to-GEOS-tile transfer. Both use the current VM communicator, allocate a halo-inclusive local LIS-grid buffer per call, and propagate transfer failures. Only the forcing helper retains a field-name argument, `lis_varname`, for the LIS forcing-state lookup. These are wired call paths; only the export path has a working transfer. [LIS_StateSpecs.rc](LIS_StateSpecs.rc) declares all fields as tile fields (`DIMS` `t`). [LIS_GridComp_thin.F90](LIS_GridComp_thin.F90) remains an uncompiled draft and does not use the transfer module. The user reported a successful ifort Debug build of the direct-array interfaces on 2026-12-21; runtime validation remains pending.

`GeosLisTransfer.F90` implements two public geometry helpers: `convert_mapl_locstream_to_esmf` copies MAPL coordinates into an ESMF LocStream, and `create_lis_grid` constructs an ESMF Grid of owned LIS cells with coordinates copied from the halo-inclusive LIS arrays. `LIS_GridComp.Initialize` calls both after `MAPL_GenericInitialize` and the LIS initialization sequence through `LIS_metforcing_init`, retaining their handles in component-owned `COUPLING_GEOMETRY` internal state. `Finalize` destroys the ESMF LocStream, Grid, and separately created DistGrid before LIS teardown, then releases the private state. The borrowed MAPL LocStream is not destroyed. The user reported successful builds of the geometry-lifecycle work and, on 2026-12-21, of the direct-array refactor. Runtime validation with a real LIS domain and the GEOS-to-LIS transfer remain pending.

### Owned Cells And Halos: Investigation And Handoff

Source inspection on 2026-12-20 established the following; no build or runtime tests were run for this investigation:

- [LIS_historyMod.F90](./@LISF/lis/core/LIS_historyMod.F90), `grid2tile`, requires a full `LIS_rc%lnc(nest) x LIS_rc%lnr(nest)` buffer and reads `gvar(col,row)` for every local tile. It does not skip halo tiles.
- [LIS_domainMod.F90](./@LISF/lis/core/LIS_domainMod.F90) constructs tiles over the full local rectangle, including eligible halo cells. Tile column and row indices are relative to that halo-inclusive rectangle. The reduced dimensions `lnc_red` and `lnr_red` count owned cells only.
- [LIS_historyMod.F90](./@LISF/lis/core/LIS_historyMod.F90), `tile2grid_local`, zeroes the full grid buffer and accumulates tile values weighted by `fgrd * pens`. Cells without tiles remain zero; those zeros do not by themselves establish valid physical export values.
- [LIS_readConfig.F90](./@LISF/lis/core/LIS_readConfig.F90) reads `Halo size along x:` and `Halo size along y:` into `halox` and `haloy`. The coupling cannot assume zero halos without an explicit configuration constraint.
- The current `create_lis_grid` describes owned cells only, whereas both wrapper helpers allocate halo-inclusive buffers. Shrinking those buffers to reduced dimensions would violate the native conversion routines' layout requirements.

Recommended contract, pending LIS-team confirmation and implementation: retain the current transfer signatures and full LIS buffers. For GEOS-to-LIS forcing, transfer into owned cells and populate halo copies from their owners before returning success and calling `LIS_grid2tile`. Filling only the owned rectangle leaves halo-tile forcing undefined. For LIS-to-GEOS exports, run `LIS_tile2grid` on the full buffer and transfer only its owned rectangle; halo copies must not become additional source cells. Define storage outside participating cells, but use an explicit eligibility/mask policy rather than interpreting zero as valid data.

The owned rectangle within a one-based, halo-inclusive buffer follows the offset relationship already used by `create_lis_grid`:

```fortran
pet = LIS_localPet + 1
col_start = LIS_ews_ind(NEST, pet) - LIS_ews_halo_ind(NEST, pet) + 1
row_start = LIS_nss_ind(NEST, pet) - LIS_nss_halo_ind(NEST, pet) + 1
col_end = col_start + LIS_rc%lnc_red(NEST) - 1
row_end = row_start + LIS_rc%lnr_red(NEST) - 1
```

No general halo-exchange routine was identified in the searched LIS core interfaces. Searches also covered the NUOPC coupling code and halo/exchange procedure names and ESMF halo calls across LIS Fortran sources; this is not proof that no suitable facility exists. An ESMF-based exchange is a candidate, but its API, Field storage layout, boundary handling, and cleanup have not yet been verified for this use.

- [ ] Ask the LIS team to confirm the forcing-halo responsibility and identify an existing exchange routine or coupling pattern. No reply or sending confirmation is recorded.
- [ ] After that clarification, verify the chosen halo mechanism and Field layout against the existing full buffers before implementing transfers. Reuse owned-region metadata; do not introduce duplicate geometry or buffer storage without a demonstrated need.
- [ ] Establish the participating tile/cell mapping and test the one-to-one assumption before choosing exact redistribution versus regridding. Define the active-cell mask separately from halo ownership.
- [ ] Implement the GEOS-to-LIS route and transfer. LIS-to-GEOS stores its route at Initialize and releases it at Finalize; it passes the synthetic ctests.
- [ ] Validate both transfer directions with different decompositions, nonzero halos, empty ranks, and repeated fields. LIS-to-GEOS passes the synthetic ctests (1 and 2 PETs, nonzero asymmetric halos, an empty PET, four transfers on one route); it is not yet run with a real LIS domain. GEOS-to-LIS still intentionally returns failure.

#### Teams Message Draft

Hi all, I have a question about halo handling in the GEOS-LIS coupling. Our ESMF Grid represents only owned LIS cells, while the buffers passed to `LIS_grid2tile` and `LIS_tile2grid` use the halo-inclusive `lnc x lnr` dimensions. From the source, `LIS_grid2tile` reads values for every local tile, including tiles in halo cells.

For coupled atmospheric forcing, is the expectation that the coupler supplies valid values in both owned and halo cells before calling `LIS_grid2tile`? Is there an existing LIS routine or coupling pattern for populating those halos from the owning ranks?

Our proposed approach is to transfer forcing into owned cells, exchange halos, then call `LIS_grid2tile`. For exports, we would call `LIS_tile2grid` and send only the owned rectangle back to GEOS. Does that match the intended usage?

### Naming Convention

Surface-LIS interface names identify the model, representation, and role: `GeosTile`, `LisTile`, `GeosGrid`, or `LisGrid`. Types use PascalCase, such as `CouplingGeometry`; variables and routines use snake_case, such as `geos_tile_values`, `lis_grid_values`, and `geos_to_lis`. The transfer routines are `geos_to_lis` and `lis_to_geos`. Only needed types are defined. Framework conversions retain names such as `convert_mapl_locstream_to_esmf`; external MAPL, ESMF, and LIS API names are unchanged.

### Requirements

- Keep remapping inside LIS_GridComp. The intended Surface-facing representation is 1D land tiles; LIS uses its independently decomposed 2D latitude/longitude grid. Redistribution is not a local reshape, and the reverse mapping is not assumed to be an exact inverse.
- Use the land-child LocStream, preserving tile IDs, order, and ownership. Read existing LIS coordinates and owned/halo decomposition metadata for the relevant nest rather than duplicating geometry arrays. Relevant sources: [../GEOS_SurfaceGridComp.F90](../GEOS_SurfaceGridComp.F90), `Initialize`; [./@LISF/lis/core/LIS_domainMod.F90](./@LISF/lis/core/LIS_domainMod.F90), `LIS_quilt_domain`.
- The initial coupling assumes common communicator membership and rank ordering, not a common spatial decomposition. Source check on 2026-12-22: `Initialize` passes the current VM to `LIS_config_init`; `spmd_init_generic` takes `LIS_localPet`, `LIS_npes` and `LIS_mpi_comm` from it, and `LIS_quilt_domain` gathers the decomposition arrays in rank order on that communicator. `ESMF_DistGridCreate` with `deBlockList` and no `delayout` uses the default DELayout (DE `i` on PET `i`), so `create_lis_grid`'s block order matches LIS PET order. Distinguish owned cells from halo copies to avoid double-counting exports.
- Caller-owned arrays and geometry must remain valid throughout each transfer. Source arrays have `intent(in)`; the wrapped LIS-to-GEOS destination has `intent(inout)` and must not be read after a failed transfer. Allocate workspace only when needed. `MAPL_LocStreamGet` allocates coordinate copies under GNU Fortran, which consumers must release; other coordinate pointers and ID/area pointers are aliases. See [../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90](../../../../../../Shared/@MAPL/base/MAPL_LocStreamMod.F90).
- The LocStream conversion requires MAPL input coordinates in radians. `MAPL_LocStreamCreateFromFile` converts file coordinates from degrees to radians, and `MAPL_LocStreamCreateFromStream` preserves them when creating child streams (rechecked 2026-12-22: every assignment to `GeoLocation%X/%Y` in `MAPL_LocStreamMod.F90` either multiplies by `MAPL_PI/180.` or copies an already converted value); alternate coordinate providers must satisfy the same contract. `create_lis_grid` treats LIS coordinates as degrees. Neither helper converts angular units. Assume Surface areas are steradians and convert with `MAPL_RADIUS**2` only if square metres are needed. Revisit this assumption for square-metre inputs such as MAPL's EASE path. Runtime coordinate and area provenance remain unverified, and MAPL may return no tile areas.
- Distinguish physical land (`LIS_LMLC(nest)%landmask == 1.0`) from computational activity (`LIS_domain(nest)%gindex > 0`). Field eligibility and conservation requirements determine mask handling.

### Provisional ESMF Transfer Design

LIS-to-GEOS is implemented using `ESMF_REGRIDMETHOD_NEAREST_STOD`; it builds and passes the synthetic ctests, but is not run with a real LIS domain. GEOS-to-LIS remains a failure stub, and its design below is provisional. Both transfer interfaces omit explicit communicators and use the component ESMF VM. The [ESMF reference](https://earthsystemmodeling.org/docs/release/latest/ESMF_refdoc/node5.html#sec:regrid) and inspected Baselibs ESMF source support nearest-neighbor LocStream-to-Grid transfers; source inspection is not runtime validation.

Assume each Surface land tile matches exactly one participating LIS cell, and each participating cell matches exactly one tile. Halo copies do not count as separate cells. This assumption is unverified. We want to copy values, not average them or apply area weights.

The ESMF objects have different jobs: `ESMF_LocStream` and `ESMF_Grid` describe the points and cells; `ESMF_Field` holds values; `ESMF_RouteHandle` stores the precomputed transfer instructions.

Decisions for the LIS-to-GEOS direction, recorded 2026-12-21 (implemented; covered by the synthetic ctests):

- Keep the `associated` guard on each export in `Run`. MAPL associates export pointers consistently across ranks, so every rank takes the same branch; mark the guarded transfer as a collective call in a comment.
- Defer the source mask: regrid without `srcMaskValues`. Cells without LIS tiles hold zeros from `LIS_tile2grid`, and a mask would silently substitute a neighbouring land value for a mismatched tile. The one-to-one check (`check_lis_to_geos_route`, run in `Initialize`) exposes such mismatches instead. Add a mask from `LIS_domain(NEST)%gindex > 0` only if that check shows GEOS tiles do not line up with LIS cells.
- Retain an `ESMF_RouteHandle` directly in `CouplingGeometry`. `make_lis_to_geos_route` wraps scratch arrays in temporary Fields at Initialize, stores the route, then destroys the Fields. Each export wraps the halo-inclusive LIS grid buffer and the GEOS tile array with `ESMF_DATACOPY_REFERENCE`, applies the cached route, and destroys the temporary Fields without copying values. Shared private helpers give setup and transfer Fields the same layout, including LIS halo padding. Finalize releases the route before destroying geometry. Noncontiguous buffers are rejected. The synthetic ctests cover an empty PET and differing per-PET halo widths; a real LIS domain does not yet.

#### 1. Prepare the Geometry

Prepare the geometry after LIS domain initialization, once Surface geometry is available. The LIS-to-GEOS route is also stored at Initialize; GEOS-to-LIS route timing remains provisional.

1. **Create the Surface LocStream:** `Initialize` calls `convert_mapl_locstream_to_esmf(locstream, rc)` from [GeosLisTransfer.F90](GeosLisTransfer.F90) and retains the result as `geos_esmf_locstream` in its private geometry state. It requires coordinates already in radians and creates an `ESMF_LocStream` with `ESMF_COORDSYS_SPH_RAD`, preserving local tile order and rank ownership. The handle is passed to the transfer stubs; actual field transfers and runtime validation remain pending. See [MAPL_LocStream to ESMF_LocStream Conversion](#mapl_locstream-to-esmf_locstream-conversion).

2. **Create the LIS Grid:** `Initialize` calls `create_lis_grid(rc)` from [GeosLisTransfer.F90](GeosLisTransfer.F90) after LIS domain initialization and retains the result as `lis_grid` in its private geometry state; the user reported successful builds before and after the direct-array refactor, but runtime validation remains pending. It creates an `ESMF_DistGrid` from LIS's owned-cell rectangles, creates a cell-center `ESMF_Grid` with R8 coordinates in degrees, checks local dimensions against the reduced LIS dimensions, and copies owned-cell coordinates using offsets into LIS's halo-inclusive arrays. `Finalize` retrieves its DistGrid before destroying the Grid, then destroys the DistGrid.

    *Note:* Mask cells outside the coupling only if needed. A required cell without a matching Surface tile is an error, not a reason to mask it.

    *Note:* Represent each cell once, on its owning rank. LIS tile conversion reads halo copies too; resolve their update mechanism as described in the owned-cell and halo investigation above.

3. **Keep the Geometry for Reuse:** The LocStream, Grid, and LIS-to-GEOS route are retained in component-owned `COUPLING_GEOMETRY` internal state and released during finalization. `Run` retrieves this state and passes geometry and the export route through the helpers. Only the GEOS-to-LIS transfer remains a failure stub.

    *Note:* If coordinates, tile order, decomposition, or communicator changes, rebuild the affected geometry and invalidate its routes.

*Alternative:* Supply explicit tile-cell pairs with coefficients of one to `ESMF_FieldSMMStore` instead of using nearest-neighbor regridding. We would need to compute those pairs and translate them to ESMF sequence indices. Check layout compatibility and cleanup requirements before choosing this option.

#### 2. Apply the Computed Transform

The steps below describe reusing each direction's route for subsequent variables and calls. LIS-to-GEOS setup is implemented at Initialize with scratch arrays; GEOS-to-LIS setup remains provisional. Steps 3 and 4 are alternative paths: use only the requested direction.

1. **Create the Transfer Fields:** Create an `ESMF_Field` on the cached `ESMF_LocStream` referencing the data in the existing Surface Field on MAPL's `TILEGRID`, without changing values, tile order, or rank ownership. Allocate a local LIS-grid array and create an `ESMF_Field` on the cached `ESMF_Grid` referencing it. No regridding occurs in this step.

    *Note:* The LIS-to-GEOS source Field references the full buffer with `totalLWidth = [ews - ews_halo, nss - nss_halo]` and `totalUWidth = [ewe_halo - ewe, nse_halo - nse]` for the local PET. The Grid describes owned cells only.

2. **Create and Cache the Route Handle:** LIS-to-GEOS calls `ESMF_FieldRegridStore` with temporary source and destination Fields and `ESMF_REGRIDMETHOD_NEAREST_STOD` at Initialize. Save the route handle for reuse with compatible fields. Surface-to-LIS route creation remains unimplemented.

    *Note:* All ranks must coordinate route creation and participate in collective regridding calls, even with no local values.

    *Note:* Route creation may overwrite destination data. Create only the requested direction's route to protect the current source.

    *Note:* Decide how to initialize cells outside the mapping; regridding zeros the entire destination region by default.

3. **Transfer Surface Forcing to LIS:** Call `ESMF_FieldRegrid` with the cached Surface-to-LIS route to fill the local LIS-grid array, then use `LIS_grid2tile` to copy those values to LIS tiles.

    *Note:* Populate forcing halo copies before calling `LIS_grid2tile`; the mechanism remains unresolved pending LIS-team clarification.

4. **Transfer LIS Exports to Surface:** Use `LIS_tile2grid` to fill the full local LIS-grid array, wrap it in a Field with the halo widths above, wrap the Surface tile array on the retained LocStream, and call `ESMF_FieldRegrid` with the cached LIS-to-Surface route. The owned cells supply the regrid; no explicit array copy or slice is used.

5. **Clean Up After Each Transfer:** Destroy the temporary ESMF Fields before releasing the local LIS-grid array. Leave the borrowed Surface data intact, and keep the cached geometry and route handles for reuse.

6. **Clean Up at Finalization:** Before LIS finalization, release cached routes with `ESMF_FieldRegridRelease` and destroy the geometry objects we created. Clear the cache without destroying borrowed MAPL or LIS objects.

Refinement tasks for both parts:

- [x] After computing the transform, inspect the mapping across all ranks to check our one-to-one coupling assumption, coverage, and unique cell ownership. Implemented as `check_lis_to_geos_route` in [GeosLisTransfer.F90](GeosLisTransfer.F90), using the transpose route; `Initialize` prints the four mismatch counts and fails if any is nonzero. Coordinate agreement uses `0.5 * min(LIS_domain(NEST)%dx, LIS_domain(NEST)%dy)` degrees; the check asserts a latlon LIS grid with positive spacing. All four GEOS-LIS ctests pass. The `np1`, `np2`, and `np2_empty` cases check a one-to-one layout, one deactivated owned cell reported as `[0, 0, 0, 1]`, and one moved cell centre reported as `[1, 0, 0, 0]`. The `np2_shared` case checks `[0, 1, 1, 0]`, `[0, 1, 1, 1]`, and `[2, 1, 1, 0]`; all modes also test rejection of a non-latlon grid and `dy = 0`. The check has not been run on a real LIS domain. See [ONE_TO_ONE_MAPPING.md](ONE_TO_ONE_MAPPING.md).
- [ ] Resolve the remaining Grid and Field layout questions. ESMF LocStream construction, R8 coordinate keys, and pointer-based Field creation were checked in the Baselibs source; see the conversion section below. MAPL's `MAPL_LocStreamCreateTileGrid` builds `TILEGRID` from tile IDs without adding geographic coordinates there; LIS's `LIS_vecGrid` and `LIS_vecTile` are vector-space grids. Their reuse for geographic regridding is unverified.
- [ ] Define participating cells, checks across ranks, and halo handling.
- [ ] Verify our value-buffer layouts against the Field constructors before adding copies, especially the halo-inclusive LIS buffer. The LocStream Field pointer constructor supports borrowed storage; this does not establish compatibility with every caller's buffer. Borrowed pointers must remain valid while used.
- [ ] Settle the GEOS-to-LIS transfer method, cache setup, and cleanup; LIS-to-GEOS uses initialization-time nearest-neighbor route setup and finalization-time release.
- [ ] Check transferred values, tile order, coverage, halos, and cache reuse across fields and reinitialization. LIS-to-GEOS passes the synthetic ctests, which check values, destination order, route reuse, shared cells and unused active cells, but not a real LIS domain or reinitialization; GEOS-to-LIS remains unimplemented.

### MAPL_LocStream to ESMF_LocStream Conversion

Create a separate ESMF geometry object from the MAPL points, not a type cast or a field-value transfer. Preserve local tile order and rank ownership. This construction does not establish the assumed one-to-one correspondence with LIS cells.

The public helper `convert_mapl_locstream_to_esmf` implements geometry construction and coordinate copying only. It reads the local count, collectively creates the LocStream and R8 coordinate keys, then obtains and copies MAPL coordinates on nonempty PETs. GNU coordinate copies are released immediately after copying; borrowed aliases are left intact. All PETs participate in construction, including those with no local tiles. The caller owns the returned LocStream; initialization wiring, retention, and finalization are implemented. The helper does not copy MAPL tile IDs or field values. The user reported successful builds, most recently on 2026-12-21; runtime validation of the production path remains pending.

*Note:* The radian-based conversion below is conditional on verified input units. `MAPL_LocStreamGet` exposes no `coordSys`, the MAPL LocStream stores no coordinate-system flag, and `MAPL_LocStreamCreateSimple` copies supplied coordinates without unit conversion or validation. Surface's LocStream is the exchange LocStream, which [GEOS_GcmGridComp.F90](../../../../GEOS_GcmGridComp.F90) creates with `MAPL_LocStreamCreateFromFile` (radians), and Surface's child subsets preserve those values; LIS_GridComp is not yet added as a Surface child, so its stream's provenance depends on that wiring. Setting that flag labels coordinates; it does not convert them. Degree inputs must be converted to radians or declared as `ESMF_COORDSYS_SPH_DEG`; unknown inputs require an explicit caller contract, not inference from numeric ranges or attached-Grid metadata. The synthetic round-trip example explicitly supplies radians and does not verify this production assumption.
1. **Read the MAPL Coordinates:** Use `MAPL_LocStreamGet` to obtain `NT_LOCAL`, `TILELONS`, and `TILELATS` from the land-child LocStream. Keep the coordinates in radians.

    *Note:* Under GNU Fortran, the getter allocates coordinate copies; release those after copying. Otherwise the coordinate pointers are borrowed aliases and must not be deallocated.

2. **Create the ESMF LocStream:** Call `ESMF_LocStreamCreate(localCount=NT_LOCAL, coordSys=ESMF_COORDSYS_SPH_RAD, ...)` collectively in the component's current ESMF VM. The constructor uses one decomposition element per PET and defaults to local indices starting at 1.

    *Note:* The constructor gathers counts and assigns consecutive global index blocks in PET order; it does not sort or redistribute coordinates. These indices are not automatically MAPL's `LOCAL_ID` values. MAPL tile IDs and other metadata are not copied by this construction.

3. **Copy the Coordinates:** Allocate `ESMF:Lon` and `ESMF:Lat` keys with `ESMF_LocStreamAddKey(..., keyTypeKind=ESMF_TYPEKIND_R8, ...)`. Retrieve their storage with `ESMF_LocStreamGetKey` and fill it in MAPL tile order, converting precision but not angular units.

    *Note:* Copy rather than reference the coordinates because regridding requires R8 keys, while MAPL exposes default-real coordinates that may be strided views or, under GNU Fortran, temporary allocated copies. ESMF-owned R8 storage handles the precision conversion and keeps the cached geometry independent of those arrays' layout and lifetime. This is a one-time geometry copy, not a per-transfer copy of field values. Set `keyUnits="Radians"`; the LocStream's coordinate-system flag controls interpretation.

4. **Retain the Geometry:** Cache the ESMF LocStream for transfers. Destroy it after its transfer Fields and routes are released; leave the original MAPL LocStream intact.

    *Note:* Field values are separate from coordinate keys. At transfer time, `ESMF_FieldCreate(locstream=..., farrayPtr=..., datacopyflag=ESMF_DATACOPY_REFERENCE, ...)` can reference the existing Surface value array. Destroying that Field does not deallocate the borrowed array, which must remain valid while the Field uses it.

Existing MAPL precedent: [LocStreamFactoryMod](../../../../../../Shared/@MAPL/base/MAPL_LocStreamFactoryMod.F90) creates ESMF LocStreams from coordinate arrays. Its `create_locstream_on_proc` method retains local points, whereas `create_locstream` places points on PET 0. Both expect degrees and convert to radians. Follow the construction pattern directly once MAPL input coordinates are verified to be radians, avoiding a degrees round trip.

Source inspection used the checkout at `/ford1/share/gmao_SIteam/Baselibs/ESMA-Baselibs-8.34.0/src/esmf`, identified by the installation's `esmf.mk`. Relevant routines are `ESMF_LocStreamCreateFromLocal`, `ESMF_LocStreamAddKeyAlloc`, `ESMF_PointListCreateFrmLocStream`, and the `ESMF_FieldCreateLSDataPtr` constructor family. The checkout revision was not independently verified.

Standalone example: [locstream_roundtrip.F90](locstream_roundtrip.F90) creates a MAPL LocStream, copies its coordinates into ESMF-owned R8 keys, and reconstructs a MAPL LocStream using the retained backing Grid and tile IDs. Compiled with `mpiifort -fpp -O0 -g -check all -traceback` against the existing MAPL build and ESMF under `$BASEDIR/Linux` from `ifort-stack`. Runs on one rank (2 points) and two ranks (2 and 3 points) passed exact coordinate, count, local-order, and retained-ID checks. The ESMF LocStream is destroyed before checking the reconstructed coordinates. This tests synthetic geometry, not regridding, field values, empty ranks, or a full MAPL metadata round trip. The inspected MAPL module has no public LocStream destructor; the example destroys the ESMF objects but leaves private MAPL allocations to process exit.

Source verification of `convert_mapl_locstream_to_esmf` on 2026-12-20 (no build or run):

- Point count, `ESMF:Lon`/`ESMF:Lat` key names, R8 key type, `ESMF_DATACOPY_REFERENCE` default in `ESMF_LocStreamGetKey`, ESMF ownership of the created DistGrid and key arrays, and the `__GFORTRAN__` deallocation all match the MAPL and ESMF source.
- `ESMCI_CoordSys_ConvertToCart` maps both `SPH_RAD` and `SPH_DEG` to unit-sphere Cartesian coordinates, so the `SPH_RAD` LocStream can be regridded against the `SPH_DEG` LIS Grid.
- Empty PETs: `DistGrid::create` with a deBlockList accepts zero-element blocks, and the collective `ESMF_LocStreamAddKey` calls run on every PET before the `local_count > 0` guard. The case where every PET is empty (global `maxIndex` 0) was not traced.
- `ESMF_FieldRegridStore` rejects conservative methods for Fields built on a LocStream; tile/grid transfers are limited to bilinear, patch or nearest-neighbor methods.
- MAPL coordinates are R4, so the R8 keys carry R4 precision.

- [ ] Verify construction and transfer with zero-local-tile ranks, including valid empty coordinate and value buffers. All PETs must participate; end-to-end empty-rank behavior remains untested.
- [ ] Once LIS_GridComp is wired as the land child, confirm its LocStream is a subset of the tile-file exchange LocStream, not one built with `MAPL_LocStreamCreateSimple`.
- [ ] Verify coordinate order, Field bounds, borrowed-data lifetime, and cleanup with the actual Surface arrays. The standalone geometry example passed, but the wired conversion helper still needs production runtime validation; GEOS-to-LIS field transfer remains unimplemented.

### Open Tasks

- [ ] Revisit the cost of allocating a local LIS-grid buffer for each forcing and requested export once redistribution can be measured.
- [x] Expose direct-array transfer routines for the LIS_GridComp caller, retaining default-private module visibility; remove the field wrapper types and pass retained ESMF geometry through the helpers.
- [x] Wire transfer calls in the active [LIS_GridComp.F90](LIS_GridComp.F90) (`set_lis_forcing`, `set_geos_export`); `lis_to_geos` is implemented, `geos_to_lis` remains a failure stub.
- [x] Change [LIS_StateSpecs.rc](LIS_StateSpecs.rc) from xy fields to Surface-facing tile fields. Child selection, field contracts, and phase scheduling remain unresolved below.
- [ ] Decide whether to wire the transfer module into [LIS_GridComp_thin.F90](LIS_GridComp_thin.F90) or retire the draft.
- [x] Implement `convert_mapl_locstream_to_esmf` and `create_lis_grid` geometry helpers; this records source implementation, not build or runtime validation.
- [x] Wire both geometry helpers after LIS domain initialization and once the Surface LocStream is available; retain geometry for transfers and destroy owned ESMF objects during finalization. The user reported successful builds before and after the direct-array refactor (2026-12-21); runtime validation remains pending.
- [ ] Validate the owned LIS grid against a real domain, including coordinate units, cell centers, decomposition, and halo offsets.
- [ ] Choose and implement the mapping method. Resolve conservation, categorical fields, uncovered cells, halo coverage, and tile-level variability before choosing interpolation. Recheck backend capabilities, including ESMF LocStream support, against the selected library; no backend is selected.
- [ ] Define field mappings and units. Previously noted Surface names include `PS`, `TA`, and `QA`, while LIS uses `PSURF`, `TAIR`, and `QAIR`; recheck contracts in [../GEOS_SurfaceGridComp.F90](../GEOS_SurfaceGridComp.F90), `Run1`/`Run2`, and the LIS wrappers. Names alone do not establish equivalence.
- [ ] Wire LAND and LIS as mutually exclusive alternatives in Surface's existing land-child slot. Decide the selector and build guards; check `LSM_CHOICE`, Catchment-CN diagnostics, and `SurfParams_init(LAND_PARAMS, LSM_CHOICE)` before reusing an existing LAND choice. Relevant source: [../GEOS_SurfaceGridComp.F90](../GEOS_SurfaceGridComp.F90), `SetServices`, `Initialize`, `Run2`.
- [ ] Preserve the ROUTE connection only after defining compatible `RUNOFF` units, timing, and ownership.
- [ ] Resolve the two-phase Surface contract and when LIS advances. Do not advance LIS twice merely to satisfy two calls. Introduce persistent mappings or lifecycle interfaces only if needed.
- [ ] After implementation, validate spatial mapping, MPI redistribution, units, and phase scheduling. A successful build alone does not establish coupling correctness.

## Initialization Blocker

[./@LISF/lis/core/LIS_coreMod.F90](./@LISF/lis/core/LIS_coreMod.F90), `lisconfig_generic`, rejects `vm` combined with `comm`, `nx` or `ny` and calls `LIS_endrun`.

- [x] [LIS_GridComp.F90](LIS_GridComp.F90), `Initialize`, now passes `vm` only to `LIS_config_init`; that path uses the incoming VM and sets `LIS_init_esmf = .false.`. Not built or runtime-validated.
- [ ] Validate at runtime that LIS uses GEOS's communicator through the incoming VM.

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