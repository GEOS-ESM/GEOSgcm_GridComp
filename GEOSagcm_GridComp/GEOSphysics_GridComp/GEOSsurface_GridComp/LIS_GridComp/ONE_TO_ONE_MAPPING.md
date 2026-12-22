# GEOS Tile to LIS Cell Mapping Check

This note describes how to check the assumption in [TODO.md](TODO.md) that each GEOS land tile matches exactly one participating LIS cell, and each participating cell matches exactly one GEOS tile. The transpose-route check below is implemented and passes all four GEOS-LIS ctests (`np1`, `np2`, `np2_empty`, and `np2_shared`), including the mismatch and guard checks; it has not been run on a real LIS domain.

## Terms

- **GEOS tile:** one element of the MAPL land LocStream built from the GEOS tile file, converted to an `ESMF_LocStream` by `convert_mapl_locstream_to_esmf`. ESMF sees only its lon/lat point, in radians. GEOS tiles form a 1D list distributed across ranks.
- **LIS cell:** one point of the LIS 2D domain of `gnc x gnr` cells, centred at `LIS_domain(NEST)%lon` and `%lat` in degrees. Each rank owns a rectangle plus a halo; `create_lis_grid` builds an `ESMF_Grid` from the owned cells. Active cells have `LIS_domain(NEST)%gindex > 0`.
- **LIS tile:** a subdivision of a LIS cell, such as by landcover, in `LIS_domain(NEST)%tile(t)` with `%col` and `%row` naming its cell. LIS computes on LIS tiles; `LIS_tile2grid` combines them into cell values and `LIS_grid2tile` copies cell values back.

**The ESMF route connects GEOS tiles and LIS cells; LIS's own routines connect LIS cells and LIS tiles. This note covers only the first link.**

## The Stored Route

`make_lis_to_geos_route` in [GeosLisTransfer.F90](GeosLisTransfer.F90) calls `ESMF_FieldRegridStore` with `ESMF_REGRIDMETHOD_NEAREST_STOD`. The route holds a sparse matrix $W$, and `lis_to_geos` applies it as $\text{GEOS tiles} = W \cdot \text{LIS cells}$. Each row of $W$ (one per GEOS tile) has a single 1, in the column of that GEOS tile's nearest owned LIS cell. Nearest-neighbour always finds a cell, so a GEOS tile with no real LIS counterpart is still mapped, silently.

## Is One-to-One Required?

Not strictly. Each direction needs a weaker condition.

- **LIS to GEOS (implemented):** each GEOS tile's nearest cell must be active (`LIS_domain(NEST)%gindex > 0`) and close to the GEOS tile. Several GEOS tiles may share a cell, and unused cells do not matter. If a GEOS tile maps to a cell with no LIS tiles, it receives 0.0: `LIS_tile2grid` resolves to `tile2grid_local` in [@LISF/lis/core/LIS_historyMod.F90](@LISF/lis/core/LIS_historyMod.F90), which zeroes the grid and accumulates LIS tile values, so cells without LIS tiles stay 0.0.
- **GEOS to LIS (not implemented):** every active cell needs a nearby GEOS tile. Otherwise nearest-neighbour fills it from a distant GEOS tile. If several GEOS tiles fall in one cell, choose between picking one and averaging.

**One-to-one matters only for exact redistribution** (explicit pairs with coefficients of one through `ESMF_FieldSMMStore`, the alternative in [TODO.md](TODO.md)) or to guarantee that nothing is dropped or duplicated, which "copy values, not average them" implies. *Whether the GEOS tile file and the LIS domain line up this way is not known.*

## What a Full Check Tests

1. **Distance:** each GEOS tile is within `0.5 * min(LIS_domain(NEST)%dx, LIS_domain(NEST)%dy)` of its cell centre. Without this, the counts below can pass even when GEOS tiles and LIS cells are offset.
2. **Shared cells:** no cell is used by more than one GEOS tile.
3. **Unmatched active cells:** every cell with `gindex > 0` is used by a GEOS tile.
4. **Inactive targets:** no GEOS tile uses a cell with `gindex <= 0`.

The LIS-to-GEOS export needs only 1 and 4; GEOS-to-LIS also needs 3; one-to-one needs all four.

`gindex > 0` marks cells LIS computes on, set from `dommask`, landcover and surface type in `create_tilespace` in [@LISF/lis/core/LIS_domainMod.F90](@LISF/lis/core/LIS_domainMod.F90). It is not physical land (`LIS_LMLC(NEST)%landmask == 1.0`); which of the two the GEOS tiles should match is still open.

## When to Run It

The check depends only on geometry, which is fixed after `Initialize`: GEOS tile coordinates from the tile file, LIS cell centres and `gindex` from the LIS domain and parameter inputs, and the route built once. Run it once per configuration, and again after changing the GEOS tile file or resolution, the LIS domain or parameter file, or the surface-type selection in `lis.config`. The rank count should not change nearest-neighbour results; *Unverified:* whether ESMF breaks exact distance ties identically across decompositions.

## Distance Check

Send LIS cell-centre longitude and latitude to the GEOS tiles through the stored route with `lis_to_geos`, then compare on each GEOS tile with its own coordinates, converted from radians to degrees, wrapping the longitude difference to ±180. Reduce the mismatch count across ranks.

The tolerance is in degrees only when `LIS_rc%lis_map_proj == "latlon"`. `dx` and `dy` are read from the `DX` and `DY` attributes of the LIS domain file; `dy` is set to 0.0 if `DY` is missing. *Inferred:* for Lambert grids they are in km (`LIS_microMetCorrection.F90` treats `dx > 1` as km), so the check asserts a latlon projection and positive spacing.

## Counting Methods for Checks 2 to 4

Both methods count how many GEOS tiles chose each cell.

### Transpose Route

$W^T$ runs the other way: $\text{LIS cells} = W^T \cdot \text{GEOS tiles}$, so each cell receives the sum of the GEOS tiles that chose it. `ESMF_FieldRegridStore` returns it through the optional `transposeRoutehandle` argument (added in ESMF 8.8.0, `ESMF_FieldRegrid.F90`). In the Baselibs source, `ESMCI_Mesh_Regrid_Glue.C` builds it by swapping the source and destination indices of the same weights, in the routine that also handles LocStream point lists, so it can be requested in the same call inside `make_lis_to_geos_route` without a second search.

Fill a GEOS tile field with 1.0 and apply $W^T$. Each owned cell then holds its GEOS tile count on its owning rank, including GEOS tiles on other ranks: more than 1 fails check 2, 0 with `gindex > 0` fails check 3, more than 0 with `gindex <= 0` fails check 4. Tests are local; only the mismatch counts are reduced.

Cost: a second route to store and release, and a third wrapped Field on the LIS grid. This is the method implemented; see the plan below.

### Cell-ID Transfer

Fill each owned cell with its global ID, `col + (row - 1) * gnc`, and call `lis_to_geos`; each GEOS tile then holds its cell's ID. This is the pattern of `run_case(2)` in [tests/test_lis_to_geos.F90](tests/test_lis_to_geos.F90).

A GEOS tile on one rank can choose a cell owned by another, so counting needs a global view: each rank adds its GEOS tiles' IDs into an integer array of size `gnc * gnr`, summed with `ESMF_VMAllReduce`. Check 3 also needs a global `gindex > 0` array, reduced the same way, because `gindex` is local.

Cost: no new ESMF objects, but two full-domain arrays on every rank. Real32 holds integer IDs exactly only up to $2^{24} \approx 16.8$ million cells.

### Comparison

| | Transpose route | Cell-ID transfer |
|---|---|---|
| New ESMF use | `transposeRoutehandle` | none |
| Memory | local only | `gnc * gnr` per rank, twice |
| Domain-size limit | none | about 16.8 million cells |
| Where counts end up | owning rank | every rank |

## Implementation Plan

All five steps are done. The check uses the transpose route, runs in `Initialize`, and handles latlon LIS grids only.

1. **Return the transpose route:** add an optional `intent(out)` argument `transpose_route` to `make_lis_to_geos_route(lis_grid, geos_esmf_locstream, route, transpose_route, rc)` in [GeosLisTransfer.F90](GeosLisTransfer.F90), passed to the existing `ESMF_FieldRegridStore` call as `transposeRoutehandle`. Callers that omit it get no transpose route.
2. **Add the check:** a public, collective `check_lis_to_geos_route(lis_grid, geos_esmf_locstream, route, transpose_route, mismatch_counts, rc)` in the same module, returning the four counts summed across ranks. It first asserts `LIS_rc%lis_map_proj == 'latlon'` and positive `dx` and `dy`.
    - Distance: copy `LIS_domain(NEST)%lon` and `%lat` into halo-inclusive `(lnc, lnr)` real32 buffers, send them to the GEOS tiles with `lis_to_geos`, and compare with the LocStream's `ESMF:Lon` and `ESMF:Lat` keys, converted to degrees when the LocStream is `ESMF_COORDSYS_SPH_RAD`, with the longitude difference wrapped to ±180, against `0.5 * min(dx, dy)`.
    - Counts: wrap a GEOS tile field of 1.0 and a zeroed `(lnc, lnr)` LIS grid field with the existing private helpers, apply `ESMF_FieldRegrid` with the transpose route, and test owned cells only, using the same halo offsets as `wrap_lis_grid_values`.
    - Reduce the four integers with `ESMF_VMAllReduce` and `ESMF_REDUCE_SUM`. The check only returns the counts; the caller decides whether to fail.
3. **Call it in `Initialize`:** in [LIS_GridComp.F90](LIS_GridComp.F90), after `make_lis_to_geos_route`, request the transpose route, run the check, release the transpose route with `ESMF_FieldRegridRelease` (also when the check fails), and print the counts on PET 0; it is not kept in `CouplingGeometry`. Fail `Initialize` if any count is nonzero: one-to-one is required for now, and non-one-to-one mappings will be handled later.
4. **Extend the ctest:** in [tests/test_lis_to_geos.F90](tests/test_lis_to_geos.F90), set `lis_map_proj = 'latlon'`, `dx = dy = 1.0` and `gindex` (1 on owned cells, -1 on halo cells), and request the transpose route. Normal and `empty` modes expect `[0, 0, 0, 0]` initially, `[0, 0, 0, 1]` after deactivating PET 0's first owned cell, and `[1, 0, 0, 0]` after reactivating it and moving its centre one degree east. The `np2_shared` ctest moves cell 2's tile to cell 1 without changing its PET, leaving two tiles on different PETs sharing cell 1 and cell 2 unused; it expects `[0, 1, 1, 0]`, `[0, 1, 1, 1]`, and `[2, 1, 1, 0]` for those same checks. Every mode also checks for a nonzero return code with a non-latlon projection and with `dy = 0`, restoring the metadata afterward. All modes retain the four value transfers and release the transpose route. The build and all four GEOS-LIS ctests pass, including the shared-mode and guard additions.
5. **Update the docs:** mark this note and the mapping item in [TODO.md](TODO.md) as implemented and passing the ctests, pending a run on a real LIS domain.

## Open Questions

- Handling non-one-to-one mappings (shared cells, active cells without GEOS tiles); deferred, `Initialize` fails on them for now.
- Whether GEOS tiles should match `gindex > 0` or `landmask == 1.0` cells.
- The tolerance for non-latlon LIS projections; the check fails on them for now.
