#include "MAPL_ErrLog.h"

module GeosLisTransfer

   use iso_fortran_env, only: real32
   use ESMF
   use MAPL_ErrorHandlingMod, only: MAPL_Return, MAPL_Assert, MAPL_Verify
   use MAPL_LocStreamMod, only: MAPL_LocStream, MAPL_LocStreamGet
   use LIS_coreMod, only: LIS_rc, LIS_domain, LIS_npes, LIS_localPet
   use LIS_coreMod, only: LIS_ews_ind, LIS_ewe_ind, LIS_nss_ind, LIS_nse_ind
   use LIS_coreMod, only: LIS_ews_halo_ind, LIS_nss_halo_ind
   use LIS_coreMod, only: LIS_ewe_halo_ind, LIS_nse_halo_ind

   implicit none
   private

   public :: geos_to_lis, lis_to_geos
   public :: create_lis_grid
   public :: convert_mapl_locstream_to_esmf
   public :: make_lis_to_geos_route
   public :: check_lis_to_geos_route

   ! LIS_GridComp runs a single LIS nest
   integer, parameter :: NEST = 1

contains

   ! Copy MAPL lon and lat into an ESMF LocStream, preserving local order and rank ownership
   ! Input coordinates must be radians, MAPL_LocStreamGet does not report their units
   ! Call collectively in the component VM, including PETs with no local tiles
   ! Caller owns the returned LocStream and must destroy it
   function convert_mapl_locstream_to_esmf(mapl_stream, rc) result(esmf_stream)
      type(MAPL_LocStream), intent(in) :: mapl_stream
      integer, intent(out) :: rc
      type(ESMF_LocStream) :: esmf_stream ! result

      integer :: status, local_count
      real, pointer :: mapl_lon(:), mapl_lat(:)
      real(ESMF_KIND_R8), pointer :: esmf_lon(:), esmf_lat(:)

      call MAPL_LocStreamGet(mapl_stream, NT_LOCAL=local_count, _RC)

      ! Keep each PET's point count, ESMF assigns its own global indices, not MAPL tile IDs
      esmf_stream = ESMF_LocStreamCreate(localCount=local_count, coordSys=ESMF_COORDSYS_SPH_RAD, _RC)

      ! ESMF owns the R8 coordinate keys; this copies geometry, not field values
      call ESMF_LocStreamAddKey(esmf_stream, &
           keyName='ESMF:Lon', &
           keyTypeKind=ESMF_TYPEKIND_R8, &
           keyUnits='Radians', _RC)
      call ESMF_LocStreamAddKey(esmf_stream, &
           keyName='ESMF:Lat', &
           keyTypeKind=ESMF_TYPEKIND_R8, &
           keyUnits='Radians', _RC)

      ! Copy local coordinates from MAPL to ESMF
      if (local_count > 0) then ! empty PETs have no coords to copy
         call MAPL_LocStreamGet(mapl_stream, TILELONS=mapl_lon, TILELATS=mapl_lat, _RC)
         call ESMF_LocStreamGetKey(esmf_stream, keyName='ESMF:Lon', farray=esmf_lon, _RC)
         call ESMF_LocStreamGetKey(esmf_stream, keyName='ESMF:Lat', farray=esmf_lat, _RC)

         ! Convert precision only; SPH_RAD labels the values without converting angular units
         esmf_lon = real(mapl_lon, ESMF_KIND_R8)
         esmf_lat = real(mapl_lat, ESMF_KIND_R8)

         ! GNU MAPL returns coordinate copies; other compilers return borrowed aliases
#ifdef __GFORTRAN__
         deallocate(mapl_lon, mapl_lat)
#endif
      end if

      _RETURN(_SUCCESS)
   end function convert_mapl_locstream_to_esmf

   ! Construct a 2D grid of owned LIS cells, excluding halos
   ! Call collectively on the LIS PETs after LIS domain initialization
   ! Caller must retrieve the DistGrid before destroying the Grid, then destroy the DistGrid
   function create_lis_grid(rc) result(lis_grid)
      integer, intent(out) :: rc
      type(ESMF_Grid) :: lis_grid ! result

      type(ESMF_DistGrid) :: lis_grid_distgrid
      integer :: lis_grid_blocks(2, 2, LIS_npes) ! (column/row, lower/upper bound, PET + 1)
      integer :: status, pet, col, row, local_col, local_row, coordinate_index
      integer :: lower(2), upper(2), offset(2)
      real(ESMF_KIND_R8), pointer :: lis_grid_lon(:, :), lis_grid_lat(:, :)
      character(len=:), allocatable :: errmsg

      ! Use LIS's existing decomposition - one owned rectangle per PET, in global cell indices
      do pet = 1, LIS_npes
         lis_grid_blocks(:, 1, pet) = [LIS_ews_ind(NEST, pet), LIS_nss_ind(NEST, pet)]
         lis_grid_blocks(:, 2, pet) = [LIS_ewe_ind(NEST, pet), LIS_nse_ind(NEST, pet)]
      end do

      ! Describe the distribution separately from the geographic coordinates
      lis_grid_distgrid = ESMF_DistGridCreate( &
           minIndex=[1, 1], &
           maxIndex=[LIS_rc%gnc(NEST), LIS_rc%gnr(NEST)], &
           deBlockList=lis_grid_blocks, _RC)

      ! SPH_DEG labels the coordinates as degrees, it does not convert their values
      lis_grid = ESMF_GridCreate(distgrid=lis_grid_distgrid, &
           name='LIS_owned_grid', &
           coordSys=ESMF_COORDSYS_SPH_DEG, &
           coordTypeKind=ESMF_TYPEKIND_R8, &
           indexflag=ESMF_INDEX_DELOCAL, &
           gridEdgeLWidth=[0, 0], &
           gridEdgeUWidth=[0, 0], _RC)

      ! Allocate cell-center coordinates and get pointers to the Grid's storage
      ! Coordinate dimension 1 is longitude, dimension 2 is latitude
      call ESMF_GridAddCoord(lis_grid, staggerLoc=ESMF_STAGGERLOC_CENTER, _RC)
      call ESMF_GridGetCoord(lis_grid, &
           coordDim=1, &
           staggerLoc=ESMF_STAGGERLOC_CENTER, &
           computationalLBound=lower, computationalUBound=upper, &
           farrayPtr=lis_grid_lon, _RC)
      call ESMF_GridGetCoord(lis_grid, &
           coordDim=2, &
           staggerLoc=ESMF_STAGGERLOC_CENTER, &
           computationalLBound=lower, computationalUBound=upper, &
           farrayPtr=lis_grid_lat, _RC)

      ! The reduced LIS dimensions count owned cells only, not halos
      errmsg = "ESMF grid dimensions differ from the owned LIS domain"
      _ASSERT(all(upper - lower + 1 == [LIS_rc%lnc_red(NEST), LIS_rc%lnr_red(NEST)]), errmsg)

      pet = LIS_localPet + 1 ! LIS decomposition arrays use one-based PET indices

      ! LIS coordinates include halos; offset locates the owned rectangle within those arrays
      offset = [ &
           LIS_ews_ind(NEST, pet) - LIS_ews_halo_ind(NEST, pet), &
           LIS_nss_ind(NEST, pet) - LIS_nss_halo_ind(NEST, pet)]

      ! Map ESMF local indices into LIS's halo-inclusive local column and row
      do row = lower(2), upper(2)
         local_row = row - lower(2) + 1 + offset(2)
         do col = lower(1), upper(1)
            local_col = col - lower(1) + 1 + offset(1)
            ! LIS stores coordinates as a flat array, with columns varying fastest
            coordinate_index = local_col + (local_row - 1) * LIS_rc%lnc(NEST)
            ! Copy the existing degree values into ESMF's R8 coordinate storage
            lis_grid_lon(col, row) = real(LIS_domain(NEST)%lon(coordinate_index), ESMF_KIND_R8)
            lis_grid_lat(col, row) = real(LIS_domain(NEST)%lat(coordinate_index), ESMF_KIND_R8)
         end do
      end do

      _RETURN(_SUCCESS)
   end function create_lis_grid

   ! Call collectively in the component VM, caller releases the route(s).
   subroutine make_lis_to_geos_route(lis_grid, geos_esmf_locstream, route, transpose_route, rc)
      type(ESMF_Grid), intent(in) :: lis_grid
      type(ESMF_LocStream), intent(in) :: geos_esmf_locstream
      type(ESMF_RouteHandle), intent(out) :: route
      type(ESMF_RouteHandle), optional, intent(out) :: transpose_route
      integer, intent(out) :: rc

      integer :: status, local_count
      type(ESMF_Field) :: src_field, dst_field
      real(real32), allocatable, target :: grid_values(:, :), tile_values(:)

      call ESMF_LocStreamGetBounds(geos_esmf_locstream, localDE=0, exclusiveCount=local_count, _RC)
      allocate(grid_values(LIS_rc%lnc(NEST), LIS_rc%lnr(NEST)), source=0.0_real32, _STAT)
      allocate(tile_values(local_count), source=0.0_real32, _STAT)
      src_field = wrap_lis_grid_values(lis_grid, grid_values, _RC)
      dst_field = wrap_geos_tile_values(geos_esmf_locstream, tile_values, _RC)

      call ESMF_FieldRegridStore(src_field, dst_field, &
           regridmethod=ESMF_REGRIDMETHOD_NEAREST_STOD, routehandle=route, &
           transposeRoutehandle=transpose_route, _RC)

      call ESMF_FieldDestroy(src_field, _RC)
      call ESMF_FieldDestroy(dst_field, _RC)

      _RETURN(_SUCCESS)
   end subroutine make_lis_to_geos_route

   ! Count GEOS tile/LIS cell mapping mismatches, summed over PETs
   ! mismatch_counts: [too far, shared, unused active, inactive used]
   ! Assumes a latlon LIS grid (dx and dy in degrees) - call collectively in the component VM
   subroutine check_lis_to_geos_route(lis_grid, geos_esmf_locstream, route, transpose_route, mismatch_counts, rc)
      type(ESMF_Grid), intent(in) :: lis_grid
      type(ESMF_LocStream), intent(in) :: geos_esmf_locstream
      type(ESMF_RouteHandle), intent(inout) :: route
      type(ESMF_RouteHandle), intent(inout) :: transpose_route
      integer, intent(out) :: mismatch_counts(4)
      integer, intent(out) :: rc

      integer :: status, local_count, pet, col, row, offset(2)
      integer :: pet_mismatch_counts(4)
      real(ESMF_KIND_R8) :: tolerance, to_degrees
      real(ESMF_KIND_R8), pointer :: tile_lon(:), tile_lat(:)
      real(real32), allocatable, target :: grid_lon(:, :), grid_lat(:, :), tile_count(:, :)
      real(real32), allocatable, target :: nearest_lon(:), nearest_lat(:), ones(:)
      type(ESMF_CoordSys_Flag) :: coord_sys
      type(ESMF_Field) :: tile_field, grid_field
      type(ESMF_VM) :: vm

      pet_mismatch_counts = 0
      call ESMF_LocStreamGetBounds(geos_esmf_locstream, localDE=0, exclusiveCount=local_count, _RC)

      ! Checks:
      ! 1: GEOS tile is too far from the centre of its nearest LIS cell (stored route)
      ! 2: LIS cell is shared by several GEOS tiles (transpose route)
      ! 3: active LIS cell has no GEOS tile (transpose route)
      ! 4: inactive LIS cell is used by a GEOS tile (transpose route)

      ! 1: distance from each GEOS tile to the centre of its nearest LIS cell
      ! LIS coordinates are flat, columns fastest, halos included
      grid_lon = reshape(LIS_domain(NEST)%lon, [LIS_rc%lnc(NEST), LIS_rc%lnr(NEST)])
      grid_lat = reshape(LIS_domain(NEST)%lat, [LIS_rc%lnc(NEST), LIS_rc%lnr(NEST)])
      ! Each GEOS tile receives the centre of its mapped LIS cell
      allocate(nearest_lon(local_count), nearest_lat(local_count), _STAT)
      call lis_to_geos(route, lis_grid, grid_lon, geos_esmf_locstream, nearest_lon, _RC)
      call lis_to_geos(route, lis_grid, grid_lat, geos_esmf_locstream, nearest_lat, _RC)
      if (local_count > 0) then ! empty PETs have no coordinate keys to read
         ! Production LocStreams are in radians, the ctest uses degrees; LIS centres are degrees
         call ESMF_LocStreamGet(geos_esmf_locstream, coordSys=coord_sys, _RC)
         to_degrees = 1.0_ESMF_KIND_R8
         if (coord_sys == ESMF_COORDSYS_SPH_RAD) to_degrees = 180.0_ESMF_KIND_R8 / acos(-1.0_ESMF_KIND_R8)
         call ESMF_LocStreamGetKey(geos_esmf_locstream, keyName='ESMF:Lon', farray=tile_lon, _RC)
         call ESMF_LocStreamGetKey(geos_esmf_locstream, keyName='ESMF:Lat', farray=tile_lat, _RC)
         ! Half the smaller cell spacing: a correctly matched GEOS tile lies inside its cell
         tolerance = 0.5_ESMF_KIND_R8 * min(LIS_domain(NEST)%dx, LIS_domain(NEST)%dy)
         ! Wrap the longitude difference to [-180, 180) for tiles across the dateline
         pet_mismatch_counts(1) = count( &
              abs(modulo(tile_lon * to_degrees - nearest_lon + 180.0_ESMF_KIND_R8, 360.0_ESMF_KIND_R8) &
              - 180.0_ESMF_KIND_R8) > tolerance .or. &
              abs(tile_lat * to_degrees - nearest_lat) > tolerance)
      end if

      ! Count the GEOS tiles mapped to each LIS cell by applying the transpose route to ones
      ! The transpose sums each GEOS tile's value into its cell, including tiles on other PETs
      allocate(ones(local_count), source=1.0_real32, _STAT)
      allocate(tile_count(LIS_rc%lnc(NEST), LIS_rc%lnr(NEST)), source=0.0_real32, _STAT)
      tile_field = wrap_geos_tile_values(geos_esmf_locstream, ones, _RC)
      grid_field = wrap_lis_grid_values(lis_grid, tile_count, _RC)
      call ESMF_FieldRegrid(tile_field, grid_field, transpose_route, _RC)
      ! tile_count now holds the result; the Fields only referenced it
      call ESMF_FieldDestroy(tile_field, _RC)
      call ESMF_FieldDestroy(grid_field, _RC)

      ! Test owned cells only; halo copies belong to other PETs
      pet = LIS_localPet + 1 ! zero-based PET ID to one-based decomposition-array index
      ! Halo widths on the west and south locate the owned rectangle in the halo-inclusive buffer
      offset = [ &
           LIS_ews_ind(NEST, pet) - LIS_ews_halo_ind(NEST, pet), &
           LIS_nss_ind(NEST, pet) - LIS_nss_halo_ind(NEST, pet)]
      do row = offset(2) + 1, offset(2) + LIS_rc%lnr_red(NEST)
         do col = offset(1) + 1, offset(1) + LIS_rc%lnc_red(NEST)
            ! 2: LIS cell shared by several GEOS tiles (counts are sums of ones, so exact)
            if (tile_count(col, row) > 1.0) pet_mismatch_counts(2) = pet_mismatch_counts(2) + 1
            ! gindex > 0 marks cells LIS computes on (create_tilespace in LIS_domainMod)
            if (LIS_domain(NEST)%gindex(col, row) > 0) then
               ! 3: active LIS cell with no GEOS tile
               if (tile_count(col, row) == 0.0) pet_mismatch_counts(3) = pet_mismatch_counts(3) + 1
            else
               ! 4: inactive LIS cell used by a GEOS tile (gets 0.0 from LIS_tile2grid)
               if (tile_count(col, row) > 0.0) pet_mismatch_counts(4) = pet_mismatch_counts(4) + 1
            end if
         end do
      end do

      ! Sum the counts over PETs; every PET receives the totals
      call ESMF_VMGetCurrent(vm, _RC)
      call ESMF_VMAllReduce(vm, pet_mismatch_counts, mismatch_counts, 4, ESMF_REDUCE_SUM, _RC)

      _RETURN(_SUCCESS)
   end subroutine check_lis_to_geos_route

   ! Placeholder: GEOS-tile-to-LIS-grid transfer is not implemented yet
   subroutine geos_to_lis( &
        geos_esmf_locstream, geos_tile_values, &
        lis_grid, lis_grid_values, rc)
      type(ESMF_LocStream), intent(in) :: geos_esmf_locstream
      real(real32), intent(in) :: geos_tile_values(:)
      type(ESMF_Grid), intent(in) :: lis_grid
      real(real32), intent(out) :: lis_grid_values(:, :)
      integer, intent(out) :: rc

      _RETURN(_FAILURE)
   end subroutine geos_to_lis

   ! Call collectively in the component VM
   subroutine lis_to_geos(route, &
        lis_grid, lis_grid_values, &
        geos_esmf_locstream, geos_tile_values, rc)
      type(ESMF_RouteHandle), intent(inout) :: route
      type(ESMF_Grid), intent(in) :: lis_grid
      real(real32), target, intent(in) :: lis_grid_values(:, :)
      type(ESMF_LocStream), intent(in) :: geos_esmf_locstream
      real(real32), target, intent(inout) :: geos_tile_values(:)
      integer, intent(out) :: rc

      integer :: status
      type(ESMF_Field) :: src_field, dst_field

      ! TODO: Data is wrapped in Fields every transfer
      ! Consider retaining Fields with valid backing storage
      src_field = wrap_lis_grid_values(lis_grid, lis_grid_values, _RC)
      dst_field = wrap_geos_tile_values(geos_esmf_locstream, geos_tile_values, _RC)

      ! Actual regridding from LIS grid to GEOS tile
      call ESMF_FieldRegrid(src_field, dst_field, route, _RC)

      ! Clean up
      call ESMF_FieldDestroy(src_field, _RC)
      call ESMF_FieldDestroy(dst_field, _RC)

      _RETURN(_SUCCESS)
   end subroutine lis_to_geos

   function wrap_lis_grid_values(lis_grid, grid_values, rc) result(field)
      type(ESMF_Grid), intent(in) :: lis_grid
      real(real32), target, intent(in) :: grid_values(:, :)
      integer, intent(out) :: rc
      type(ESMF_Field) :: field

      integer :: status, pet
      integer :: lower_width(2), upper_width(2)
      integer :: expected_shape(2)

      expected_shape = [LIS_rc%lnc(NEST), LIS_rc%lnr(NEST)]
      _ASSERT(all(shape(grid_values) == expected_shape), "LIS grid buffer size mismatch")
      _ASSERT(is_contiguous(grid_values), "LIS grid buffer must be contiguous")

      pet = LIS_localPet + 1 ! zero-based PET ID to one-based decomposition-array index

      ! Halo cells around the owned rectangle: lower [west, south], upper [east, north]
      lower_width = [ &
           LIS_ews_ind(NEST, pet) - LIS_ews_halo_ind(NEST, pet), &
           LIS_nss_ind(NEST, pet) - LIS_nss_halo_ind(NEST, pet)]
      upper_width = [ &
           LIS_ewe_halo_ind(NEST, pet) - LIS_ewe_ind(NEST, pet), &
           LIS_nse_halo_ind(NEST, pet) - LIS_nse_ind(NEST, pet)]

      ! Wrap the LIS grid values in an ESMF field
      field = ESMF_FieldCreate(lis_grid, grid_values, ESMF_INDEX_DELOCAL, &
           datacopyflag=ESMF_DATACOPY_REFERENCE, staggerloc=ESMF_STAGGERLOC_CENTER, &
           totalLWidth=lower_width, totalUWidth=upper_width, _RC)

      _RETURN(_SUCCESS)
   end function wrap_lis_grid_values

   function wrap_geos_tile_values(geos_esmf_locstream, tile_values, rc) result(field)
      type(ESMF_LocStream), intent(in) :: geos_esmf_locstream
      real(real32), target, intent(in) :: tile_values(:)
      integer, intent(out) :: rc
      type(ESMF_Field) :: field

      integer :: status, local_count

      call ESMF_LocStreamGetBounds(geos_esmf_locstream, localDE=0, exclusiveCount=local_count, _RC)
      _ASSERT(size(tile_values) == local_count, "GEOS tile buffer size mismatch")
      _ASSERT(is_contiguous(tile_values), "GEOS tile buffer must be contiguous")

      field = ESMF_FieldCreate(geos_esmf_locstream, tile_values, ESMF_INDEX_DELOCAL, &
           datacopyflag=ESMF_DATACOPY_REFERENCE, _RC)

      _RETURN(_SUCCESS)
   end function wrap_geos_tile_values

end module GeosLisTransfer
