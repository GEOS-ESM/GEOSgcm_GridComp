#include "MAPL_ErrLog.h"

module GeosLisTransfer

   use iso_fortran_env, only: real32
   use ESMF
   use MAPL_ErrorHandlingMod, only: MAPL_Return, MAPL_Assert, MAPL_Verify
   use MAPL_LocStreamMod, only: MAPL_LocStream, MAPL_LocStreamGet
   use LIS_coreMod, only: LIS_rc, LIS_domain, LIS_npes, LIS_localPet
   use LIS_coreMod, only: LIS_ews_ind, LIS_ewe_ind, LIS_nss_ind, LIS_nse_ind
   use LIS_coreMod, only: LIS_ews_halo_ind, LIS_nss_halo_ind

   implicit none
   private

   public :: GeosTileField, LisGridField
   public :: transfer_geos_tile_to_lis_grid, transfer_lis_grid_to_geos_tile
   public :: create_lis_grid
   public :: convert_mapl_locstream_to_esmf

   ! LIS_GridComp runs a single LIS nest
   integer, parameter :: NEST = 1

   type :: GeosTileField
      type(MAPL_LocStream) :: locstream
      character(len=:), allocatable :: name
      real(real32), pointer :: values(:) => null()
   end type GeosTileField

   type :: LisGridField
      character(len=:), allocatable :: name
      real(real32), pointer :: values(:, :) => null()
   end type LisGridField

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

   ! Placeholder: GEOS-tile-to-LIS-grid transfer is not implemented yet
   subroutine transfer_geos_tile_to_lis_grid(geos_tile_field, lis_grid_field, communicator, rc)
      type(GeosTileField), intent(in) :: geos_tile_field
      type(LisGridField), intent(inout) :: lis_grid_field
      integer, intent(in) :: communicator
      integer, intent(out) :: rc

      _RETURN(_FAILURE)
   end subroutine transfer_geos_tile_to_lis_grid

   ! Placeholder: LIS-grid-to-GEOS-tile transfer is not implemented yet
   subroutine transfer_lis_grid_to_geos_tile(lis_grid_field, geos_tile_field, communicator, rc)
      type(LisGridField), intent(in) :: lis_grid_field
      type(GeosTileField), intent(inout) :: geos_tile_field
      integer, intent(in) :: communicator
      integer, intent(out) :: rc

      _RETURN(_FAILURE)
   end subroutine transfer_lis_grid_to_geos_tile

end module GeosLisTransfer