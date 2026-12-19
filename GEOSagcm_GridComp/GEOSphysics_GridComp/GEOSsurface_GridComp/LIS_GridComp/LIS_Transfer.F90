#include "MAPL_ErrLog.h"

module LIS_Transfer

   use iso_fortran_env, only: real32
   use ESMF, ESMF_LocStream_type => ESMF_LocStream
   use MAPL_ErrorHandlingMod, only: MAPL_Return, MAPL_Assert, MAPL_Verify
   use MAPL_LocStreamMod, only: MAPL_LocStream_type => MAPL_LocStream, MAPL_LocStreamGet
   use LIS_coreMod, only: LIS_rc, LIS_domain, LIS_npes, LIS_localPet, &
        LIS_ews_ind, LIS_ewe_ind, LIS_nss_ind, LIS_nse_ind, LIS_ews_halo_ind, LIS_nss_halo_ind

   implicit none
   private
   public :: SurfaceTileField, LISGridField, redistribute_surface_to_lis, redistribute_lis_to_surface
   public :: create_lis_grid
   public :: convert_mapl_to_esmf_locstream

   ! LIS_GridComp runs a single LIS nest
   integer, parameter :: NEST = 1

   ! Field values are borrowed; their targets must remain valid throughout
   type :: SurfaceTileField
      type(MAPL_LocStream_type) :: locstream
      character(len=:), allocatable :: name
      real(real32), pointer :: values(:) => null()
   end type SurfaceTileField

   type :: LISGridField
      character(len=:), allocatable :: name
      real(real32), pointer :: values(:, :) => null()
   end type LISGridField

contains

   ! Copy MAPL lon and lat into an ESMF LocStream, preserving local order and rank ownership
   ! Input coordinates must be radians, MAPL_LocStreamGet does not report their units
   ! Call collectively in the component VM, including PETs with no local tiles
   ! Caller owns the returned LocStream and must destroy it
   function convert_mapl_to_esmf_locstream(mapl_locstream, rc) result(esmf_locstream)
      type(MAPL_LocStream_type), intent(in) :: mapl_locstream
      integer, intent(out) :: rc
      type(ESMF_LocStream_type) :: esmf_locstream ! result

      integer :: status, local_count
      real, pointer :: mapl_lon(:), mapl_lat(:)
      real(ESMF_KIND_R8), pointer :: esmf_lon(:), esmf_lat(:)

      call MAPL_LocStreamGet(mapl_locstream, NT_LOCAL=local_count, _RC)

      ! Keep each PET's point count, ESMF assigns its own global indices, not MAPL tile IDs
      esmf_locstream = ESMF_LocStreamCreate(localCount=local_count, coordSys=ESMF_COORDSYS_SPH_RAD, _RC)

      ! ESMF owns the R8 coordinate keys; this copies geometry, not field values
      call ESMF_LocStreamAddKey(esmf_locstream, &
           keyName='ESMF:Lon', &
           keyTypeKind=ESMF_TYPEKIND_R8, &
           keyUnits='Radians', _RC)
      call ESMF_LocStreamAddKey(esmf_locstream, &
           keyName='ESMF:Lat', &
           keyTypeKind=ESMF_TYPEKIND_R8, &
           keyUnits='Radians', _RC)

      ! Copy local coordinates from MAPL to ESMF
      if (local_count > 0) then ! empty PETs have no coords to copy
         call MAPL_LocStreamGet(mapl_locstream, TILELONS=mapl_lon, TILELATS=mapl_lat, _RC)
         call ESMF_LocStreamGetKey(esmf_locstream, keyName='ESMF:Lon', farray=esmf_lon, _RC)
         call ESMF_LocStreamGetKey(esmf_locstream, keyName='ESMF:Lat', farray=esmf_lat, _RC)

         ! Convert precision only; SPH_RAD labels the values without converting angular units
         esmf_lon = real(mapl_lon, ESMF_KIND_R8)
         esmf_lat = real(mapl_lat, ESMF_KIND_R8)

         ! GNU MAPL returns coordinate copies; other compilers return borrowed aliases
#ifdef __GFORTRAN__
         deallocate(mapl_lon, mapl_lat)
#endif
      end if

      _RETURN(_SUCCESS)
   end function convert_mapl_to_esmf_locstream

   ! Construct a 2D grid of owned LIS cells, excluding halos
   ! Call collectively on the LIS PETs after LIS domain initialization
   ! Caller must retrieve the DistGrid before destroying the Grid, then destroy the DistGrid
   subroutine create_lis_grid(grid, rc)
      type(ESMF_Grid), intent(out) :: grid
      integer, intent(out) :: rc

      type(ESMF_DistGrid) :: distgrid
      integer :: blocks(2, 2, LIS_npes) ! (column/row, lower/upper bound, PET + 1)
      integer :: status, pet, col, row, local_col, local_row, coordinate_index
      integer :: lower(2), upper(2), offset(2)
      real(ESMF_KIND_R8), pointer :: longitude(:, :), latitude(:, :)
      character(len=:), allocatable :: errmsg

      ! Use LIS's existing decomposition - one owned rectangle per PET, in global cell indices
      do pet = 1, LIS_npes
         blocks(:, 1, pet) = [LIS_ews_ind(NEST, pet), LIS_nss_ind(NEST, pet)]
         blocks(:, 2, pet) = [LIS_ewe_ind(NEST, pet), LIS_nse_ind(NEST, pet)]
      end do

      ! Describe the distribution separately from the geographic coordinates
      distgrid = ESMF_DistGridCreate( &
           minIndex=[1, 1], &
           maxIndex=[LIS_rc%gnc(NEST), LIS_rc%gnr(NEST)], &
           deBlockList=blocks, _RC)

      ! SPH_DEG labels the coordinates as degrees, it does not convert their values
      grid = ESMF_GridCreate(distgrid=distgrid, &
           name='LIS_owned_grid', &
           coordSys=ESMF_COORDSYS_SPH_DEG, &
           coordTypeKind=ESMF_TYPEKIND_R8, &
           indexflag=ESMF_INDEX_DELOCAL, &
           gridEdgeLWidth=[0, 0], &
           gridEdgeUWidth=[0, 0], _RC)

      ! Allocate cell-center coordinates and get pointers to the Grid's storage
      ! Coordinate dimension 1 is longitude, dimension 2 is latitude
      call ESMF_GridAddCoord(grid, staggerLoc=ESMF_STAGGERLOC_CENTER, _RC)
      call ESMF_GridGetCoord(grid, &
           coordDim=1, &
           staggerLoc=ESMF_STAGGERLOC_CENTER, &
           computationalLBound=lower, computationalUBound=upper, &
           farrayPtr=longitude, _RC)
      call ESMF_GridGetCoord(grid, &
           coordDim=2, &
           staggerLoc=ESMF_STAGGERLOC_CENTER, &
           computationalLBound=lower, computationalUBound=upper, &
           farrayPtr=latitude, _RC)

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
            longitude(col, row) = real(LIS_domain(NEST)%lon(coordinate_index), ESMF_KIND_R8)
            latitude(col, row) = real(LIS_domain(NEST)%lat(coordinate_index), ESMF_KIND_R8)
         end do
      end do

      _RETURN(_SUCCESS)
   end subroutine create_lis_grid

   ! Placeholder: surface-to-LIS transfer is not implemented and leaves destination values unchanged.
   subroutine redistribute_surface_to_lis(source, destination, communicator, rc)
      type(SurfaceTileField), intent(in) :: source
      type(LISGridField), intent(inout) :: destination
      integer, intent(in) :: communicator
      integer, intent(out) :: rc

      _RETURN(_FAILURE)
   end subroutine redistribute_surface_to_lis

   ! Placeholder: LIS-to-surface transfer is not implemented and leaves destination values unchanged.
   subroutine redistribute_lis_to_surface(source, destination, communicator, rc)
      type(LISGridField), intent(in) :: source
      type(SurfaceTileField), intent(inout) :: destination
      integer, intent(in) :: communicator
      integer, intent(out) :: rc

      _RETURN(_FAILURE)
   end subroutine redistribute_lis_to_surface

end module LIS_Transfer