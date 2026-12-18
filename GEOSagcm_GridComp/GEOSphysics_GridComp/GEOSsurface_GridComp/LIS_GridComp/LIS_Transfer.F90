#include "MAPL_ErrLog.h"

module LIS_Transfer

   use iso_fortran_env, only: real32
   use MAPL_ErrorHandlingMod, only: MAPL_Return, MAPL_Assert
   use MAPL_LocStreamMod, only: MAPL_LocStream
   use MAPL_MathConstantsMod, only: MAPL_PI
   use LIS_coreMod, only: LIS_rc, LIS_domain
   use map_utils, only: proj_info, PROJ_LATLON, map_set, latlon_to_ij

   implicit none
   private
   public :: SurfaceField, LISField, redistribute_surface_to_lis, redistribute_lis_to_surface

   ! LIS_GridComp runs a single LIS nest
   integer, parameter :: NEST = 1

   ! Field values are borrowed; their targets must remain valid throughout
   type :: SurfaceField
      type(MAPL_LocStream) :: locstream
      character(len=:), allocatable :: name
      real(real32), pointer :: values(:) => null()
   end type SurfaceField

   type :: LISField
      character(len=:), allocatable :: name
      real(real32), pointer :: values(:, :) => null()
   end type LISField

contains

   ! Map Surface LocStream coordinates to global LIS cell IDs
   ! Equidistant latitude/longitude LIS grids only (requires LIS domain initialization)
   subroutine surface_locstream_coords_to_lis_cells(lon, lat, tolerance, cell_ids, rc)
      real, intent(in) :: lon(:), lat(:)  ! surface locstream coords, in radians
      real, intent(in) :: tolerance       ! lon/lat matching tolerance in degrees
      integer, intent(out) :: cell_ids(:) ! global LIS cell indices
      integer, intent(out) :: rc

      type(proj_info) :: lis_global_grid ! LIS map_utils type holding map-projection parameters
      real :: lon_deg, lat_deg, grid_col, grid_row, lon_error, lat_error
      integer :: point, col, row, cell_id, global_cols, global_rows

      _ASSERT(LIS_rc%gridDesc(NEST, 1) == PROJ_LATLON, 'LIS transfer supports only lat/lon grids')
      _ASSERT(tolerance > 0.0, 'Coordinate matching tolerance must be positive')
      _ASSERT(size(lon) == size(lat), 'Surface coordinate sizes differ')
      _ASSERT(size(cell_ids) == size(lon), 'Cell ID and Surface coordinate sizes differ')

      ! Build whole LIS grid description (LIS_domain%lisproj covers only this rank's piece)
      global_cols = LIS_rc%gnc(NEST) ! east-west cell count of the full grid
      global_rows = LIS_rc%gnr(NEST) ! north-south cell count of the full grid
      call map_set( &
           PROJ_LATLON, & ! code equidistant lat/lon grid
           LIS_domain(NEST)%stlat, LIS_domain(NEST)%stlon, & ! southwest corner
           0.0, & ! dx in meters, unused for lat/lon
           LIS_domain(NEST)%dx, LIS_domain(NEST)%dy, & ! lon/lat spacing in degrees (stdlon, truelat1)
           0.0, & ! truelat2, unused for lat/lon
           global_cols, global_rows, &
           lis_global_grid) ! output (LIS grid description for the full domain)

      do point = 1, size(lon)
         ! Convert to degrees. Normalize longitude to [0, 360)
         lon_deg = modulo(lon(point) * (180.0 / MAPL_PI), 360.0)
         lat_deg = lat(point) * (180.0 / MAPL_PI)

         ! Locate the point on the LIS grid as fractional column and row indices
         call latlon_to_ij(lis_global_grid, lat_deg, lon_deg, grid_col, grid_row)
         col = nint(grid_col)
         row = nint(grid_row)
         ! Wrap the column index around the globe for cyclic longitude grids
         if (lis_global_grid%cyclic) col = modulo(col - 1, global_cols) + 1
         _ASSERT(col >= 1 .and. col <= global_cols, 'Surface longitude outside LIS grid')
         _ASSERT(row >= 1 .and. row <= global_rows, 'Surface latitude outside LIS grid')

         ! Flatten the global (col, row) index, with columns varying fastest.
         cell_id = col + (row - 1) * global_cols

         ! Require matching coordinates, not just proximity
         ! Compute the longitude error, accounting for wrap-around at 360 degrees.
         ! Check latitude agreement in degrees (latitude does not wrap)
         lon_error = abs(modulo(lon_deg - LIS_domain(NEST)%glon(cell_id) + 180.0, 360.0) - 180.0)
         _ASSERT(lon_error <= tolerance, 'Surface longitude does not match LIS cell')
         lat_error = abs(lat_deg - LIS_domain(NEST)%glat(cell_id))
         _ASSERT(lat_error <= tolerance, 'Surface latitude does not match LIS cell')
         ! A later failure leaves partial output; use IDs only when rc == 0.

         cell_ids(point) = cell_id
      end do

      _RETURN(_SUCCESS)
   end subroutine surface_locstream_coords_to_lis_cells

   ! Placeholder: surface-to-LIS transfer is not implemented and leaves destination values unchanged.
   subroutine redistribute_surface_to_lis(source, destination, communicator, rc)
      type(SurfaceField), intent(in) :: source
      type(LISField), intent(inout) :: destination
      integer, intent(in) :: communicator
      integer, intent(out) :: rc

      _RETURN(_FAILURE)
   end subroutine redistribute_surface_to_lis

   ! Placeholder: LIS-to-surface transfer is not implemented and leaves destination values unchanged.
   subroutine redistribute_lis_to_surface(source, destination, communicator, rc)
      type(LISField), intent(in) :: source
      type(SurfaceField), intent(inout) :: destination
      integer, intent(in) :: communicator
      integer, intent(out) :: rc

      _RETURN(_FAILURE)
   end subroutine redistribute_lis_to_surface

end module LIS_Transfer