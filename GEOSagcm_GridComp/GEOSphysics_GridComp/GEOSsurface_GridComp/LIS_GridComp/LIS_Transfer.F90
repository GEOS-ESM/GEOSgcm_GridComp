module LIS_Transfer

   use iso_fortran_env, only: real32

   implicit none
   private

   public :: SurfaceTileGeometry, LISGridGeometry, LISTransferState
   public :: SetupTransfer, SurfaceToLIS, LISToSurface, CleanupTransfer
   public :: LIS_TRANSFER_NOT_IMPLEMENTED, LIS_MAPPING_UNSPECIFIED

   integer, parameter :: LIS_TRANSFER_NOT_IMPLEMENTED = 1
   integer, parameter :: LIS_MAPPING_UNSPECIFIED = 0

   type :: SurfaceTileGeometry
      integer, allocatable :: global_tile_id(:)
      integer, allocatable :: original_owner(:)
      integer, allocatable :: original_local_index(:)
      real(real32), allocatable :: longitude_degrees(:)
      real(real32), allocatable :: latitude_degrees(:)
      real(real32), allocatable :: area_m2(:)
      logical, allocatable :: land_mask(:)
   end type SurfaceTileGeometry

   type :: LISGridGeometry
      integer :: owner = -1
      integer :: global_column_bounds(2) = [1, 0]
      integer :: global_row_bounds(2) = [1, 0]
      integer :: owned_column_bounds(2) = [1, 0]
      integer :: owned_row_bounds(2) = [1, 0]
      integer :: buffer_column_bounds(2) = [1, 0]
      integer :: buffer_row_bounds(2) = [1, 0]
      real(real32), allocatable :: longitude_degrees(:)
      real(real32), allocatable :: latitude_degrees(:)
      logical, allocatable :: land_mask(:, :)
   end type LISGridGeometry

   type :: LISTransferState
      private
      type(SurfaceTileGeometry) :: surface_geometry
      type(LISGridGeometry) :: lis_geometry
      integer :: mapping_policy = LIS_MAPPING_UNSPECIFIED
   end type LISTransferState

contains

   subroutine SetupTransfer(surface_geometry, lis_geometry, transfer_state, rc)
      type(SurfaceTileGeometry), intent(in) :: surface_geometry
      type(LISGridGeometry), intent(in) :: lis_geometry
      type(LISTransferState), intent(inout) :: transfer_state
      integer, intent(out) :: rc

      rc = LIS_TRANSFER_NOT_IMPLEMENTED
   end subroutine SetupTransfer

   subroutine SurfaceToLIS(transfer_state, source_name, source_tiles, destination_name, destination_buffer, rc)
      type(LISTransferState), intent(inout) :: transfer_state
      character(len=*), intent(in) :: source_name
      real(real32), intent(in) :: source_tiles(:)
      character(len=*), intent(in) :: destination_name
      real(real32), intent(inout) :: destination_buffer(:, :)
      integer, intent(out) :: rc

      rc = LIS_TRANSFER_NOT_IMPLEMENTED
   end subroutine SurfaceToLIS

   subroutine LISToSurface(transfer_state, source_name, source_buffer, destination_name, destination_tiles, rc)
      type(LISTransferState), intent(inout) :: transfer_state
      character(len=*), intent(in) :: source_name
      real(real32), intent(in) :: source_buffer(:, :)
      character(len=*), intent(in) :: destination_name
      real(real32), intent(inout) :: destination_tiles(:)
      integer, intent(out) :: rc

      rc = LIS_TRANSFER_NOT_IMPLEMENTED
   end subroutine LISToSurface

   subroutine CleanupTransfer(transfer_state, rc)
      type(LISTransferState), intent(inout) :: transfer_state
      integer, intent(out) :: rc

      rc = LIS_TRANSFER_NOT_IMPLEMENTED
   end subroutine CleanupTransfer

end module LIS_Transfer