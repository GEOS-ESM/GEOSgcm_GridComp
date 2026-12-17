#include "MAPL_ErrLog.h"

module LIS_Transfer

   use iso_fortran_env, only: real32
   use MAPL_ErrorHandlingMod, only: MAPL_Return
   use MAPL_LocStreamMod, only: MAPL_LocStream

   implicit none
   private

   ! Field values are borrowed; their targets must remain valid throughout
   type :: SurfaceField
      type(MAPL_LocStream) :: stream
      character(len=:), allocatable :: name
      real(real32), pointer :: values(:) => null()
   end type SurfaceField

   type :: LISField
      integer :: nest
      character(len=:), allocatable :: name
      real(real32), pointer :: values(:, :) => null()
   end type LISField

contains

   ! Placeholder: surface-to-LIS transfer is not implemented and leaves destination values unchanged.
   subroutine surface_to_lis(source, destination, communicator, rc)
      type(SurfaceField), intent(in) :: source
      type(LISField), intent(inout) :: destination
      integer, intent(in) :: communicator
      integer, intent(out) :: rc

      _RETURN(_FAILURE)
   end subroutine surface_to_lis

   ! Placeholder: LIS-to-surface transfer is not implemented and leaves destination values unchanged.
   subroutine lis_to_surface(source, destination, communicator, rc)
      type(LISField), intent(in) :: source
      type(SurfaceField), intent(inout) :: destination
      integer, intent(in) :: communicator
      integer, intent(out) :: rc

      _RETURN(_FAILURE)
   end subroutine lis_to_surface

end module LIS_Transfer