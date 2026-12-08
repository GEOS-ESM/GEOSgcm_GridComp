module mkiau_taper
! Horizontal taper of IAU/replay increments by grid-cell size.
!
! The weight is 0 for cells no larger than dxmin, 1 for cells no smaller than
! dxmax, and rises smoothly between them (a cosine ramp, flat at both ends).
! On a stretched grid this leaves the high-resolution region free and replays
! the coarse outer grid, which then acts as a lateral boundary condition.

  implicit none
  private
  public :: taper_weight

contains

  elemental real function taper_weight(dx, dxmin, dxmax) result(w)
    real, intent(in) :: dx       ! cell size
    real, intent(in) :: dxmin    ! no replay at or below this size
    real, intent(in) :: dxmax    ! full replay at or above this size (> dxmin)
    real, parameter  :: PI = 3.14159265358979323846

    if( dx <= dxmin ) then
       w = 0.0
    else if( dx >= dxmax ) then
       w = 1.0
    else
       w = 0.5*( 1.0 - cos( PI*(dx-dxmin)/(dxmax-dxmin) ) )
    endif
  end function taper_weight

end module mkiau_taper
