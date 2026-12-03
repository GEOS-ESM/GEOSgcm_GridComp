! DRAFT -- not compiled (CMakeLists.txt builds LIS_GridComp.F90 only).
!
! Target design for LIS_GridComp: a thin MAPL wrapper whose entry points only
! call LISF's GEOS coupling run mode (@LISF/lis/runmodes/geos_cpl_mode). All
! LIS work (init sequence, grid/tile mapping, export computation, restarts)
! stays in LISF. See ARCHITECTURE.md, section 8, "Target design: thin
! LIS_GridComp".
!
! It cannot work against LISF 27a6f95c; the comments marked BLOCKED name the
! LISF gaps it depends on (recorded in ARCHITECTURE.md, same section).

#include "MAPL_Generic.h"

module LIS_GridComp

   use ESMF
   use MAPL
   use iso_fortran_env, only: real32
   use LIS_coreMod, only: LIS_rc, LIS_finalize
   use LISGEOSGridCompMod, only: LISGEOS_import
   use LISGEOS_ExportAPIMod, only: LISGEOS_GetExportVar
   ! BLOCKED: LISGEOS_CouplingMod does not exist. At LISF 27a6f95c these three
   ! are external subroutines, each in its own file; NASA-LIS/LISF#1882 (item 15) asks for
   ! them as module procedures (the module name here is the issue's example).
   use LISGEOS_CouplingMod, only: lisgeosinit_coupled, lisgeosrun_coupled, lisgeosfinalize_coupled

   implicit none
   private

   public :: SetServices

   ! LISF nest index. GEOS coupling uses one nest.
   integer, parameter :: NEST = 1

   ! Exports filled through LISGEOS_GetExportVar (names as in LIS_StateSpecs.rc).
   ! SWD is left out: LISGEOS_export has no SWD member.
   character(len=16), parameter :: EXPORT_NAMES(*) = [character(len=16) :: &
        'QS', 'QSB', 'TOTALRUNOFF', 'AVGSURFT', 'AVGSURFQ', 'SNOW', 'TAIR_T2M', &
        'QH', 'Z0', 'CH_F', 'CM_F', 'EVAP', 'ZPD', 'EMISS', &
        'ALBEDOVISDIR', 'ALBEDOVISDIF', 'ALBEDONIRDIR', 'ALBEDONIRDIF', &
        'USTARVEG', 'USTARBARE', 'USTAR', 'TAUX', 'TAUY', 'LAI', 'SAI', 'VAI', &
        'GREENNESS', 'LANDCOVER', 'QLE', 'CANOPINT', 'NEE', 'STC1', 'SMC1', &
        'ROOTMOIST', 'SNOWH', 'SNOCVR', 'RHOS']

contains

   subroutine SetServices(gc, rc)
      type(ESMF_GridComp), intent(inout) :: gc
      integer, optional, intent(out) :: rc

      integer :: status

      call MAPL_GridCompSetEntryPoint(gc, ESMF_METHOD_INITIALIZE, Initialize, _RC)
      call MAPL_GridCompSetEntryPoint(gc, ESMF_METHOD_RUN, Run, _RC)
      call MAPL_GridCompSetEntryPoint(gc, ESMF_METHOD_FINALIZE, Finalize, _RC)
      ! No ESMF_METHOD_WRITERESTART: LIS writes its restarts on its own alarm
      ! (BLOCKED: alignment with GEOS checkpoints is an open question).

#include "LIS_Import___.h"
#include "LIS_Export___.h"

      call MAPL_GenericSetServices(gc, _RC)

      _RETURN(_SUCCESS)
   end subroutine SetServices

   subroutine Initialize(gc, import, export, clock, rc)
      type(ESMF_GridComp), intent(inout) :: gc
      type(ESMF_State), intent(inout) :: import
      type(ESMF_State), intent(inout) :: export
      type(ESMF_Clock), intent(inout) :: clock
      integer, optional, intent(out) :: rc

      integer :: status
      integer :: comm, nx, ny
      type(MAPL_MetaComp), pointer :: MAPL
      type(ESMF_VM) :: vm
      character(len=ESMF_MAXSTR) :: lis_config_file

      call MAPL_GenericInitialize(gc, import, export, clock, _RC)
      call MAPL_GetObjectFromGC(gc, MAPL, _RC)

      call MAPL_GetResource(MAPL, lis_config_file, Label="LISF_CONFIG_FILE:", default="lis.config", _RC)
      ! Processor layout. Unverified: that NX:/NY: are visible to this component.
      call MAPL_GetResource(MAPL, nx, Label="NX:", _RC)
      call MAPL_GetResource(MAPL, ny, Label="NY:", _RC)
      call ESMF_VMGetCurrent(vm, _RC)
      call ESMF_VMGet(vm, mpiCommunicator=comm, _RC)

      ! lisgeosinit_coupled has no config file argument; it reads this field.
      LIS_rc%lis_config_file = trim(lis_config_file)

      ! BLOCKED: calls LIS_config_init(nx=, ny=, comm=), which calls
      ! ESMF_Initialize; it cannot take GEOS's VM. LIS also decomposes its own
      ! domain, which must match this component's local grid (see get_import).
      call lisgeosinit_coupled(nx, ny, comm)

      _RETURN(_SUCCESS)
   end subroutine Initialize

   subroutine Run(gc, import, export, clock, rc)
      type(ESMF_GridComp), intent(inout) :: gc
      type(ESMF_State), intent(inout) :: import
      type(ESMF_State), intent(inout) :: export
      type(ESMF_Clock), intent(inout) :: clock
      integer, optional, intent(out) :: rc

      integer :: status
      integer :: i, lis_status
      type(ESMF_Time) :: current_time
      type(ESMF_TimeInterval) :: time_step
      real(kind=ESMF_KIND_R8) :: dt
      real(kind=real32), pointer :: ptr(:, :)

      ! Time of this step, read by lisgeosrun_coupled
      call ESMF_ClockGet(clock, currTime=current_time, timeStep=time_step, _RC)
      call ESMF_TimeGet(current_time, &
           yy=LISGEOS_import(NEST)%yr, mm=LISGEOS_import(NEST)%mo, dd=LISGEOS_import(NEST)%da, &
           h=LISGEOS_import(NEST)%hr, m=LISGEOS_import(NEST)%mn, s=LISGEOS_import(NEST)%ss, _RC)
      call ESMF_TimeIntervalGet(time_step, s_r8=dt, _RC)

      ! Imports. BLOCKED: units of LISGEOS_import%data_* are not documented in LISF.
      call get_import(import, 'TAIR', LISGEOS_import(NEST)%data_tair, _RC)
      call get_import(import, 'QAIR', LISGEOS_import(NEST)%data_qair, _RC)
      call get_import(import, 'SWD', LISGEOS_import(NEST)%data_swd, _RC)
      call get_import(import, 'LWD', LISGEOS_import(NEST)%data_lwd, _RC)
      call get_import(import, 'U', LISGEOS_import(NEST)%data_u, _RC)
      call get_import(import, 'V', LISGEOS_import(NEST)%data_v, _RC)
      call get_import(import, 'PSURF', LISGEOS_import(NEST)%data_psurf, _RC)
      call get_import(import, 'PRCP', LISGEOS_import(NEST)%data_prcp, _RC)
      ! data_prcp is an amount per step (kg m-2; LIS team), PRCP a rate
      ! (kg m-2 s-1). lisgeosrun_coupled divides by LIS_rc%nts(n), so this is
      ! right only if the GEOS heartbeat equals the NoahMP 5.0 time step.
      LISGEOS_import(NEST)%data_prcp = LISGEOS_import(NEST)%data_prcp * real(dt)
      ! SNOWF_F and the phase-split precipitation imports are not passed:
      ! the run mode has no members for them.

      ! BLOCKED: noahmp50_f2t is not registered for "GEOS coupling"; the run
      ! mode still requires nine forcings NoahMP 5.0 does not use. No status
      ! is returned; LIS errors end in LIS_endrun.
      call lisgeosrun_coupled(NEST)

      ! Exports. BLOCKED: unallocated and ungridded export arrays in LISF;
      ! no USTAR case in LISGEOS_GetExportVar.
      do i = 1, size(EXPORT_NAMES)
         call MAPL_GetPointer(export, ptr, trim(EXPORT_NAMES(i)), _RC)
         if (associated(ptr)) then
            call LISGEOS_GetExportVar(NEST, trim(EXPORT_NAMES(i)), ptr, lis_status)
            _ASSERT(lis_status == 0, 'LISGEOS_GetExportVar failed for '//trim(EXPORT_NAMES(i)))
         end if
      end do

      _RETURN(_SUCCESS)
   end subroutine Run

   ! Copy one MAPL import into a LISGEOS_import buffer.
   subroutine get_import(import, name, buffer, rc)
      type(ESMF_State), intent(inout) :: import
      character(len=*), intent(in) :: name
      real, intent(inout) :: buffer(:, :)
      integer, optional, intent(out) :: rc

      integer :: status
      real(kind=real32), pointer :: ptr(:, :)

      call MAPL_GetPointer(import, ptr, name, _RC)
      _ASSERT(associated(ptr), 'import not allocated: '//name)
      ! BLOCKED: LIS's local lnc x lnr must equal this component's local grid.
      _ASSERT(all(shape(ptr) == shape(buffer)), 'LIS and GEOS local grids differ for '//name)
      buffer = ptr

      _RETURN(_SUCCESS)
   end subroutine get_import

   subroutine Finalize(gc, import, export, clock, rc)
      type(ESMF_GridComp), intent(inout) :: gc
      type(ESMF_State), intent(inout) :: import
      type(ESMF_State), intent(inout) :: export
      type(ESMF_Clock), intent(inout) :: clock
      integer, optional, intent(out) :: rc

      integer :: status

      ! Writes LIS output and the restart.
      call lisgeosfinalize_coupled()
      ! BLOCKED: LIS_finalize calls ESMF_Finalize(endflag=ESMF_END_KEEPMPI).
      call LIS_finalize()

      call MAPL_GenericFinalize(gc, import, export, clock, _RC)

      _RETURN(_SUCCESS)
   end subroutine Finalize

end module LIS_GridComp
