#include "MAPL_Generic.h"

module LIS_GridComp

   !BOP
   !MODULE: LIS_GridComp -- couples MAPL/GEOS directly to LISF.

   !DESCRIPTION:
   ! MAPL/ESMF Gridded Component wrapping the Land Information System
   ! (LISF). Unlike LISF's own NUOPC cap
   ! (@LISF/lis/runmodes/nuopc_cpl_mode/LIS_NUOPC_Cap.F90), this Plug talks to
   ! LISF's core Fortran API directly -- the same routines LISF's own offline
   ! driver (@LISF/lis/offline/lisdrv.F90) and its "retrospective" runmode
   ! (@LISF/lis/runmodes/retrospective/retrospective_runMod.F90) use -- and
   ! calls GeosLisTransfer to redistribute Surface tile Import/Export fields
   ! to/from LIS's grid, with LIS_grid2tile/LIS_tile2grid handling LIS tiles.
   ! The redistribution routines are currently failure stubs; no ESMF/NUOPC
   ! coupling layer is involved.
   !
   ! This component assumes a single LIS nest (n=1). Surface tiles and the
   ! LIS grid have independent decompositions on the shared communicator.

   !USES:
   use ESMF
   use MAPL
   use MAPL_LocStreamMod, only: MAPL_LocStream
   use GeosLisTransfer, only: GeosTileField, LisGridField
   use GeosLisTransfer, only: transfer_geos_tile_to_lis_grid, transfer_lis_grid_to_geos_tile
   use GeosLisTransfer, only: convert_mapl_locstream_to_esmf, create_lis_grid

   use LIS_coreMod, only: LIS_rc, LIS_config_init, LIS_core_init, LIS_finalize
   use LIS_domainMod, only: LIS_domain_init
   use LIS_paramsMod, only: LIS_param_init
   use LIS_surfaceModelMod, only: LIS_surfaceModel_init, LIS_surfaceModel_setup
   use LIS_surfaceModelMod, only: LIS_surfaceModel_readrestart, LIS_surfaceModel_writerestart
   use LIS_surfaceModelMod, only: LIS_surfaceModel_f2t, LIS_surfaceModel_run
   use LIS_metforcingMod, only: LIS_metforcing_init, LIS_FORC_State
   use LIS_FORC_AttributesMod, only: LIS_FORC_Tair, LIS_FORC_Qair
   use LIS_FORC_AttributesMod, only: LIS_FORC_SWdown, LIS_FORC_LWdown
   use LIS_FORC_AttributesMod, only: LIS_FORC_Wind_E, LIS_FORC_Wind_N
   use LIS_FORC_AttributesMod, only: LIS_FORC_Psurf, LIS_FORC_Rainf, LIS_FORC_Snowf
   use LIS_historyMod, only: LIS_tile2grid, LIS_grid2tile
   use LIS_timeMgrMod, only: LIS_timemgr_set
   use LIS_pluginIndices, only: LIS_noahmp50Id
   ! Export buffers of LISF's GEOS coupling run mode
   ! (@LISF/lis/runmodes/geos_cpl_mode/LISGEOSGridCompMod.F90)
   use LISGEOSGridCompMod, only: LISGEOS_alloc_states, LISGEOS_dealloc_states, LISGEOS_export

   use iso_fortran_env, only: real32

   implicit none
   private

   !PUBLIC MEMBER FUNCTIONS:
   public :: SetServices

   ! LISF nest index this Plug drives. GEOS coupling only needs one nest.
   integer, parameter :: NEST = 1

   type :: CouplingGeometry
      type(ESMF_LocStream) :: geos_esmf_locstream
      type(ESMF_Grid) :: lis_grid
   end type CouplingGeometry

   type :: CouplingGeometryWrapper
      type(CouplingGeometry), pointer :: ptr => null()
   end type CouplingGeometryWrapper

contains

   !BOP
   !IROUTINE: SetServices -- Sets ESMF services for this component
   !INTERFACE:
   subroutine SetServices(gc, rc)
      !ARGUMENTS:
      type(ESMF_GridComp), intent(inout) :: gc
      integer, optional :: rc

      !DESCRIPTION: Registers Initialize/Run/Finalize/Record and the
      !   Import/Export state specs for the direct-call LISF Plug.
      !EOP

      character(len=ESMF_MAXSTR) :: IAm
      integer :: status
      character(len=ESMF_MAXSTR) :: comp_name

      IAm = 'SetServices'
      call ESMF_GridCompGet(gc, name=comp_name, _RC)
      IAm = trim(comp_name) // IAm

      ! Set the Initialize, Run, Finalize entry points
      call MAPL_GridCompSetEntryPoint(gc, ESMF_METHOD_INITIALIZE, Initialize, _RC)
      call MAPL_GridCompSetEntryPoint(gc, ESMF_METHOD_RUN, Run, _RC)
      call MAPL_GridCompSetEntryPoint(gc, ESMF_METHOD_FINALIZE, Finalize, _RC)
      call MAPL_GridCompSetEntryPoint(gc, ESMF_METHOD_WRITERESTART, Record, _RC)

      ! Set the state variable specs (generated from LIS_StateSpecs.rc)
#include "LIS_Import___.h"
#include "LIS_Export___.h"

      ! Set the Profiling timers
      call MAPL_TimerAdd(gc, name="INITIALIZE", _RC)
      call MAPL_TimerAdd(gc, name="RUN", _RC)
      call MAPL_TimerAdd(gc, name="LIS_F2T", _RC)
      call MAPL_TimerAdd(gc, name="LIS_RUN", _RC)
      call MAPL_TimerAdd(gc, name="LIS_SET_EXPORT", _RC)
      call MAPL_TimerAdd(gc, name="FINALIZE", _RC)

      ! Generic SetServices
      call MAPL_GenericSetServices(gc, _RC)

      _RETURN(_SUCCESS)
   end subroutine SetServices

   !BOP
   !IROUTINE: Initialize -- Initialize method for the direct-call LISF Plug
   !INTERFACE:
   subroutine Initialize(gc, import, export, clock, rc)
      !ARGUMENTS:
      type(ESMF_GridComp), intent(inout) :: gc
      type(ESMF_State), intent(inout) :: import
      type(ESMF_State), intent(inout) :: export
      type(ESMF_Clock), intent(inout) :: clock
      integer, optional, intent(out) :: rc
      !EOP

      character(len=ESMF_MAXSTR) :: IAm
      integer :: status
      character(len=ESMF_MAXSTR) :: comp_name

      type(MAPL_MetaComp), pointer :: MAPL
      type(ESMF_VM) :: vm
      type(ESMF_Time) :: current_time
      type(MAPL_LocStream) :: locstream
      type(CouplingGeometryWrapper) :: wrap
      integer :: year, month, day, hour, minute, second
      character(len=ESMF_MAXSTR) :: lis_config_file

      IAm = "Initialize"
      call ESMF_GridCompGet(gc, name=comp_name, _RC)
      IAm = trim(comp_name) // IAm

      call MAPL_GetObjectFromGC(gc, MAPL, _RC)

      call MAPL_TimerOn(MAPL, "INITIALIZE")

      ! TODO: Should this go to the end of this routine
      call MAPL_GenericInitialize(gc, import, export, clock, _RC)

      ! LISF configuration file (lis.config-style resource file)
      call MAPL_GetResource(MAPL, lis_config_file, Label="LISF_CONFIG_FILE:", DEFAULT="lis.config", _RC)

      ! Reuse GEOS's VM (and its communicator); LIS determines its own grid decomposition
      call ESMF_VMGetCurrent(vm, _RC)

      ! Initialize LISF: configuration, domain, parameters, surface model(s),
      ! and met-forcing structures. This mirrors LIS_init_retrospective in
      ! @LISF/lis/runmodes/retrospective/retrospective_runMod.F90, minus the
      ! pieces (DA, routing, RTM, irrigation, app model) not yet wired into
      ! this Plug. We call these directly instead of the dynamic
      ! lisinit(trim(LIS_rc%runmode)//char(0)) dispatch (available after
      ! LIS_config_init registers the runmode plugins -- see
      ! LIS_runmode_pluginMod.F90) because that would unconditionally pull in
      ! the excluded subsystems above and follow whatever RUNMODE: is set in
      ! the config file rather than this Plug's fixed minimal sequence.
      LIS_rc%lis_config_file = trim(lis_config_file)
      call LIS_config_init(cmd_args=.false., vm=vm)

      call LIS_domain_init()
      call LIS_param_init()
      call LIS_surfaceModel_init()
      call LIS_surfaceModel_setup()
      call LIS_metforcing_init()

      ! Save GEOS and LIS coupling geometry after both domains are initialized
      allocate(wrap%ptr, _STAT)
      call ESMF_UserCompSetInternalState(gc, 'COUPLING_GEOMETRY', wrap, _RC)
      call MAPL_Get(MAPL, locstream=locstream, _RC)
      wrap%ptr%geos_esmf_locstream = convert_mapl_locstream_to_esmf(locstream, _RC)
      wrap%ptr%lis_grid = create_lis_grid(_RC)

      ! Exports are filled by NoahMP 5.0's GEOS export routine (see Run)
      _ASSERT(trim(LIS_rc%lsm) == trim(LIS_noahmp50Id), 'LIS_GridComp needs LSM Noah-MP.5.0')

      ! Tile and grid buffers that NoahMP50_setgeosexport writes into
      call LISGEOS_alloc_states()
      ! Workaround for LISF @ 27a6f95c: LISGEOS_alloc_states does not allocate
      ! these three tile arrays, but NoahMP50_setgeosexport writes them on every
      ! call. Guarded, so it is a no-op once LISF allocates them itself.
      if (.not. allocated(LISGEOS_export(NEST)%ustar_t)) then
         allocate(LISGEOS_export(NEST)%ustar_t(LIS_rc%ntiles(NEST)), source=LIS_rc%udef)
      end if
      if (.not. allocated(LISGEOS_export(NEST)%vai_t)) then
         allocate(LISGEOS_export(NEST)%vai_t(LIS_rc%ntiles(NEST)), source=LIS_rc%udef)
      end if
      if (.not. allocated(LISGEOS_export(NEST)%sh2o4_t)) then
         allocate(LISGEOS_export(NEST)%sh2o4_t(LIS_rc%ntiles(NEST)), source=LIS_rc%udef)
      end if

      if (trim(LIS_rc%startcode) == "restart") then
         call LIS_surfaceModel_readrestart()
      end if

      ! Sync LIS's internal clock to the incoming ESMF clock.
      call ESMF_ClockGet(clock, currTime=current_time, _RC)
      call ESMF_TimeGet(current_time, YY=year, MM=month, DD=day, H=hour, M=minute, S=second, _RC)
      call LIS_timemgr_set(LIS_rc, year, month, day, hour, minute, second, 0, LIS_rc%ts)

      call MAPL_TimerOff(MAPL, "INITIALIZE")

      RETURN_(ESMF_SUCCESS)
   end subroutine Initialize

   !BOP
   !IROUTINE: Run -- Run method for the direct-call LISF Plug
   !INTERFACE:
   subroutine Run(gc, import, export, clock, rc)

      !ARGUMENTS:
      type(ESMF_GridComp), intent(inout) :: gc
      type(ESMF_State), intent(inout) :: import
      type(ESMF_State), intent(inout) :: export
      type(ESMF_Clock), intent(inout) :: clock
      integer, optional, intent(out) :: rc
      !EOP

      character(len=ESMF_MAXSTR) :: IAm
      integer :: status
      character(len=ESMF_MAXSTR) :: comp_name

      type(MAPL_MetaComp), pointer :: MAPL
      type(MAPL_LocStream) :: locstream
      type(ESMF_VM) :: vm
      type(ESMF_Time) :: current_time
      integer :: comm
      integer :: year, month, day, hour, minute, second

      real(kind=real32), pointer, dimension(:) :: TAIR, QAIR, SWD, LWD
      real(kind=real32), pointer, dimension(:) :: U, V, PSURF, PRCP, SNOWF_F
      real(kind=real32), pointer, dimension(:) :: qs, qsb, totalrunoff, avgsurft, avgsurfq, snow
      real(kind=real32), pointer, dimension(:) :: tair_t2m, qh, z0, ch_f, cm_f, evap, zpd, emiss
      real(kind=real32), pointer, dimension(:) :: albedovisdir, albedovisdif, albedonirdir, albedonirdif
      real(kind=real32), pointer, dimension(:) :: ustarveg, ustarbare, ustar, taux, tauy, lai, sai, vai
      real(kind=real32), pointer, dimension(:) :: greenness, landcover, qle, canopint, nee, stc1, smc1
      real(kind=real32), pointer, dimension(:) :: rootmoist, snowh, snocvr, rhos

      ! @LISF/lis/surfacemodels/land/noahmp.5.0/cpl_geos/noahMP50_setgeosexport.F90
      external :: NoahMP50_setgeosexport

      IAm = "Run"
      call ESMF_GridCompGet(gc, name=comp_name, _RC)
      IAm = trim(comp_name) // IAm

      call MAPL_GetObjectFromGC(gc, MAPL, _RC)

      call MAPL_TimerOn(MAPL, "RUN")

      call MAPL_Get(MAPL, locstream=locstream, _RC)
      call ESMF_VMGetCurrent(vm, _RC)
      call ESMF_VMGet(vm, mpiCommunicator=comm, _RC)

      ! Sync LIS's clock to the current GEOS time.
      call ESMF_ClockGet(clock, currTime=current_time, _RC)
      call ESMF_TimeGet(current_time, YY=year, MM=month, DD=day, H=hour, M=minute, S=second, _RC)
      call LIS_timemgr_set(LIS_rc, year, month, day, hour, minute, second, 0, LIS_rc%ts)

      ! Get pointers to the Surface tile imports
      call MAPL_GetPointer(import, TAIR, 'TAIR', _RC)
      call MAPL_GetPointer(import, QAIR, 'QAIR', _RC)
      call MAPL_GetPointer(import, SWD, 'SWD', _RC)
      call MAPL_GetPointer(import, LWD, 'LWD', _RC)
      call MAPL_GetPointer(import, U, 'U', _RC)
      call MAPL_GetPointer(import, V, 'V', _RC)
      call MAPL_GetPointer(import, PSURF, 'PSURF', _RC)
      call MAPL_GetPointer(import, PRCP, 'PRCP', _RC)
      call MAPL_GetPointer(import, SNOWF_F, 'SNOWF_F', _RC)

      call set_lis_forcing('TAIR', TAIR, locstream, comm, LIS_FORC_Tair%varname(1), _RC)
      call set_lis_forcing('QAIR', QAIR, locstream, comm, LIS_FORC_Qair%varname(1), _RC)
      call set_lis_forcing('SWD', SWD, locstream, comm, LIS_FORC_SWdown%varname(1), _RC)
      call set_lis_forcing('LWD', LWD, locstream, comm, LIS_FORC_LWdown%varname(1), _RC)
      call set_lis_forcing('U', U, locstream, comm, LIS_FORC_Wind_E%varname(1), _RC)
      call set_lis_forcing('V', V, locstream, comm, LIS_FORC_Wind_N%varname(1), _RC)
      call set_lis_forcing('PSURF', PSURF, locstream, comm, LIS_FORC_Psurf%varname(1), _RC)
      call set_lis_forcing('PRCP', PRCP, locstream, comm, LIS_FORC_Rainf%varname(1), _RC)
      call set_lis_forcing('SNOWF_F', SNOWF_F, locstream, comm, LIS_FORC_Snowf%varname(1), _RC)

      ! Advance LIS one GEOS heartbeat: forcing-to-tile-space interpolation,
      ! then run the surface model(s) for this nest.
      call MAPL_TimerOn(MAPL, "LIS_F2T")
      call LIS_surfaceModel_f2t(NEST)
      call MAPL_TimerOff(MAPL, "LIS_F2T")
      call MAPL_TimerOn(MAPL, "LIS_RUN")
      call LIS_surfaceModel_run(NEST)
      call MAPL_TimerOff(MAPL, "LIS_RUN")

      ! Exports: LISF's GEOS coupling export routine for NoahMP 5.0 computes the
      ! derived fields (NoahMP50_convert_to_GEOSexport) and copies NoahMP state
      ! into the tile arrays of LISGEOS_export. It is called directly rather
      ! than through LIS_surfaceModel_setexport, whose dispatch needs
      ! "Running mode: GEOS coupling", a run mode NoahMP 5.0's f2t is not
      ! registered for. Each requested export is gridded from its LIS tile array
      ! and passed to GeosLisTransfer for redistribution to Surface tiles.
      call MAPL_TimerOn(MAPL, "LIS_SET_EXPORT")
      call NoahMP50_setgeosexport(NEST)
      call MAPL_TimerOff(MAPL, "LIS_SET_EXPORT")

      call MAPL_GetPointer(export, qs, 'QS', _RC)
      call MAPL_GetPointer(export, qsb, 'QSB', _RC)
      call MAPL_GetPointer(export, totalrunoff, 'TOTALRUNOFF', _RC)
      call MAPL_GetPointer(export, avgsurft, 'AVGSURFT', _RC)
      call MAPL_GetPointer(export, avgsurfq, 'AVGSURFQ', _RC)
      call MAPL_GetPointer(export, snow, 'SNOW', _RC)
      call MAPL_GetPointer(export, tair_t2m, 'TAIR_T2M', _RC)
      call MAPL_GetPointer(export, qh, 'QH', _RC)
      call MAPL_GetPointer(export, z0, 'Z0', _RC)
      call MAPL_GetPointer(export, ch_f, 'CH_F', _RC)
      call MAPL_GetPointer(export, cm_f, 'CM_F', _RC)
      call MAPL_GetPointer(export, evap, 'EVAP', _RC)
      call MAPL_GetPointer(export, zpd, 'ZPD', _RC)
      call MAPL_GetPointer(export, emiss, 'EMISS', _RC)
      call MAPL_GetPointer(export, albedovisdir, 'ALBEDOVISDIR', _RC)
      call MAPL_GetPointer(export, albedovisdif, 'ALBEDOVISDIF', _RC)
      call MAPL_GetPointer(export, albedonirdir, 'ALBEDONIRDIR', _RC)
      call MAPL_GetPointer(export, albedonirdif, 'ALBEDONIRDIF', _RC)
      call MAPL_GetPointer(export, ustarveg, 'USTARVEG', _RC)
      call MAPL_GetPointer(export, ustarbare, 'USTARBARE', _RC)
      call MAPL_GetPointer(export, ustar, 'USTAR', _RC)
      call MAPL_GetPointer(export, taux, 'TAUX', _RC)
      call MAPL_GetPointer(export, tauy, 'TAUY', _RC)
      call MAPL_GetPointer(export, lai, 'LAI', _RC)
      call MAPL_GetPointer(export, sai, 'SAI', _RC)
      call MAPL_GetPointer(export, vai, 'VAI', _RC)
      call MAPL_GetPointer(export, greenness, 'GREENNESS', _RC)
      call MAPL_GetPointer(export, landcover, 'LANDCOVER', _RC)
      call MAPL_GetPointer(export, qle, 'QLE', _RC)
      call MAPL_GetPointer(export, canopint, 'CANOPINT', _RC)
      call MAPL_GetPointer(export, nee, 'NEE', _RC)
      call MAPL_GetPointer(export, stc1, 'STC1', _RC)
      call MAPL_GetPointer(export, smc1, 'SMC1', _RC)
      call MAPL_GetPointer(export, rootmoist, 'ROOTMOIST', _RC)
      call MAPL_GetPointer(export, snowh, 'SNOWH', _RC)
      call MAPL_GetPointer(export, snocvr, 'SNOCVR', _RC)
      call MAPL_GetPointer(export, rhos, 'RHOS', _RC)

      associate (lis_export => LISGEOS_export(NEST))
         if (associated(qs)) then
            call set_geos_export(lis_export%qs_t, comm, 'QS', locstream, qs, _RC)
         end if
         if (associated(qsb)) then
            call set_geos_export(lis_export%qsb_t, comm, 'QSB', locstream, qsb, _RC)
         end if
         if (associated(totalrunoff)) then
            call set_geos_export(lis_export%totalrunoff_t, comm, 'TOTALRUNOFF', locstream, totalrunoff, _RC)
         end if
         if (associated(avgsurft)) then
            call set_geos_export(lis_export%avgsurft_t, comm, 'AVGSURFT', locstream, avgsurft, _RC)
         end if
         if (associated(avgsurfq)) then
            call set_geos_export(lis_export%avgsurfq_t, comm, 'AVGSURFQ', locstream, avgsurfq, _RC)
         end if
         if (associated(snow)) then
            call set_geos_export(lis_export%snow_t, comm, 'SNOW', locstream, snow, _RC)
         end if
         if (associated(tair_t2m)) then
            call set_geos_export(lis_export%tair_t2m_t, comm, 'TAIR_T2M', locstream, tair_t2m, _RC)
         end if
         if (associated(qh)) then
            call set_geos_export(lis_export%qh_t, comm, 'QH', locstream, qh, _RC)
         end if
         if (associated(z0)) then
            call set_geos_export(lis_export%z0_t, comm, 'Z0', locstream, z0, _RC)
         end if
         if (associated(ch_f)) then
            call set_geos_export(lis_export%ch_f_t, comm, 'CH_F', locstream, ch_f, _RC)
         end if
         if (associated(cm_f)) then
            call set_geos_export(lis_export%cm_f_t, comm, 'CM_F', locstream, cm_f, _RC)
         end if
         if (associated(evap)) then
            call set_geos_export(lis_export%evap_t, comm, 'EVAP', locstream, evap, _RC)
         end if
         if (associated(zpd)) then
            call set_geos_export(lis_export%zpd_t, comm, 'ZPD', locstream, zpd, _RC)
         end if
         if (associated(emiss)) then
            call set_geos_export(lis_export%emiss_t, comm, 'EMISS', locstream, emiss, _RC)
         end if
         if (associated(albedovisdir)) then
            call set_geos_export(lis_export%albedovisdir_t, comm, 'ALBEDOVISDIR', locstream, albedovisdir, _RC)
         end if
         if (associated(albedovisdif)) then
            call set_geos_export(lis_export%albedovisdif_t, comm, 'ALBEDOVISDIF', locstream, albedovisdif, _RC)
         end if
         if (associated(albedonirdir)) then
            call set_geos_export(lis_export%albedonirdir_t, comm, 'ALBEDONIRDIR', locstream, albedonirdir, _RC)
         end if
         if (associated(albedonirdif)) then
            call set_geos_export(lis_export%albedonirdif_t, comm, 'ALBEDONIRDIF', locstream, albedonirdif, _RC)
         end if
         if (associated(ustarveg)) then
            call set_geos_export(lis_export%ustarveg_t, comm, 'USTARVEG', locstream, ustarveg, _RC)
         end if
         if (associated(ustarbare)) then
            call set_geos_export(lis_export%ustarbare_t, comm, 'USTARBARE', locstream, ustarbare, _RC)
         end if
         if (associated(ustar)) then
            call set_geos_export(lis_export%ustar_t, comm, 'USTAR', locstream, ustar, _RC)
         end if
         if (associated(taux)) then
            call set_geos_export(lis_export%taux_t, comm, 'TAUX', locstream, taux, _RC)
         end if
         if (associated(tauy)) then
            call set_geos_export(lis_export%tauy_t, comm, 'TAUY', locstream, tauy, _RC)
         end if
         if (associated(lai)) then
            call set_geos_export(lis_export%lai_t, comm, 'LAI', locstream, lai, _RC)
         end if
         if (associated(sai)) then
            call set_geos_export(lis_export%sai_t, comm, 'SAI', locstream, sai, _RC)
         end if
         if (associated(vai)) then
            call set_geos_export(lis_export%vai_t, comm, 'VAI', locstream, vai, _RC)
         end if
         if (associated(greenness)) then
            call set_geos_export(lis_export%greenness_t, comm, 'GREENNESS', locstream, greenness, _RC)
         end if
         if (associated(landcover)) then
            call set_geos_export(lis_export%landcover_t, comm, 'LANDCOVER', locstream, landcover, _RC)
         end if
         if (associated(qle)) then
            call set_geos_export(lis_export%qle_t, comm, 'QLE', locstream, qle, _RC)
         end if
         if (associated(canopint)) then
            call set_geos_export(lis_export%canopint_t, comm, 'CANOPINT', locstream, canopint, _RC)
         end if
         if (associated(nee)) then
            call set_geos_export(lis_export%nee_t, comm, 'NEE', locstream, nee, _RC)
         end if
         if (associated(stc1)) then
            call set_geos_export(lis_export%stc1_t, comm, 'STC1', locstream, stc1, _RC)
         end if
         if (associated(smc1)) then
            call set_geos_export(lis_export%smc1_t, comm, 'SMC1', locstream, smc1, _RC)
         end if
         if (associated(rootmoist)) then
            call set_geos_export(lis_export%rootmoist_t, comm, 'ROOTMOIST', locstream, rootmoist, _RC)
         end if
         if (associated(snowh)) then
            call set_geos_export(lis_export%snowh_t, comm, 'SNOWH', locstream, snowh, _RC)
         end if
         if (associated(snocvr)) then
            call set_geos_export(lis_export%snocvr_t, comm, 'SNOCVR', locstream, snocvr, _RC)
         end if
         if (associated(rhos)) then
            call set_geos_export(lis_export%rhos_t, comm, 'RHOS', locstream, rhos, _RC)
         end if
      end associate
      ! SWD export: not filled; LISGEOS_export has no SWD member.

      call MAPL_TimerOff(MAPL, "RUN")

      RETURN_(ESMF_SUCCESS)
   end subroutine Run

   subroutine set_lis_forcing(geos_varname, geos_tile_values, locstream, comm, lis_varname, rc)
      character(len=*), intent(in) :: geos_varname
      real(kind=real32), pointer, intent(in) :: geos_tile_values(:)
      type(MAPL_LocStream), intent(in) :: locstream
      integer, intent(in) :: comm
      character(len=*), intent(in) :: lis_varname
      integer, optional, intent(out) :: rc
      ! The intended output is the named forcing field in LIS_FORC_State(NEST)
      ! That is really odd, that we are updating something in the module scope

      integer :: status
      type(ESMF_Field) :: lis_tile_field
      type(GeosTileField) :: geos_tile_field
      type(LisGridField) :: lis_grid_field
      real, pointer :: lis_tile_values(:)
      real(kind=real32), allocatable, target :: lis_grid_values(:, :)

      ! Redistribute a GEOS tile field into values on the local LIS grid
      geos_tile_field%locstream = locstream
      geos_tile_field%name = geos_varname
      geos_tile_field%values => geos_tile_values
      lis_grid_field%name = trim(lis_varname)
      allocate(lis_grid_values(LIS_rc%lnc(NEST), LIS_rc%lnr(NEST)), _STAT)
      lis_grid_field%values => lis_grid_values
      call transfer_geos_tile_to_lis_grid(geos_tile_field, lis_grid_field, comm, _RC)

      ! Map LIS grid values into the corresponding LIS forcing tile array.
      call ESMF_StateGet(LIS_FORC_State(NEST), trim(lis_varname), lis_tile_field, _RC)
      call ESMF_FieldGet(lis_tile_field, localDE=0, farrayPtr=lis_tile_values, _RC)
      call LIS_grid2tile(NEST, real(lis_grid_values), lis_tile_values)

      _RETURN(_SUCCESS)
   end subroutine set_lis_forcing

   ! Grid and redistribute one LIS tile-space array into a GEOS export
   subroutine set_geos_export(lis_tile_values, comm, geos_varname, locstream, geos_tile_values, rc)
      real, intent(in) :: lis_tile_values(:)
      integer, intent(in) :: comm
      character(len=*), intent(in) :: geos_varname
      type(MAPL_LocStream), intent(in) :: locstream
      real(kind=real32), target, intent(inout) :: geos_tile_values(:)
      integer, optional, intent(out) :: rc

      integer :: status
      type(GeosTileField) :: geos_tile_field
      type(LisGridField) :: lis_grid_field
      real(kind=real32), allocatable, target :: lis_grid_values(:, :)

      allocate(lis_grid_values(LIS_rc%lnc(NEST), LIS_rc%lnr(NEST)), _STAT)

      ! Map LIS tiles to the local LIS grid
      call LIS_tile2grid(NEST, lis_grid_values, lis_tile_values) ! output to lis_grid_values

      ! Redistribute the LIS grid values to GEOS tiles
      geos_tile_field%locstream = locstream
      geos_tile_field%name = geos_varname
      geos_tile_field%values => geos_tile_values
      lis_grid_field%name = geos_varname
      lis_grid_field%values => lis_grid_values
      call transfer_lis_grid_to_geos_tile(lis_grid_field, geos_tile_field, comm, _RC)

      _RETURN(_SUCCESS)
   end subroutine set_geos_export

   !BOP
   !IROUTINE: Finalize -- Finalize method for the direct-call LISF Plug
   !INTERFACE:
   subroutine Finalize(gc, import, export, clock, rc)
      !ARGUMENTS:
      type(ESMF_GridComp), intent(inout) :: gc
      type(ESMF_State), intent(inout) :: import
      type(ESMF_State), intent(inout) :: export
      type(ESMF_Clock), intent(inout) :: clock
      integer, optional, intent(out) :: rc
      !EOP

      character(len=ESMF_MAXSTR) :: IAm
      integer :: status
      character(len=ESMF_MAXSTR) :: comp_name
      type(MAPL_MetaComp), pointer :: MAPL
      type(CouplingGeometryWrapper) :: wrap
      type(ESMF_DistGrid) :: lis_grid_distgrid

      IAm = "Finalize"
      call ESMF_GridCompGet(gc, name=comp_name, _RC)
      IAm = trim(comp_name) // IAm

      call MAPL_GetObjectFromGC(gc, MAPL, _RC)

      call MAPL_TimerOn(MAPL, "FINALIZE")

      ! Destroy coupling geometry
      ! NOTE: the separately created DistGrid must be destroyed explicitly
      call ESMF_UserCompGetInternalState(gc, 'COUPLING_GEOMETRY', wrap, _RC)
      call ESMF_LocStreamDestroy(wrap%ptr%geos_esmf_locstream, _RC)
      call ESMF_GridGet(wrap%ptr%lis_grid, distgrid=lis_grid_distgrid, _RC)
      call ESMF_GridDestroy(wrap%ptr%lis_grid, _RC)
      call ESMF_DistGridDestroy(lis_grid_distgrid, _RC)

      ! Release the private state and store a null wrapper in the component
      deallocate(wrap%ptr, _STAT)
      nullify(wrap%ptr)
      call ESMF_UserCompSetInternalState(gc, 'COUPLING_GEOMETRY', wrap, _RC)

      ! Release LIS export buffers and finalize LIS
      call LISGEOS_dealloc_states()
      call LIS_finalize()
      call MAPL_TimerOff(MAPL, "FINALIZE")

      call MAPL_GenericFinalize(gc, import, export, clock, _RC)

      RETURN_(ESMF_SUCCESS)
   end subroutine Finalize

   !BOP
   !IROUTINE: Record -- write LISF restarts
   !INTERFACE:
   subroutine Record(gc, import, export, clock, rc)
      !ARGUMENTS:
      type(ESMF_GridComp), intent(inout) :: gc
      type(ESMF_State), intent(inout) :: import
      type(ESMF_State), intent(inout) :: export
      type(ESMF_Clock), intent(inout) :: clock
      integer, optional, intent(out) :: rc
      !EOP

      character(len=ESMF_MAXSTR) :: IAm
      integer :: status
      character(len=ESMF_MAXSTR) :: comp_name

      IAm = "Record"
      call ESMF_GridCompGet(gc, name=comp_name, _RC)
      IAm = trim(comp_name) // IAm

      call LIS_surfaceModel_writerestart(NEST)

      RETURN_(ESMF_SUCCESS)
   end subroutine Record

end module LIS_GridComp
