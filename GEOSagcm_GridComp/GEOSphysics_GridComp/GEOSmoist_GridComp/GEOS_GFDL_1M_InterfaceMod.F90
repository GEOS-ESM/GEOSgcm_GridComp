! $Id$

#include "MAPL_Generic.h"

!=============================================================================
!BOP

! !MODULE: GEOS_GFDL_1M_InterfaceMod -- A Module to interface with the
!   GFDL_1M cloud microphysics

module GEOS_GFDL_1M_InterfaceMod

  use ESMF
  use MAPL
  use GEOS_UtilsMod
  use GEOS_ConfigMod, only: config_pdfshape, jason_on, lugh_on
  use GEOS_RadarMod
  use GEOSmoist_Process_Library
  use Aer_Actv_Single_Moment
  use aer_cloud, only : aer_cloud_init
  use gfdl2_cloud_microphys_mod, only : gfdl_cloud_microphys_init, gfdl_cloud_microphys_driver, ICE_LSC_VFALL_PARAM, ICE_CNV_VFALL_PARAM
  use gfdl_mp_mod, only : gfdl_mp_init, gfdl_mp_driver, do_ref, do_hail, do_sedi_heat, do_sedi_melt_qi, do_sedi_melt_qs, do_sedi_melt_qg, ifflag

  implicit none

  private

  character(len=ESMF_MAXSTR)              :: IAm
  integer                                 :: STATUS

  ! specify how to handle friendlies with DYN:TRB:CHM:ANA
  type FRIENDLIES_TYPE
         character(len=ESMF_MAXSTR) :: QV
         character(len=ESMF_MAXSTR) :: CLLS
         character(len=ESMF_MAXSTR) :: CLCN
         character(len=ESMF_MAXSTR) :: QLLS
         character(len=ESMF_MAXSTR) :: QLCN
         character(len=ESMF_MAXSTR) :: QILS
         character(len=ESMF_MAXSTR) :: QICN
         character(len=ESMF_MAXSTR) :: QRAIN
         character(len=ESMF_MAXSTR) :: QSNOW
         character(len=ESMF_MAXSTR) :: QGRAUPEL
  end type FRIENDLIES_TYPE
  type (FRIENDLIES_TYPE) FRIENDLIES

  character(len=ESMF_MAXSTR)        :: COMP_NAME

  ! Local resource variables
  real    :: RHC_MAX
  real    :: RHC_UNST_SFC, RHC_UNST_TOP, RHC_UNST_PMID, RHC_UNST_PWID
  real    :: RHC_STAB_SFC, RHC_STAB_TOP, RHC_STAB_PMID, RHC_STAB_PWID
  real    :: TURNRHCRIT_TOP, TURNRHCRIT_SFC
  real    :: MIN_RH_FREE, MAX_RH_CRIT, MIN_RH_UNSTABLE, MIN_RH_STABLE
  real    :: TAU_EVAP, CCW_EVAP_EFF
  real    :: TAU_SUBL, CCI_EVAP_EFF
  real    :: ANV_ICEFALL
  real    :: LS_ICEFALL
  real    :: FAC_RL
  real    :: MIN_RL
  real    :: MAX_RL
  real    :: FAC_RI
  real    :: MIN_RI
  real    :: MAX_RI
  logical :: LHYDROSTATIC
  logical :: LPHYS_HYDROSTATIC
  logical :: LMELTFRZ_CLDMACRO
  logical :: LMELTFRZ_CLDMICRO
  real    :: GFDL_MP_PLID   ! hPa: GFDL-MP is off above the first layer with mid-pressure >= PLID (used if KLID is not set)
  integer :: KLID
  logical :: KLID_REPORTED = .false.

  logical :: REPORT_GFDL_1M_NEGATIVES

  logical :: GFDL_MP3
  logical :: USE_PYMOIST_GFDL1M
  logical :: LUGH_CLD = .false. ! CLD is not JASON: LUGH cloud settings (set in Initialize)

  public :: GFDL_1M_Setup, GFDL_1M_Initialize, GFDL_1M_Run, GFDL_1M_Finalize

contains

subroutine GFDL_1M_Setup (GC, CF, RC)
    type(ESMF_GridComp), intent(INOUT) :: GC  ! gridded component
    type(ESMF_Config),   intent(inout) :: CF
    integer, optional                  :: RC  ! return code
    character(len=ESMF_MAXSTR)         :: COMP_NAME

    IAm = "GEOS_GFDL_1M_InterfaceMod"
    call ESMF_GridCompGet( GC, NAME=COMP_NAME, RC=STATUS )
    VERIFY_(STATUS)
    Iam = trim(COMP_NAME) // Iam

    ! !INTERNAL STATE:

      FRIENDLIES%QV       = "DYNAMICS:TURBULENCE:CHEMISTRY:ANALYSIS"
      FRIENDLIES%CLLS     = "DYNAMICS"
      FRIENDLIES%CLCN     = "DYNAMICS"
      FRIENDLIES%QLLS     = "DYNAMICS:TURBULENCE"
      FRIENDLIES%QLCN     = "DYNAMICS:TURBULENCE"
      FRIENDLIES%QILS     = "DYNAMICS:TURBULENCE"
      FRIENDLIES%QICN     = "DYNAMICS:TURBULENCE"
      FRIENDLIES%QRAIN    = "DYNAMICS:TURBULENCE"
      FRIENDLIES%QSNOW    = "DYNAMICS:TURBULENCE"
      FRIENDLIES%QGRAUPEL = "DYNAMICS:TURBULENCE"

    !BOS

    call MAPL_AddInternalSpec(GC,                                  &
         SHORT_NAME = 'Q',                                         &
         LONG_NAME  = 'specific_humidity',                         &
         UNITS      = 'kg kg-1',                                   &
         FRIENDLYTO = trim(FRIENDLIES%QV),                         &
         default    = 1.0e-6,                                      &
         RESTART    = MAPL_RestartRequired,                        &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationCenter,             RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddInternalSpec(GC,                                        &
         SHORT_NAME = 'QLLS',                                            &
         LONG_NAME  = 'mass_fraction_of_large_scale_cloud_liquid_water', &
         UNITS      = 'kg kg-1',                                         &
         FRIENDLYTO = trim(FRIENDLIES%QLLS),                             &
         DIMS       = MAPL_DimsHorzVert,                                 &
         VLOCATION  = MAPL_VLocationCenter,                   RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddInternalSpec(GC,                                       &
         SHORT_NAME = 'QLCN',                                           &
         LONG_NAME  = 'mass_fraction_of_convective_cloud_liquid_water', &
         UNITS      = 'kg kg-1',                                        &
         FRIENDLYTO = trim(FRIENDLIES%QLCN),                            &
         DIMS       = MAPL_DimsHorzVert,                                &
         VLOCATION  = MAPL_VLocationCenter,                  RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddInternalSpec(GC,                                  &
         SHORT_NAME = 'CLLS',                                      &
         LONG_NAME  = 'large_scale_cloud_area_fraction',           &
         UNITS      = '1',                                         &
         FRIENDLYTO = trim(FRIENDLIES%CLLS),                       &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationCenter,             RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddInternalSpec(GC,                                  &
         SHORT_NAME = 'CLCN',                                      &
         LONG_NAME  = 'convective_cloud_area_fraction',            &
         UNITS      = '1',                                         &
         FRIENDLYTO = trim(FRIENDLIES%CLCN),                       &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationCenter,             RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddInternalSpec(GC,                                     &
         SHORT_NAME = 'QILS',                                         &
         LONG_NAME  = 'mass_fraction_of_large_scale_cloud_ice_water', &
         UNITS      = 'kg kg-1',                                      &
         FRIENDLYTO = trim(FRIENDLIES%QILS),                          &
         DIMS       = MAPL_DimsHorzVert,                              &
         VLOCATION  = MAPL_VLocationCenter,                RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddInternalSpec(GC,                                    &
         SHORT_NAME = 'QICN',                                        &
         LONG_NAME  = 'mass_fraction_of_convective_cloud_ice_water', &
         UNITS      = 'kg kg-1',                                     &
         FRIENDLYTO = trim(FRIENDLIES%QICN),                         &
         DIMS       = MAPL_DimsHorzVert,                             &
         VLOCATION  = MAPL_VLocationCenter,               RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddInternalSpec(GC,                                  &
         SHORT_NAME = 'QRAIN',                                     &
         LONG_NAME  = 'mass_fraction_of_rain',                     &
         UNITS      = 'kg kg-1',                                   &
         FRIENDLYTO = trim(FRIENDLIES%QRAIN),                      &
         default    = 0.0,                                         &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationCenter,             RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddInternalSpec(GC,                                  &
         SHORT_NAME = 'QSNOW',                                     &
         LONG_NAME  = 'mass_fraction_of_snow',                     &
         UNITS      = 'kg kg-1',                                   &
         FRIENDLYTO = trim(FRIENDLIES%QSNOW),                      &
         default    = 0.0,                                         &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationCenter,             RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddInternalSpec(GC,                                  &
         SHORT_NAME = 'QGRAUPEL',                                  &
         LONG_NAME  = 'mass_fraction_of_graupel',                  &
         UNITS      = 'kg kg-1',                                   &
         FRIENDLYTO = trim(FRIENDLIES%QGRAUPEL),                   &
         default    = 0.0,                                         &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationCenter,             RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddInternalSpec(GC,                               &
         SHORT_NAME = 'NACTL',                                  &
         LONG_NAME  = 'activ aero # conc liq phase for 1-mom',  &
         UNITS      = 'm-3',                                    &
         RESTART    = MAPL_RestartSkip,                         &
         DIMS       = MAPL_DimsHorzVert,                        &
         VLOCATION  = MAPL_VLocationCenter,     RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddInternalSpec(GC,                               &
         SHORT_NAME = 'NACTI',                                  &
         LONG_NAME  = 'activ aero # conc ice phase for 1-mom',  &
         UNITS      = 'm-3',                                    &
         RESTART    = MAPL_RestartSkip,                         &
         DIMS       = MAPL_DimsHorzVert,                        &
         VLOCATION  = MAPL_VLocationCenter,     RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec(GC,                               &
         SHORT_NAME = 'REF_DBZ',                                          &
         LONG_NAME = 'Simulated_gfdl_radar_reflectivity',                  &
         UNITS     = 'dBZ',                                     &  
         DIMS      = MAPL_DimsHorzVert,                            &
         VLOCATION = MAPL_VLocationCenter,              RC=STATUS  )
    VERIFY_(STATUS) 
    
    call MAPL_AddExportSpec(GC,                               &
         SHORT_NAME = 'REF_DBZ_MAX',                                          &
         LONG_NAME = 'Maximum_composite_gfdl_radar_reflectivity',                  &
         UNITS     = 'dBZ',                                     &    
         DIMS      = MAPL_DimsHorzOnly,                            &
         VLOCATION = MAPL_VLocationNone,              RC=STATUS  )   
    VERIFY_(STATUS)
         
    call MAPL_AddExportSpec(GC,                               &
         SHORT_NAME = 'REF_DBZ_1KM',                                          &
         LONG_NAME = 'Base_1KM_AGL_gfdl_radar_reflectivity',                  &
         UNITS     = 'dBZ',                                     &
         DIMS      = MAPL_DimsHorzOnly,                            &
         VLOCATION = MAPL_VLocationNone,              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec(GC,                               &
         SHORT_NAME = 'REF_DBZ_TOP',                                          &
         LONG_NAME = 'Echo_top_gfdl_radar_reflectivity',                  &
         UNITS     = 'm',                                     &
         DIMS      = MAPL_DimsHorzOnly,                            &
         VLOCATION = MAPL_VLocationNone,              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec(GC,                               &
         SHORT_NAME = 'REF_DBZ_M10C',                                          &
         LONG_NAME = 'Minus_10C_gfdl_radar_reflectivity',                  &
         UNITS     = 'dBZ',                                     &
         DIMS      = MAPL_DimsHorzOnly,                            &
         VLOCATION = MAPL_VLocationNone,              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_TimerAdd(GC, name="--GFDL_1M",RC=STATUS); VERIFY_(STATUS)
    VERIFY_(STATUS)

end subroutine GFDL_1M_Setup

subroutine GFDL_1M_Initialize (MAPL, CF, CLOCK, IMPORT, EXPORT, RC)
    type (MAPL_MetaComp), intent(inout) :: MAPL
    type (ESMF_Clock),    intent(inout) :: CLOCK  ! The clock
    integer, optional                   :: RC  ! return code

    type (ESMF_Grid )                   :: GRID
    type (ESMF_State)                   :: INTERNAL
    type (ESMF_State),    intent(inout) :: IMPORT
    type (ESMF_State),    intent(inout) :: EXPORT
    type (ESMF_Config),   intent(inout) :: CF

    type (ESMF_Alarm   )                :: ALARM
    type (ESMF_TimeInterval)            :: TINT
    real(ESMF_KIND_R8)                  :: DT_R8
    real                                :: DT_MOIST
    integer                             :: LM

    real, pointer, dimension(:,:,:)     :: Q, QLLS, QLCN, QILS, QICN, QRAIN, QSNOW, QGRAUPEL

    CHARACTER(len=ESMF_MAXSTR) :: errmsg

    call MAPL_Get(MAPL, LM=LM, RC=STATUS ); VERIFY_(STATUS)
    LUGH_CLD = lugh_on(MAPL,'CLD',LM)
    call MAPL_Get(MAPL, RUNALARM=ALARM, RC=STATUS );VERIFY_(STATUS)
    call ESMF_AlarmGet(ALARM, RingInterval=TINT, RC=STATUS); VERIFY_(STATUS)
    call ESMF_TimeIntervalGet(TINT,   S_R8=DT_R8,RC=STATUS); VERIFY_(STATUS)
    DT_MOIST = DT_R8

    call MAPL_GetResource( MAPL, LPHYS_HYDROSTATIC, Label="PHYS_HYDROSTATIC:",  default=.TRUE., RC=STATUS)
    VERIFY_(STATUS)
    LHYDROSTATIC = LPHYS_HYDROSTATIC
    call MAPL_GetResource( MAPL, LMELTFRZ_CLDMACRO, Label="MELTFRZ_CLDMACRO:",  default=.TRUE., RC=STATUS)
    VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, LMELTFRZ_CLDMICRO, Label="MELTFRZ_CLDMICRO:",  default=.FALSE., RC=STATUS)
    VERIFY_(STATUS)

    call MAPL_Get ( MAPL, INTERNAL_ESMF_STATE=INTERNAL, RC=STATUS )
    VERIFY_(STATUS)

    call MAPL_GetPointer(INTERNAL, Q,        'Q'       , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QRAIN,    'QRAIN'   , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QSNOW,    'QSNOW'   , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QGRAUPEL, 'QGRAUPEL', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QLLS,     'QLLS'    , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QLCN,     'QLCN'    , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QILS,     'QILS'    , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QICN,     'QICN'    , RC=STATUS); VERIFY_(STATUS)

    call MAPL_GetResource(MAPL, REPORT_GFDL_1M_NEGATIVES, 'REPORT_GFDL_1M_NEGATIVES:', default=.FALSE., RC=STATUS) ; VERIFY_(STATUS)

    call MAPL_GetResource( MAPL, GFDL_MP3, Label="GFDL_MP3:",  default=.TRUE., RC=STATUS); VERIFY_(STATUS)
    if (DT_R8 <= 150.0) do_hail = .true. 
    if (DT_R8 <= 150.0) do_sedi_heat = .true.
    if (DT_R8 <= 150.0) do_sedi_melt_qi = .true.
    if (DT_R8 <= 150.0) do_sedi_melt_qs = .true.
    if (DT_R8 <= 150.0) do_sedi_melt_qg = .true.

    if (GFDL_MP3) then
      call gfdl_mp_init(LHYDROSTATIC,DT_MOIST,lugh=LUGH_CLD)
      call WRITE_PARALLEL ("INITIALIZED GFDL_1M gfdl_mp v3 in non-generic GC INIT")
      call MAPL_GetResource( MAPL, do_ref, Label="DO_GFDL_REFLECTIVITY:",  default=.TRUE., RC=STATUS); VERIFY_(STATUS)
    else  
      call gfdl_cloud_microphys_init()
      call WRITE_PARALLEL ("INITIALIZED GFDL_1M gfdl_cloud_microphys in non-generic GC INIT")
      do_ref = .false.  ! Force to false so MAPL DBZ Calc triggers, as older driver has no DBZ3D
    endif

    ! DSL entry point
    call MAPL_GetResource(MAPL, USE_PYMOIST_GFDL1M, 'USE_PYMOIST_GFDL1M:', default=.FALSE., RC=STATUS); VERIFY_(STATUS)
    
    if (USE_PYMOIST_GFDL1M) then
      call MAPL_ConfigSetAttribute(CF, DT_MOIST, 'DSL__GFLD1M_DT:', RC=STATUS); VERIFY_(STATUS)
      call MAPL_pybridge_gcinit( "pyMoist.fortran.param_interfaces.microphysics.GFDL1M_interface", MAPL, IMPORT, EXPORT )
    endif

    call MAPL_GetResource( MAPL, SH_MD_DP        , 'SH_MD_DP:'        , DEFAULT= .TRUE., RC=STATUS); VERIFY_(STATUS)

    ! -----------------------------------------------------------------------------------------
    ! MACROPHYSICS: CRITICAL RELATIVE HUMIDITY (RHCRIT) PROFILES
    ! -----------------------------------------------------------------------------------------
    if (LUGH_CLD) then
        ! Controls the grid-mean relative humidity threshold required for sub-grid cloud formation 
        ! and maintenance. A higher RHCRIT assumes a highly homogeneous grid box (requiring near 
        ! 100% RH to form clouds), while a lower RHCRIT assumes high sub-grid moisture variance.
        ! RHCRIT(p) is a blend, weighted by the EIS factor (EISFAC), of two tanh pressure profiles:
        !   RHC(p) = TOP + (SFC - TOP) * 0.5*(1 + tanh((p - PMID)/PWID))
        !   - RHC_UNST_*: unstable regime (EISFAC = 0), e.g. trade cumulus
        !   - RHC_STAB_*: stable regime   (EISFAC = 1), e.g. stratocumulus
        !   SFC  : RHCRIT near the surface;  TOP : RHCRIT aloft (trough)
        !   PMID : pressure [hPa] of the transition;  PWID : half-width [hPa] of the transition
        call MAPL_GetResource( MAPL, RHC_UNST_SFC , 'RHC_UNST_SFC:' , DEFAULT= 0.98 , RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, RHC_UNST_TOP , 'RHC_UNST_TOP:' , DEFAULT= 0.80 , RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, RHC_UNST_PMID, 'RHC_UNST_PMID:', DEFAULT= 825.0, RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, RHC_UNST_PWID, 'RHC_UNST_PWID:', DEFAULT= 100.0, RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, RHC_STAB_SFC , 'RHC_STAB_SFC:' , DEFAULT= 0.95 , RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, RHC_STAB_TOP , 'RHC_STAB_TOP:' , DEFAULT= 0.80 , RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, RHC_STAB_PMID, 'RHC_STAB_PMID:', DEFAULT= 975.0, RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, RHC_STAB_PWID, 'RHC_STAB_PWID:', DEFAULT= 25.0 , RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, RHC_MAX      , 'RHC_MAX:'      , DEFAULT= 0.999, RC=STATUS); VERIFY_(STATUS)
     else
        !   - TURNRHCRIT_SFC  : Height [m] of the boundary layer top. If <= 0.0, dynamically tracks 
        !                       the prognostic PBL height (KPBLSC). If > 0.0, acts as a static height.
        !   - MAX_RH_CRIT     : Absolute ceiling [fraction] applied near the surface (well-mixed BL).
        !   - MIN_RH_UNSTABLE : Target RHCRIT at PBL top for unstable regimes (e.g., Trade Cumulus).
        !   - MIN_RH_STABLE   : Target RHCRIT at PBL top for highly stable regimes (e.g., Stratocumulus).
        !   - MIN_RH_FREE     : Absolute floor [fraction] reached in the heterogeneous free troposphere.
        !   - TURNRHCRIT_TOP  : Height [m] at which the profile fully relaxes to the MIN_RH_FREE floor.
        call MAPL_GetResource( MAPL, TURNRHCRIT_SFC  , 'TURNRHCRIT_SFC:'  , DEFAULT= -1.   , RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, MAX_RH_CRIT     , 'MAX_RH_CRIT:'     , DEFAULT= 0.9900, RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, MIN_RH_UNSTABLE , 'MIN_RH_UNSTABLE:' , DEFAULT= 0.9750, RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, MIN_RH_STABLE   , 'MIN_RH_STABLE:'   , DEFAULT= 0.8250, RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, MIN_RH_FREE     , 'MIN_RH_FREE:'     , DEFAULT= 0.7250, RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, TURNRHCRIT_TOP  , 'TURNRHCRIT_TOP:'  , DEFAULT= 3250. , RC=STATUS); VERIFY_(STATUS)
    endif
    PDFSHAPE = nint(config_pdfshape(MAPL))

    ! -----------------------------------------------------------------------------------------
    ! ICE SETTLING & FALL SPEED MULTIPLIERS
    ! -----------------------------------------------------------------------------------------
    ! Controls the prognostic fall speeds of cloud ice, which directly dictates the residence 
    ! time of cirrus anvils and large-scale stratiform ice in the upper troposphere.
    !   - ICE_*_VFALL_PARAM : Selects the empirical fall-speed relationship (1 = Standard).
    !   - ANV_ICEFALL       : Linear multiplier on convective anvil ice fall speed.
    !   - LS_ICEFALL        : Linear multiplier on large-scale (grid-scale) ice fall speed.
    if (.not. GFDL_MP3) then ! GFDL_MP3 has internal parameters for this
        call MAPL_GetResource( MAPL, ICE_LSC_VFALL_PARAM, 'ICE_LSC_VFALL_PARAM:',DEFAULT= 1, RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, ICE_CNV_VFALL_PARAM, 'ICE_CNV_VFALL_PARAM:',DEFAULT= 1, RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, ANV_ICEFALL    , 'ANV_ICEFALL:'        ,DEFAULT= 1.0, RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetResource( MAPL, LS_ICEFALL     , 'LS_ICEFALL:'         ,DEFAULT= 1.0, RC=STATUS); VERIFY_(STATUS)
    else
        ! use gfdl_mp namelist parameters
    endif

    ! -----------------------------------------------------------------------------------------
    ! CLOUD OPTICS & EFFECTIVE RADII [m]
    ! -----------------------------------------------------------------------------------------
    ! LIQUID RADIUS OPTIONS (LIQ_RADII_PARAM):
    !   1 = Empirical power-law (legacy)
    !   2 = Liu & Daum empirical with dispersion (legacy)
    !   3 = Physical: Uses NNL from aerosol activation (RECOMMENDED)
    !   4+ = Morrison-Gettelman gamma closure (two-moment schemes)
    !
    ! ICE RADIUS OPTIONS (ICE_RADII_PARAM): 
    !   1 = Wyser temperature-dependent (legacy)
    !   2 = Sun temperature-dependent with hexagonal geometry (legacy)
    !   3 = Physical: Uses NNI from aerosol activation with tight bounds (RECOMMENDED)
    !   4+ = Morrison-Gettelman power-law (two-moment schemes)
    !
    ! DISPERSION FACTORS: Scale volume mean → effective radius (account for distribution width)
    ! FAC_R*: Tuning multipliers | MIN/MAX_R*: Hard bounds [m]
    ! -----------------------------------------------------------------------------------------
    call MAPL_GetResource( MAPL, LIQ_RADII_PARAM , 'LIQ_RADII_PARAM:' , DEFAULT= 3     , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, ICE_RADII_PARAM , 'ICE_RADII_PARAM:' , DEFAULT= 3     , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, FAC_RI          , 'FAC_RI:'          , DEFAULT= 1.0   , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, MIN_RI          , 'MIN_RI:'          , DEFAULT=  5.e-6, RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, MAX_RI          , 'MAX_RI:'          , DEFAULT=150.e-6, RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, FAC_RL          , 'FAC_RL:'          , DEFAULT= 1.0   , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, MIN_RL          , 'MIN_RL:'          , DEFAULT= 5.0e-6, RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, MAX_RL          , 'MAX_RL:'          , DEFAULT=60.0e-6, RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, LIQ_RAD3_DISP   , 'LIQ_RAD3_DISP:'   , DEFAULT= 1.3   , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, ICE_RAD3_DISP   , 'ICE_RAD3_DISP:'   , DEFAULT= 0.5   , RC=STATUS); VERIFY_(STATUS)

    ! -----------------------------------------------------------------------------------------
    ! GRID-SCALE EVAPORATION / SUBLIMATION EFFICIENCIES [s^-1]
    ! -----------------------------------------------------------------------------------------
    ! Controls the baseline efficiency (A_EFF) of clear-air entrainment and sub-grid evaporation
    ! when grid-mean relative humidity drops below RHCRIT. 
    !   - CCW_EVAP_EFF : Efficiency for Cloud Liquid Water.
    !   - CCI_EVAP_EFF : Efficiency for Cloud Ice.
                                 CCW_EVAP_EFF = 4.e-3
    call MAPL_GetResource( MAPL, CCW_EVAP_EFF, 'CCW_EVAP_EFF:', DEFAULT= CCW_EVAP_EFF, RC=STATUS); VERIFY_(STATUS)
                                 CCI_EVAP_EFF = 4.e-3
    call MAPL_GetResource( MAPL, CCI_EVAP_EFF, 'CCI_EVAP_EFF:', DEFAULT= CCI_EVAP_EFF, RC=STATUS); VERIFY_(STATUS)

    ! -----------------------------------------------------------------------------------------
    ! CONVECTIVE CLOUD FRACTION (CAPE THRESHOLDS) [J/kg]
    ! -----------------------------------------------------------------------------------------
    ! Diagnoses macrophysical convective area fraction derived from Convective Available Potential 
    ! Energy (CAPE). Scales linearly from 0.0 at MIN to 1.0 at MAX.
    ! CNV_FRACTION_EXP : Exponent applied to the CAPE based fraction (1.0 = linear, < 0 = inverse power).
    call MAPL_GetResource( MAPL, CNV_FRACTION_MIN, 'CNV_FRACTION_MIN:', DEFAULT=  300.0, RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, CNV_FRACTION_MAX, 'CNV_FRACTION_MAX:', DEFAULT= 2000.0, RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, CNV_FRACTION_EXP, 'CNV_FRACTION_EXP:', DEFAULT=    0.7, RC=STATUS); VERIFY_(STATUS)

    ! -----------------------------------------------------------------------------------------
    ! MACROPHYSICS & PHASE SWITCHES
    ! -----------------------------------------------------------------------------------------
    ! ICE_FRACTION_POLYNOMIAL : Selects the temperature-dependent liquid/ice partitioning curve.
    ! USE_AEROSOL_NN          : Activates aerosol coupling for nucleation.
    ! USE_BERGERON            : Activates macrophysical Wegener-Bergeron-Findeisen logic 
    !                           (e.g., modifying mixed-phase cloud fraction and phase overlap). 
    !                           Note: Microphysical WBF mass transfer is controlled separately.
    call MAPL_GetResource( MAPL, ICE_FRACTION_POLYNOMIAL, Label="ICE_FRACTION_POLYNOMIAL:",  default=RAW_MODIS_POLYNOMIAL, RC=STATUS) ; VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, USE_AEROSOL_NN , 'USE_AEROSOL_NN:'  , DEFAULT=USE_AEROSOL_NN, RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, USE_BERGERON   , 'USE_BERGERON:'    , DEFAULT=.TRUE., RC=STATUS); VERIFY_(STATUS)

    ! -----------------------------------------------------------------------------------------
    ! AEROSOL-ACTIVATED NUMBER CONCENTRATION BOUNDS
    ! -----------------------------------------------------------------------------------------
    ! Clamp limits (min/max) applied to the activated hydrometeor number concentrations
    ! returned from the aerosol activation scheme (Aer_Activation). All values are in
    ! SI number density [# m^-3]. These bounds act as physical guardrails and as the
    ! effective default when the activation scheme returns values outside a plausible range;
    ! they are exposed as resources so they can be tuned without recompilation.
    !
    ! Radiative relevance: the liquid number NN feeds the droplet effective radius via
    ! Reff ~ (rho*qc / N)^(1/3) (see LDRADIUS4), so an overly high NN_MIN_LIQ forces
    ! droplets too small over clean marine air, brightening low cloud in shortwave.
    ! The ice bounds constrain the DeMott (2010) ice-nucleus number and thus high/anvil
    ! cloud amount and OLR.
    !
    ! NN_MIN_LIQ : Minimum cloud-droplet number concentration [# m^-3].
    ! NN_MAX_LIQ : Maximum cloud-droplet number concentration [# m^-3].
    ! NN_FAC_LIQ : Global scale factor for the CCN
    !
    ! NN_MIN_ICE : Minimum ice-crystal / ice-nucleus number concentration [# m^-3].
    ! NN_MAX_ICE : Maximum ice-crystal / ice-nucleus number concentration [# m^-3].
    ! NN_FAC_ICE : Global scale factor for the CIN
    ! -----------------------------------------------------------------------------------------
    call MAPL_GetResource( MAPL, NN_MIN_LIQ , 'NN_MIN_LIQ:'  , DEFAULT=   50.0e6, RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, NN_MAX_LIQ , 'NN_MAX_LIQ:'  , DEFAULT= 1000.0e6, RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, NN_FAC_LIQ , 'NN_FAC_LIQ:'  , DEFAULT=    1.0  , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, NN_MIN_ICE , 'NN_MIN_ICE:'  , DEFAULT=    1.0e0, RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, NN_MAX_ICE , 'NN_MAX_ICE:'  , DEFAULT=   50.0e6, RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetResource( MAPL, NN_FAC_ICE , 'NN_FAC_ICE:'  , DEFAULT=    1.0  , RC=STATUS); VERIFY_(STATUS)

    if (USE_AEROSOL_NN) then
      ! NOTE: For now we hard code in .false. for use_wnet as that is only an option with MG and will be handled there
      call aer_cloud_init(use_wnet = .false.)
      call WRITE_PARALLEL ("INITIALIZED aer_cloud_init")
    endif

    ! raising PLID to 10 hPa to include polar stratospheric clouds.
    call MAPL_GetResource( MAPL, GFDL_MP_PLID    , 'GFDL_MP_PLID:'    , DEFAULT= 10.0, RC=STATUS); VERIFY_(STATUS)

end subroutine GFDL_1M_Initialize

subroutine GFDL_1M_Run (GC, IMPORT, EXPORT, CLOCK, RC)
    type(ESMF_GridComp), intent(inout) :: GC     ! Gridded component
    type(ESMF_State),    intent(inout) :: IMPORT ! Import state
    type(ESMF_State),    intent(inout) :: EXPORT ! Export state
    type(ESMF_Clock),    intent(inout) :: CLOCK  ! The clock
    integer, optional,   intent(  out) :: RC     ! Error code:

    ! Local derived type aliases

    type (MAPL_MetaComp), pointer   :: MAPL
    type (ESMF_Config  )            :: CF
    type (ESMF_State   )            :: INTERNAL
    type (ESMF_Alarm   )            :: ALARM
    type (ESMF_TimeInterval)        :: TINT
    real(ESMF_KIND_R8)              :: DT_R8
    real                            :: DT_MOIST
    logical                         :: alarm_is_ringing

    ! Internals
    real, pointer, dimension(:,:,:) :: Q, QLLS, QLCN, CLLS, CLCN, QILS, QICN, QRAIN, QSNOW, QGRAUPEL
    real, pointer, dimension(:,:,:) :: NACTL, NACTI
    ! Imports
    real, pointer, dimension(:,:,:) :: ZLE, PLE, T, U, V, W, KH
    real, pointer, dimension(:,:)   :: AREA, PHIS, FRLAND, TS, DTSX, SH, EVAP, KPBLSC
    real, pointer, dimension(:,:,:) :: SL2, SL3, QT2, QT3, W2, W3, SLQT, WQT, WQL, WSL, PDF_A
    real, pointer, dimension(:,:,:) :: WTHV2
    real, pointer, dimension(:,:,:) :: OMEGA
    ! Local
    real, allocatable, dimension(:,:,:) :: U0, V0
    real, allocatable, dimension(:,:,:) :: PLEmb, ZLE0
    real, allocatable, dimension(:,:,:) :: PLmb,  ZL0
    real, allocatable, dimension(:,:,:) :: PL
    real, allocatable, dimension(:,:,:) :: DZ, DZET, DP, MASS, iMASS
    real, allocatable, dimension(:,:,:) :: QSliq, QSice
    real, allocatable, dimension(:,:,:) :: DBZ3D
    real, allocatable, dimension(:,:,:) :: DQVDTmic, DQLDTmic, DQRDTmic, DQIDTmic, &
                                           DQSDTmic, DQGDTmic, DQADTmic, &
                                            DUDTmic,  DVDTmic,  DTDTmic, DWDTmic
    real, allocatable, dimension(:,:,:) :: QHAIL_, QGRAUPEL_
    integer, allocatable, dimension(:,:):: KLCL
    real, allocatable, dimension(:,:,:) :: TMP3D
    real, allocatable, dimension(:,:,:) :: DGQ1, DGQ2, DGQ3, DGQ4, DGQ5
    real, allocatable, dimension(:,:)   :: TMP2D
    real, allocatable, dimension(:)     :: TMP1D
    ! Exports
    real, pointer, dimension(:,:  ) :: LONS, LATS
    real, pointer, dimension(:,:,:) :: NACTR
    real, pointer, dimension(:,:  ) :: PRCP_WATER, PRCP_RAIN, PRCP_SNOW, PRCP_ICE, PRCP_GRAUPEL
    real, pointer, dimension(:,:  ) :: LS_PRCP, LS_SNR, ICE, FRZR, CNV_FRC, SRF_TYPE
    real, pointer, dimension(:,:,:) :: DQVDT_macro, DQIDT_macro, DQLDT_macro, DQADT_macro, DQRDT_macro, DQSDT_macro, DQGDT_macro
    real, pointer, dimension(:,:,:) ::  DUDT_macro,  DVDT_macro,  DTDT_macro
    real, pointer, dimension(:,:,:) :: DQVDT_micro, DQIDT_micro, DQLDT_micro, DQADT_micro, DQRDT_micro, DQSDT_micro, DQGDT_micro
    real, pointer, dimension(:,:,:) ::  DUDT_micro,  DVDT_micro,  DTDT_micro
    real, pointer, dimension(:,:,:) :: RAD_CF, RAD_QV, RAD_QL, RAD_QI, RAD_QR, RAD_QS, RAD_QG
    real, pointer, dimension(:,:,:) :: CLDREFFL, CLDREFFI
    real, pointer, dimension(:,:,:) :: EVAPC, SUBLC
    real, pointer, dimension(:,:,:) :: RHX, REV_LS, RSU_LS
    real, pointer, dimension(:,:,:) :: VFALL_ICE, VFALL_SNOW, VFALL_GRAUPEL, VFALL_RAIN
    real, pointer, dimension(:,:,:) :: PFL_LS, PFL_AN
    real, pointer, dimension(:,:,:) :: PFI_LS, PFI_AN
    real, pointer, dimension(:,:,:) :: PFR_LS, PFS_LS, PFG_LS
    real, pointer, dimension(:,:,:) :: PDFITERS
    real, pointer, dimension(:,:,:) :: RHCRIT3D
    real, pointer, dimension(:,:,:) :: CNV_PRC3 
    real, pointer, dimension(:,:)   :: EIS, LTS
    real, pointer, dimension(:,:)   :: DBZ_MAX, DBZ_1KM, DBZ_TOP, DBZ_M10C
    real, pointer, dimension(:,:,:) :: DBZ
    real, pointer, dimension(:,:,:) ::   DQVDT_FILL
    real, pointer, dimension(:,:,:) :: DQLLSDT_FILL
    real, pointer, dimension(:,:,:) :: DQLCNDT_FILL
    real, pointer, dimension(:,:,:) :: DQILSDT_FILL
    real, pointer, dimension(:,:,:) :: DQICNDT_FILL
    real, pointer, dimension(:,:,:) ::   DQRDT_FILL
    real, pointer, dimension(:,:,:) ::   DQSDT_FILL
    real, pointer, dimension(:,:,:) ::   DQGDT_FILL
    real, pointer, dimension(:,:,:) :: DQLLSDT_macro, DQLCNDT_macro, DQILSDT_macro, DQICNDT_macro, DQALSDT_macro, DQACNDT_macro
    real, pointer, dimension(:,:,:) :: DQLLSDT_micro, DQLCNDT_micro, DQILSDT_micro, DQICNDT_micro, DQALSDT_micro, DQACNDT_micro
    real, pointer, dimension(:,:)   :: EISFAC2D, RHCMIN2D, RHCFRE2D, RHCTURN2D
    real, pointer, dimension(:,:,:) :: DQLDT_praut, DQLDT_pracw, DQLDT_pinst, DQLDT_pevap, DQLDT_pcond
    real, pointer, dimension(:,:,:) :: PTR3D
    real, pointer, dimension(:,:  ) :: PTR2D

    ! Local variables
    real    :: tmp_val, rand1
    real    :: w_unst, w_stab, rhc_unst, rhc_stab
    real    :: ALPHA, RHCRIT
    real    :: qv_pre
    real, pointer, dimension(:,:,:) :: DQLDTTRB, DQIDTTRB
    real    :: fraction_hail

    real :: rhc_base, rhc_blend_ref
    real, allocatable :: facEIS_2d(:,:)
    real, allocatable :: minrhcrit_2d(:,:), turnrhcrit_2d(:,:), min_rh_free_2d(:,:)
    real, allocatable :: qg_col(:), qh_col(:), prs_col(:), dbz_col(:)

    integer :: IM,JM,LM
    integer :: I, J, L
    type( ESMF_VM ) :: VMG

    call ESMF_GridCompGet( GC, VM=VMG, CONFIG=CF, RC=STATUS )
    VERIFY_(STATUS)

    ! Get my internal MAPL_Generic state
    !-----------------------------------

    call MAPL_GetObjectFromGC ( GC, MAPL, RC=STATUS)
    VERIFY_(STATUS)

    call MAPL_TimerOn (MAPL,"--GFDL_1M",RC=STATUS); VERIFY_(STATUS)

    ! Get parameters from generic state.
    !-----------------------------------

    call MAPL_Get( MAPL, IM=IM, JM=JM, LM=LM,   &
         LATS     = LATS,              & ! These are in radians
         LONS     = LONS,              & ! These are in radians
         RUNALARM = ALARM,             &
         CF       = CF,                &
         INTERNAL_ESMF_STATE=INTERNAL, &
         RC=STATUS )
    VERIFY_(STATUS)

    call ESMF_AlarmGet(ALARM, RingInterval=TINT, RC=STATUS); VERIFY_(STATUS)
    call ESMF_TimeIntervalGet(TINT,   S_R8=DT_R8,RC=STATUS); VERIFY_(STATUS)
    DT_MOIST = DT_R8

    if (USE_PYMOIST_GFDL1M) then
      call MAPL_pybridge_gcrun_with_internal( "pyMoist.fortran.param_interfaces.microphysics.GFDL1M_interface", MAPL, IMPORT, EXPORT, INTERNAL )
    else

    call MAPL_GetPointer(INTERNAL, Q,        'Q'       , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QRAIN,    'QRAIN'   , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QSNOW,    'QSNOW'   , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QGRAUPEL, 'QGRAUPEL', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QLLS,     'QLLS'    , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QLCN,     'QLCN'    , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, CLCN,     'CLCN'    , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, CLLS,     'CLLS'    , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QILS,     'QILS'    , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, QICN,     'QICN'    , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, NACTL,    'NACTL'   , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(INTERNAL, NACTI,    'NACTI'   , RC=STATUS); VERIFY_(STATUS)

    ! Import State
    call MAPL_GetPointer(IMPORT, AREA,    'AREA'    , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, DQLDTTRB, 'DQLDTTRB', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, DQIDTTRB, 'DQIDTTRB', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, ZLE,     'ZLE'     , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, PLE,     'PLE'     , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, T,       'T'       , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, U,       'U'       , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, V,       'V'       , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, W,       'W'       , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, FRLAND,  'FRLAND'  , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, KH,      'KH'      , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, PDF_A,   'PDF_A'   , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, W2,      'W2'      , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, W3,      'W3'      , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, WQT,     'WQT'     , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, WSL,     'WSL'     , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, SL2,     'SL2'     , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, SL3,     'SL3'     , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, QT2,     'QT2'     , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, QT3,     'QT3'     , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, SLQT,    'SLQT'    , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, TS,      'TS'      , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, KPBLSC,  'KPBL_SC' , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, SH,      'SH'      , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, EVAP,    'EVAP'    , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, OMEGA,   'OMEGA'   , RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(IMPORT, PHIS,    'PHIS'    , RC=STATUS); VERIFY_(STATUS)

    ! Allocatables
     ! Edge variables
    ALLOCATE ( ZLE0 (IM,JM,0:LM) )
    ALLOCATE ( PLEmb(IM,JM,0:LM) )
     ! Layer variables
    ALLOCATE ( U0   (IM,JM,LM  ) )
    ALLOCATE ( V0   (IM,JM,LM  ) )
    ALLOCATE ( ZL0  (IM,JM,LM  ) )
    ALLOCATE ( PLmb (IM,JM,LM  ) )
    ALLOCATE ( PL   (IM,JM,LM  ) )
    ALLOCATE ( DZET (IM,JM,LM  ) )
    ALLOCATE ( DZ   (IM,JM,LM  ) )
    ALLOCATE ( DP   (IM,JM,LM  ) )
    ALLOCATE ( MASS (IM,JM,LM  ) )
    ALLOCATE ( iMASS(IM,JM,LM  ) )
    ALLOCATE ( QSliq(IM,JM,LM  ) )
    ALLOCATE ( QSice(IM,JM,LM  ) )
    ALLOCATE ( DBZ3D(IM,JM,LM  ) )
    ALLOCATE ( TMP3D(IM,JM,LM  ) )
     ! Local tendencies
    ALLOCATE ( DQVDTmic(IM,JM,LM  ) )
    ALLOCATE ( DQLDTmic(IM,JM,LM  ) )
    ALLOCATE ( DGQ1(IM,JM,LM), DGQ2(IM,JM,LM), DGQ3(IM,JM,LM), DGQ4(IM,JM,LM), DGQ5(IM,JM,LM) )
    ALLOCATE ( DQIDTmic(IM,JM,LM  ) )
    ALLOCATE ( DQRDTmic(IM,JM,LM  ) )
    ALLOCATE ( DQSDTmic(IM,JM,LM  ) )
    ALLOCATE ( DQGDTmic(IM,JM,LM  ) )
    ALLOCATE ( DQADTmic(IM,JM,LM  ) )
    ALLOCATE (  DUDTmic(IM,JM,LM  ) )
    ALLOCATE (  DVDTmic(IM,JM,LM  ) )
    ALLOCATE (  DTDTmic(IM,JM,LM  ) )
    ALLOCATE (  DWDTmic(IM,JM,LM  ) )      
     ! 2D Variables
    ALLOCATE ( TMP2D        (IM,JM) )
     ! 1D Variables
    ALLOCATE ( TMP1D   (      LM  ) )   

    ! Initialize to clear DBZ
    DBZ3D = -30.0

    ! Derived States
    PLEmb    =  PLE*.01
    PLmb     = 0.5*(PLEmb(:,:,0:LM-1) + PLEmb(:,:,1:LM))
    PL       = 100.0*PLmb
    DO L=0,LM
       ZLE0(:,:,L)= ZLE(:,:,L) - ZLE(:,:,LM)   ! Edge Height (m) above the surface
    END DO
    ZL0      = 0.5*(ZLE0(:,:,0:LM-1) + ZLE0(:,:,1:LM) ) ! Layer Height (m) above the surface
    DZET     =     (ZLE0(:,:,0:LM-1) - ZLE0(:,:,1:LM) ) ! Layer thickness (m)
    QSliq    = GEOS_QsatLQU(T, PL)
    QSice    = GEOS_QsatICE(T, PL)
    DP       = ( PLE(:,:,1:LM)-PLE(:,:,0:LM-1) )
    MASS     = DP/MAPL_GRAV
    iMASS    = 1.0/MASS
    U0       = U
    V0       = V
    KLCL     = FIND_KLCL( T, Q, PLmb, IM, JM, LM )
    if (GFDL_MP_PLID > 0.0) then
        KLID = LM
        do L = 1, LM
           if (minval(PLmb(:,:,L)) >= GFDL_MP_PLID) then
              KLID = L
              exit
           endif
        end do
    else
        KLID = 1
    endif
    if (.not. KLID_REPORTED) then
        KLID_REPORTED = .true.
        if (MAPL_AM_I_ROOT()) print '(A,I4,A,F8.2,A)', ' CONFIG: GFDL-MP top limit KLID =', KLID, '  (GFDL_MP_PLID =', GFDL_MP_PLID, ' hPa)'
    endif

    ! Export and/or scratch Variable
    call MAPL_GetPointer(EXPORT, RAD_CF,   'FCLD', ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, RAD_QV,   'QV'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, RAD_QL,   'QL'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, RAD_QI,   'QI'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, RAD_QR,   'QR'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, RAD_QS,   'QS'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, RAD_QG,   'QG'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, CLDREFFL, 'RL'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, CLDREFFI, 'RI'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    ! This export MUST have been filled in the GridComp
    call MAPL_GetPointer(EXPORT, CNV_FRC,      'CNV_FRC'      , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, SRF_TYPE,     'SRF_TYPE'     , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    ! Exports  required below
    call MAPL_GetPointer(EXPORT, EVAPC,        'EVAPC'        , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, SUBLC,        'SUBLC'        , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, PRCP_WATER,   'PRCP_WATER'   , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, PRCP_RAIN,    'PRCP_RAIN'    , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, PRCP_SNOW,    'PRCP_SNOW'    , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, PRCP_ICE,     'PRCP_ICE'     , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, PRCP_GRAUPEL, 'PRCP_GRAUPEL' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    ! Exports to be filled
    call MAPL_GetPointer(EXPORT, LS_PRCP,  'LS_PRCP' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, LS_SNR,   'LS_SNR'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, ICE,      'ICE'     , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, FRZR,     'FRZR'    , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, RHX   ,   'RHX'     , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, REV_LS,   'REV_LS'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, RSU_LS,   'RSU_LS'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, PFL_AN,   'PFL_AN'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, PFL_LS,   'PFL_LS'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, PFI_AN,   'PFI_AN'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, PFI_LS,   'PFI_LS'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, PFR_LS,   'PFR_LS'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, PFS_LS,   'PFS_LS'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, PFG_LS,   'PFG_LS'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, WTHV2,    'WTHV2'   , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, WQL,      'WQL'     , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, PDFITERS, 'PDFITERS', ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, VFALL_ICE,     'VFALL_ICE'    , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, VFALL_SNOW,    'VFALL_SNOW'   , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, VFALL_GRAUPEL, 'VFALL_GRAUPEL', ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, VFALL_RAIN,    'VFALL_RAIN'   , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    ! Unused Exports (forced to 0.0)
    call MAPL_GetPointer(EXPORT, PTR2D,  'CN_PRCP'   , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS); PTR2D=0.0
    call MAPL_GetPointer(EXPORT, PTR2D,  'AN_PRCP'   , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS); PTR2D=0.0
    call MAPL_GetPointer(EXPORT, PTR2D,  'SC_PRCP'   , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS); PTR2D=0.0
    call MAPL_GetPointer(EXPORT, PTR2D,  'CN_SNR'    , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS); PTR2D=0.0
    call MAPL_GetPointer(EXPORT, PTR2D,  'AN_SNR'    , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS); PTR2D=0.0
    call MAPL_GetPointer(EXPORT, PTR2D,  'SC_SNR'    , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS); PTR2D=0.0
    ! Lower tropospheric stability and estimated inversion strength from MoistGC
    call MAPL_GetPointer(EXPORT, LTS,   'LTS'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, EIS,   'EIS'  , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)


    if (DEBUG_TQ_ERRORS) then
         do L = 1, LM
      do J=1,JM
         do I=1,IM
             if (  (       T(I,J,L) > 333.0) .OR. (       T(I,J,L) /=        T(I,J,L)) .OR. &
                   (       Q(I,J,L) < 0.0  ) .OR. (       Q(I,J,L) /=        Q(I,J,L)) .OR. &
                   (    QLLS(I,J,L) < 0.0  ) .OR. (    QLLS(I,J,L) /=     QLLS(I,J,L)) .OR. &
                   (    QLCN(I,J,L) < 0.0  ) .OR. (    QLCN(I,J,L) /=     QLCN(I,J,L)) .OR. &
                   (    QILS(I,J,L) < 0.0  ) .OR. (    QILS(I,J,L) /=     QILS(I,J,L)) .OR. &
                   (    QICN(I,J,L) < 0.0  ) .OR. (    QICN(I,J,L) /=     QICN(I,J,L)) .OR. &
                   (   QRAIN(I,J,L) < 0.0  ) .OR. (   QRAIN(I,J,L) /=    QRAIN(I,J,L)) .OR. &
                   (   QSNOW(I,J,L) < 0.0  ) .OR. (   QSNOW(I,J,L) /=    QSNOW(I,J,L)) .OR. &
                   (QGRAUPEL(I,J,L) < 0.0  ) .OR. (QGRAUPEL(I,J,L) /= QGRAUPEL(I,J,L)) ) then 
                 print *, "T or Q  spike detected : ", T(I,J,L)
                 print *, "    On Entry to GFDL   : "
                 print *, "  Latitude       =", LATS(I,J)*180.0/MAPL_PI
                 print *, "  Longitude      =", LONS(I,J)*180.0/MAPL_PI
                 print *, "  Pressure (mb)  =", PLmb(I,J,L)
                 print *, "                        CLLS=",   CLLS(I,J,L), "   CLCN=",    CLCN(I,J,L)
                 print *, "    QV=",   Q(I,J,L), " QLLS=",   QLLS(I,J,L), "   QLCN=",    QLCN(I,J,L)
                 print *, "                        QILS=",   QILS(I,J,L), "   QICN=",    QICN(I,J,L)
                 print *, "    QR=", QRAIN(I,J,L), "   QS=",  QSNOW(I,J,L), "     QG=", QGRAUPEL(I,J,L)
               endif
             enddo
         end do
      end do
    endif

    call MAPL_TimerOn(MAPL,"---CLDMACRO",RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT, DQVDT_macro, 'DQVDT_macro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT, DQIDT_macro, 'DQIDT_macro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT, DQLDT_macro, 'DQLDT_macro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT, DQADT_macro, 'DQADT_macro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT, DQRDT_macro, 'DQRDT_macro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT, DQSDT_macro, 'DQSDT_macro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT, DQGDT_macro, 'DQGDT_macro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT,  DUDT_macro,  'DUDT_macro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT,  DVDT_macro,  'DVDT_macro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT,  DTDT_macro,  'DTDT_macro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)

      !$OMP parallel do default(none) &
      !$OMP shared(LM, JM, IM, DUDT_macro, DVDT_macro, DTDT_macro, DQVDT_macro, &
      !$OMP        DQLDT_macro, DQIDT_macro, DQADT_macro, DQRDT_macro, DQSDT_macro, &
      !$OMP        DQGDT_macro, U, V, T, Q, QLCN, QLLS, QICN, QILS, CLCN, CLLS, &
      !$OMP        QRAIN, QSNOW, QGRAUPEL, EVAPC, SUBLC, PDFITERS, RHX) &
      !$OMP private(I, J, L)
      do L = 1, LM
         do J = 1, JM
            do I = 1, IM
               DUDT_macro(I,J,L) = U(I,J,L)
               DVDT_macro(I,J,L) = V(I,J,L)
               DTDT_macro(I,J,L) = T(I,J,L)
               DQVDT_macro(I,J,L) = Q(I,J,L)
               DQLDT_macro(I,J,L) = QLCN(I,J,L) + QLLS(I,J,L)
               DQIDT_macro(I,J,L) = QICN(I,J,L) + QILS(I,J,L)
               DQADT_macro(I,J,L) = CLCN(I,J,L) + CLLS(I,J,L)
               DQRDT_macro(I,J,L) = QRAIN(I,J,L)
               DQSDT_macro(I,J,L) = QSNOW(I,J,L)
               DQGDT_macro(I,J,L) = QGRAUPEL(I,J,L)
               ! Clear exports
               EVAPC(I,J,L) = 0.0
               SUBLC(I,J,L) = 0.0
               PDFITERS(I,J,L) = 0.0
               RHX(I,J,L) = 0.0
            enddo
         enddo
      enddo

      call MAPL_GetPointer(EXPORT, DQLLSDT_macro, 'DQLLSDT_macro', RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT, DQLCNDT_macro, 'DQLCNDT_macro', RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT, DQILSDT_macro, 'DQILSDT_macro', RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT, DQICNDT_macro, 'DQICNDT_macro', RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT, DQALSDT_macro, 'DQALSDT_macro', RC=STATUS); VERIFY_(STATUS)
      call MAPL_GetPointer(EXPORT, DQACNDT_macro, 'DQACNDT_macro', RC=STATUS); VERIFY_(STATUS)
      !$OMP parallel do default(none) &
      !$OMP shared(LM, JM, IM, QLCN, QLLS, QICN, QILS, CLCN, CLLS, &
      !$OMP        DQLLSDT_macro, DQLCNDT_macro, DQILSDT_macro, DQICNDT_macro, DQALSDT_macro, DQACNDT_macro) &
      !$OMP private(I, J, L)
      do L = 1, LM
         do J = 1, JM
            do I = 1, IM
               if (associated(DQLLSDT_macro)) DQLLSDT_macro(I,J,L) = QLLS(I,J,L)
               if (associated(DQLCNDT_macro)) DQLCNDT_macro(I,J,L) = QLCN(I,J,L)
               if (associated(DQILSDT_macro)) DQILSDT_macro(I,J,L) = QILS(I,J,L)
               if (associated(DQICNDT_macro)) DQICNDT_macro(I,J,L) = QICN(I,J,L)
               if (associated(DQALSDT_macro)) DQALSDT_macro(I,J,L) = CLLS(I,J,L)
               if (associated(DQACNDT_macro)) DQACNDT_macro(I,J,L) = CLCN(I,J,L)
            enddo
         enddo
      enddo

      ! Include shallow precip condensates if present
        call MAPL_GetPointer(EXPORT, PTR3D,  'SHLW_PRC3', ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
        if (associated(PTR3D)) then
          !$OMP parallel do default(none) &
          !$OMP shared(LM, JM, IM, QRAIN, PTR3D, DT_MOIST) &
          !$OMP private(I, J, L)
          do L = 1, LM
             do J = 1, JM
                do I = 1, IM
                   QRAIN(I,J,L) = QRAIN(I,J,L) + PTR3D(I,J,L) * DT_MOIST
                enddo
             enddo
          enddo
        endif
        
        call MAPL_GetPointer(EXPORT, PTR3D,  'SHLW_SNO3', ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
        if (associated(PTR3D)) then 
          !$OMP parallel do default(none) &
          !$OMP shared(LM, JM, IM, QSNOW, PTR3D, DT_MOIST) &
          !$OMP private(I, J, L)
          do L = 1, LM
             do J = 1, JM
                do I = 1, IM
                   QSNOW(I,J,L) = QSNOW(I,J,L) + PTR3D(I,J,L) * DT_MOIST
                enddo
             enddo
          enddo
        endif

        ! -----------------------------------------------------------------
        ! Precalculate 2D arrays (Hoisted out of the L loop)
        ! -----------------------------------------------------------------
        if (LUGH_CLD) then
          allocate(facEIS_2d(IM,JM))

          !$OMP parallel do default(none) &
          !$OMP shared(IM, JM, EIS, SRF_TYPE, facEIS_2d) &
          !$OMP private(I, J)
          do J=1,JM
            do I=1,IM
              facEIS_2d(I,J) = get_fac_eis(EIS(I,J),SRF_TYPE(I,J))
            enddo
          enddo

          ! RHCRIT diagnostics: EIS factor, trough RHCRIT, trough floor, transition pressure
          call MAPL_GetPointer(EXPORT, EISFAC2D , 'EISFAC' , RC=STATUS); VERIFY_(STATUS)
          call MAPL_GetPointer(EXPORT, RHCMIN2D , 'RHCMIN' , RC=STATUS); VERIFY_(STATUS)
          call MAPL_GetPointer(EXPORT, RHCFRE2D , 'RHCFRE' , RC=STATUS); VERIFY_(STATUS)
          call MAPL_GetPointer(EXPORT, RHCTURN2D, 'RHCTURN', RC=STATUS); VERIFY_(STATUS)
          if (associated(EISFAC2D )) EISFAC2D  = facEIS_2d
          if (associated(RHCMIN2D )) RHCMIN2D  = (1.0 - facEIS_2d) * RHC_UNST_TOP  + facEIS_2d * RHC_STAB_TOP
          if (associated(RHCFRE2D )) RHCFRE2D  = (1.0 - facEIS_2d) * RHC_UNST_TOP  + facEIS_2d * RHC_STAB_TOP
          if (associated(RHCTURN2D)) RHCTURN2D = (1.0 - facEIS_2d) * RHC_UNST_PMID + facEIS_2d * RHC_STAB_PMID
        else
          allocate(facEIS_2d(IM,JM), minrhcrit_2d(IM,JM), turnrhcrit_2d(IM,JM))
          allocate(min_rh_free_2d(IM,JM))

          !$OMP parallel do default(none) &
          !$OMP shared(IM, JM, EIS, SRF_TYPE, MIN_RH_UNSTABLE, MIN_RH_STABLE, &
          !$OMP        TURNRHCRIT_SFC, ZL0, KPBLSC, facEIS_2d, minrhcrit_2d, &
          !$OMP        turnrhcrit_2d, min_rh_free_2d, MIN_RH_FREE) &
          !$OMP private(I, J)
          do J=1,JM
            do I=1,IM
              facEIS_2d(I,J) = get_fac_eis(EIS(I,J),SRF_TYPE(I,J))
              minrhcrit_2d(I,J) = MIN_RH_UNSTABLE*(1.0-facEIS_2d(I,J)) + MIN_RH_STABLE*facEIS_2d(I,J)
              minrhcrit_2d(I,J) = max(0.7, minrhcrit_2d(I,J))

              min_rh_free_2d(I,J) = MIN(minrhcrit_2d(I,J), MIN_RH_FREE)

              if (TURNRHCRIT_SFC <= 0.0) then
                turnrhcrit_2d(I,J) = ZL0(I, J, NINT(KPBLSC(I,J)))
              else
                turnrhcrit_2d(I,J) = TURNRHCRIT_SFC
              endif
            enddo
          enddo
        endif

       ! evap/subl/pdf
        call MAPL_GetPointer(EXPORT, RHCRIT3D,  'RHCRIT', ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
         
       !$OMP parallel do default(none) &
       !$OMP shared(LUGH_CLD, LM, JM, IM, Q, T, QLLS, QILS, CLLS, QLCN, QICN, CLCN, KLID, &
       !$OMP        facEIS_2d, minrhcrit_2d, turnrhcrit_2d, min_rh_free_2d, &
       !$OMP        PLmb, ZL0, AREA, RHCRIT3D, &
       !$OMP        RHC_MAX, RHC_UNST_SFC, RHC_UNST_TOP, RHC_UNST_PMID, RHC_UNST_PWID, &
       !$OMP        RHC_STAB_SFC, RHC_STAB_TOP, RHC_STAB_PMID, RHC_STAB_PWID, &
       !$OMP        TURNRHCRIT_TOP, MAX_RH_CRIT, &
       !$OMP        DT_MOIST, PDFSHAPE, CNV_FRC, SRF_TYPE, NACTL, &
       !$OMP        NACTI, WSL, WQT, SL2, QT2, SLQT, W3, W2, QT3, SL3, PDF_A, PDFITERS, &
       !$OMP        WTHV2, WQL, USE_BERGERON, RHX, LMELTFRZ_CLDMACRO, CCW_EVAP_EFF, &
       !$OMP        EVAPC, CCI_EVAP_EFF, SUBLC, QSliq, QSice, &
       !$OMP        DQLDTTRB, DQIDTTRB) &
       !$OMP private(L, J, I, rhc_base, rhc_blend_ref, RHCRIT, ALPHA, qv_pre)
       do L=1,LM
         do J=1,JM
           do I=1,IM
             call FIX_UP_CLOUDS( Q(I,J,L), T(I,J,L), QLLS(I,J,L), QILS(I,J,L), CLLS(I,J,L), &
                                 QLCN(I,J,L), QICN(I,J,L), CLCN(I,J,L), &
                                 REMOVE_CLOUDS=(L < KLID) )
  
             if (LUGH_CLD) then
               call calc_rhcrit_lugh(facEIS_2d(I,J), PLmb(I,J,L), rhc_base)
               rhc_blend_ref = RHC_MAX
             else
               call calc_rhcrit_height(facEIS_2d(I,J), minrhcrit_2d(I,J), turnrhcrit_2d(I,J), &
                                       min_rh_free_2d(I,J), ZL0(I,J,L), rhc_base)
               rhc_blend_ref = MAX_RH_CRIT
             endif
  
             ! Scale-Aware Blending for RHCRIT (single copy)
             RHCRIT = rhc_blend_ref + (rhc_base - rhc_blend_ref) * SQRT(SQRT(AREA(I,J)/1.e10))

           ! fill RHCRIT export
             ALPHA = max(0.0, min(0.3, (1.0-RHCRIT)))
             if (associated(RHCRIT3D)) RHCRIT3D(I,J,L) = 1.0-ALPHA

           ! Do CLOUD MACRO below the pressure lid
             if (L >= KLID) then
           ! Put condensates in touch with the PDF
             call hystpdf_wbf( &
                      DT_MOIST       , &
                      ALPHA          , &
                      PDFSHAPE       , &
                      CNV_FRC(I,J)   , &
                      SRF_TYPE(I,J)  , &
                      PLmb(I,J,L)    , &
                      ZL0(I,J,L)     , &
                      Q(I,J,L)       , &
                      QLLS(I,J,L)    , &
                      QLCN(I,J,L)    , &
                      QILS(I,J,L)    , &
                      QICN(I,J,L)    , &
                      T(I,J,L)       , &
                      CLLS(I,J,L)    , &
                      CLCN(I,J,L)    , &
                      NACTL(I,J,L)   , &
                      NACTI(I,J,L)   , &
                      WSL(I,J,L)     , &
                      WQT(I,J,L)     , &
                      SL2(I,J,L)     , &
                      QT2(I,J,L)     , &
                      SLQT(I,J,L)    , &
                      W3(I,J,L)      , &
                      W2(I,J,L)      , &
                      QT3(I,J,L)     , &
                      SL3(I,J,L)     , &
                      PDF_A(I,J,L)   , &
                      PDFITERS(I,J,L), &
                      WTHV2(I,J,L)   , &
                      WQL(I,J,L)     , &
                      .false.        , &
                      USE_BERGERON)
             RHX(I,J,L) = Q(I,J,L)/GEOS_QSAT( T(I,J,L), PLmb(I,J,L) )
             if (LMELTFRZ_CLDMACRO) then
           ! meltfrz new condensates
             call MELTFRZ ( DT_MOIST     , &
                            CNV_FRC(I,J) , &
                            SRF_TYPE(I,J), &
                            T(I,J,L)     , &
                            QLCN(I,J,L)  , &
                            QICN(I,J,L) )
             endif
           ! evaporation for CN
             if (CCW_EVAP_EFF > 0.0) then ! else evap done inside GFDL
             EVAPC(I,J,L) = Q(I,J,L)
             call EVAP3 (         &
                  DT_MOIST      , &
                  CCW_EVAP_EFF  , &
               RHCRIT3D(I,J,L)  , &
                   PLmb(I,J,L)  , &
                      T(I,J,L)  , &
                      Q(I,J,L)  , &
                   QLCN(I,J,L)  , &
                   QICN(I,J,L)  , &
                   CLCN(I,J,L)  , &
                  NACTL(I,J,L)  , &
                  NACTI(I,J,L)  , &
                  QSliq(I,J,L)  , &
                CNV_FRC(I,J)    )
             EVAPC(I,J,L) = ( Q(I,J,L) - EVAPC(I,J,L) ) / DT_MOIST
             endif
           ! sublimation for CN
             if (CCI_EVAP_EFF > 0.0) then ! else subl done inside GFDL
             SUBLC(I,J,L) = Q(I,J,L)
             call SUBL3 (        &
                  DT_MOIST      , &
                  CCI_EVAP_EFF  , &
               RHCRIT3D(I,J,L)  , &
                   PLmb(I,J,L)  , &
                      T(I,J,L)  , &
                      Q(I,J,L)  , &
                   QLCN(I,J,L)  , &
                   QICN(I,J,L)  , &
                   CLCN(I,J,L)  , &
                  NACTL(I,J,L)  , &
                  NACTI(I,J,L)  , &
                  QSice(I,J,L)  , &
                CNV_FRC(I,J)    )
             SUBLC(I,J,L) = ( Q(I,J,L) - SUBLC(I,J,L) ) / DT_MOIST
             endif
             endif
           ! cleanup clouds after cldmacro
             call FIX_UP_CLOUDS( Q(I,J,L), T(I,J,L), QLLS(I,J,L), QILS(I,J,L), CLLS(I,J,L), &
                                                     QLCN(I,J,L), QICN(I,J,L), CLCN(I,J,L), & 
                                                     REMOVE_CLOUDS=(L < KLID) )
           end do ! IM loop
         end do ! JM loop
       end do ! LM loop

        ! Clean up memory allocations
        deallocate(facEIS_2d)

! Get fill negative export pointers if requested
! ----------------------------------------------                      
    call MAPL_GetPointer(EXPORT,   DQVDT_FILL,   'DQVDT_FILL_CLDMACRO', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQLLSDT_FILL, 'DQLLSDT_FILL_CLDMACRO', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQLCNDT_FILL, 'DQLCNDT_FILL_CLDMACRO', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQILSDT_FILL, 'DQILSDT_FILL_CLDMACRO', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQICNDT_FILL, 'DQICNDT_FILL_CLDMACRO', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT,   DQRDT_FILL,   'DQRDT_FILL_CLDMACRO', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT,   DQSDT_FILL,   'DQSDT_FILL_CLDMACRO', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT,   DQGDT_FILL,   'DQGDT_FILL_CLDMACRO', RC=STATUS); VERIFY_(STATUS)
! Cleanup negative water species
! ------------------------------
    call FILLQ2ZERO( Q       , MASS, DT=DT_MOIST, DQDT=  DQVDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)
    call FILLQ2ZERO( QLLS    , MASS, DT=DT_MOIST, DQDT=DQLLSDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)
    call FILLQ2ZERO( QLCN    , MASS, DT=DT_MOIST, DQDT=DQLCNDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)
    call FILLQ2ZERO( QILS    , MASS, DT=DT_MOIST, DQDT=DQILSDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)
    call FILLQ2ZERO( QICN    , MASS, DT=DT_MOIST, DQDT=DQICNDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)
    call FILLQ2ZERO( QRAIN   , MASS, DT=DT_MOIST, DQDT=  DQRDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)  
    call FILLQ2ZERO( QSNOW   , MASS, DT=DT_MOIST, DQDT=  DQSDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)  
    call FILLQ2ZERO( QGRAUPEL, MASS, DT=DT_MOIST, DQDT=  DQGDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)  

    ! Update macrophysics tendencies
    !$OMP parallel do default(none) &
    !$OMP shared(LM, JM, IM, DUDT_macro, DVDT_macro, DTDT_macro, DQVDT_macro, &
    !$OMP        DQLDT_macro, DQIDT_macro, DQADT_macro, DQRDT_macro, DQSDT_macro, &
    !$OMP        DQGDT_macro, U, V, T, Q, QLCN, QLLS, QICN, QILS, CLCN, CLLS, &
    !$OMP        QRAIN, QSNOW, QGRAUPEL, DT_MOIST) &
    !$OMP private(I, J, L)
    do L = 1, LM
       do J = 1, JM
          do I = 1, IM
             DUDT_macro(I,J,L)  = (U(I,J,L)         - DUDT_macro(I,J,L))  / DT_MOIST
             DVDT_macro(I,J,L)  = (V(I,J,L)         - DVDT_macro(I,J,L))  / DT_MOIST
             DTDT_macro(I,J,L)  = (T(I,J,L)         - DTDT_macro(I,J,L))  / DT_MOIST
             DQVDT_macro(I,J,L) = (Q(I,J,L)         - DQVDT_macro(I,J,L)) / DT_MOIST
             DQLDT_macro(I,J,L) = ((QLCN(I,J,L) + QLLS(I,J,L)) - DQLDT_macro(I,J,L)) / DT_MOIST
             DQIDT_macro(I,J,L) = ((QICN(I,J,L) + QILS(I,J,L)) - DQIDT_macro(I,J,L)) / DT_MOIST
             DQADT_macro(I,J,L) = ((CLCN(I,J,L) + CLLS(I,J,L)) - DQADT_macro(I,J,L)) / DT_MOIST
             DQRDT_macro(I,J,L) = (QRAIN(I,J,L)     - DQRDT_macro(I,J,L)) / DT_MOIST
             DQSDT_macro(I,J,L) = (QSNOW(I,J,L)     - DQSDT_macro(I,J,L)) / DT_MOIST
             DQGDT_macro(I,J,L) = (QGRAUPEL(I,J,L)  - DQGDT_macro(I,J,L)) / DT_MOIST
          enddo
       enddo
    enddo
    !$OMP parallel do default(none) &
    !$OMP shared(LM, JM, IM, QLCN, QLLS, QICN, QILS, CLCN, CLLS, DT_MOIST, &
    !$OMP        DQLLSDT_macro, DQLCNDT_macro, DQILSDT_macro, DQICNDT_macro, DQALSDT_macro, DQACNDT_macro) &
    !$OMP private(I, J, L)
    do L = 1, LM
       do J = 1, JM
          do I = 1, IM
             if (associated(DQLLSDT_macro)) DQLLSDT_macro(I,J,L) = (QLLS(I,J,L) - DQLLSDT_macro(I,J,L)) / DT_MOIST
             if (associated(DQLCNDT_macro)) DQLCNDT_macro(I,J,L) = (QLCN(I,J,L) - DQLCNDT_macro(I,J,L)) / DT_MOIST
             if (associated(DQILSDT_macro)) DQILSDT_macro(I,J,L) = (QILS(I,J,L) - DQILSDT_macro(I,J,L)) / DT_MOIST
             if (associated(DQICNDT_macro)) DQICNDT_macro(I,J,L) = (QICN(I,J,L) - DQICNDT_macro(I,J,L)) / DT_MOIST
             if (associated(DQALSDT_macro)) DQALSDT_macro(I,J,L) = (CLLS(I,J,L) - DQALSDT_macro(I,J,L)) / DT_MOIST
             if (associated(DQACNDT_macro)) DQACNDT_macro(I,J,L) = (CLCN(I,J,L) - DQACNDT_macro(I,J,L)) / DT_MOIST
          enddo
       enddo
    enddo
    call MAPL_TimerOff(MAPL,"---CLDMACRO",RC=STATUS); VERIFY_(STATUS)

    if (DEBUG_TQ_ERRORS) then
         do L = 1, LM
           do J = 1, JM
             do I = 1, IM
             if (  (       T(I,J,L) > 333.0) .OR. (       T(I,J,L) /=        T(I,J,L)) .OR. &
                   (       Q(I,J,L) < 0.0  ) .OR. (       Q(I,J,L) /=        Q(I,J,L)) .OR. &
                   (    QLLS(I,J,L) < 0.0  ) .OR. (    QLLS(I,J,L) /=     QLLS(I,J,L)) .OR. &
                   (    QLCN(I,J,L) < 0.0  ) .OR. (    QLCN(I,J,L) /=     QLCN(I,J,L)) .OR. &
                   (    QILS(I,J,L) < 0.0  ) .OR. (    QILS(I,J,L) /=     QILS(I,J,L)) .OR. &
                   (    QICN(I,J,L) < 0.0  ) .OR. (    QICN(I,J,L) /=     QICN(I,J,L)) .OR. &
                   (   QRAIN(I,J,L) < 0.0  ) .OR. (   QRAIN(I,J,L) /=    QRAIN(I,J,L)) .OR. &
                   (   QSNOW(I,J,L) < 0.0  ) .OR. (   QSNOW(I,J,L) /=    QSNOW(I,J,L)) .OR. &
                   (QGRAUPEL(I,J,L) < 0.0  ) .OR. (QGRAUPEL(I,J,L) /= QGRAUPEL(I,J,L)) ) then
                 print *, "T or Q  spike detected : ", T(I,J,L)
                 print *, "    GFDL DTDT_macro Temp Increment : ", DTDT_macro(I,J,L) * DT_MOIST
                 print *, "  Latitude       =", LATS(I,J)*180.0/MAPL_PI
                 print *, "  Longitude      =", LONS(I,J)*180.0/MAPL_PI
                 print *, "  Pressure (mb)  =", PLmb(I,J,L)
                 print *, "                        CLLS=",   CLLS(I,J,L), "   CLCN=",    CLCN(I,J,L)
                 print *, "    QV=",   Q(I,J,L), " QLLS=",   QLLS(I,J,L), "   QLCN=",    QLCN(I,J,L)
                 print *, "                        QILS=",   QILS(I,J,L), "   QICN=",    QICN(I,J,L)
                 print *, "    QR=", QRAIN(I,J,L), "   QS=",  QSNOW(I,J,L), "     QG=", QGRAUPEL(I,J,L)               
               endif
             enddo
           enddo
         enddo
    endif

    call MAPL_TimerOn(MAPL,"---CLDMICRO",RC=STATUS); VERIFY_(STATUS)
    ! Zero-out microphysics tendencies
    call MAPL_GetPointer(EXPORT, DQVDT_micro, 'DQVDT_micro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQIDT_micro, 'DQIDT_micro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQLDT_micro, 'DQLDT_micro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQADT_micro, 'DQADT_micro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQRDT_micro, 'DQRDT_micro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQSDT_micro, 'DQSDT_micro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQGDT_micro, 'DQGDT_micro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT,  DUDT_micro,  'DUDT_micro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT,  DVDT_micro,  'DVDT_micro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT,  DTDT_micro,  'DTDT_micro' , ALLOC=.TRUE., RC=STATUS); VERIFY_(STATUS)

    call MAPL_GetPointer(EXPORT, DQLLSDT_micro, 'DQLLSDT_micro', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQLCNDT_micro, 'DQLCNDT_micro', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQILSDT_micro, 'DQILSDT_micro', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQICNDT_micro, 'DQICNDT_micro', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQALSDT_micro, 'DQALSDT_micro', RC=STATUS); VERIFY_(STATUS)
    call MAPL_GetPointer(EXPORT, DQACNDT_micro, 'DQACNDT_micro', RC=STATUS); VERIFY_(STATUS)
    !$OMP parallel do default(none) &
    !$OMP shared(LM, JM, IM, QLCN, QLLS, QICN, QILS, CLCN, CLLS, &
    !$OMP        DQLLSDT_micro, DQLCNDT_micro, DQILSDT_micro, DQICNDT_micro, DQALSDT_micro, DQACNDT_micro) &
    !$OMP private(I, J, L)
    do L = 1, LM
       do J = 1, JM
          do I = 1, IM
             if (associated(DQLLSDT_micro)) DQLLSDT_micro(I,J,L) = QLLS(I,J,L)
             if (associated(DQLCNDT_micro)) DQLCNDT_micro(I,J,L) = QLCN(I,J,L)
             if (associated(DQILSDT_micro)) DQILSDT_micro(I,J,L) = QILS(I,J,L)
             if (associated(DQICNDT_micro)) DQICNDT_micro(I,J,L) = QICN(I,J,L)
             if (associated(DQALSDT_micro)) DQALSDT_micro(I,J,L) = CLLS(I,J,L)
             if (associated(DQACNDT_micro)) DQACNDT_micro(I,J,L) = CLCN(I,J,L)
          enddo
       enddo
    enddo

    !$OMP parallel do default(none) &
    !$OMP shared(LM, JM, IM, Q, QLLS, QLCN, QILS, QICN, QRAIN, QSNOW, QGRAUPEL, &
    !$OMP        CLLS, CLCN, U, V, T, DZET, &
    !$OMP        DQVDT_micro, DQLDT_micro, DQIDT_micro, DQRDT_micro, DQSDT_micro, &
    !$OMP        DQGDT_micro, DQADT_micro, DUDT_micro, DVDT_micro, DTDT_micro, &
    !$OMP        DZ, DQVDTmic, DQLDTmic, DQRDTmic, DQIDTmic, DQSDTmic, DQGDTmic, &
    !$OMP        DQADTmic, DUDTmic, DVDTmic, DTDTmic, PFI_LS, PFL_LS, &
    !$OMP        RAD_CF, RAD_QL, RAD_QI, RAD_QV, RAD_QR, RAD_QS, RAD_QG) &
    !$OMP private(I, J, L)
    do L = 1, LM
       do J = 1, JM
          do I = 1, IM
             DQVDT_micro(I,J,L) = Q(I,J,L)
             DQLDT_micro(I,J,L) = QLLS(I,J,L) + QLCN(I,J,L)
             DQIDT_micro(I,J,L) = QILS(I,J,L) + QICN(I,J,L)
             DQRDT_micro(I,J,L) = QRAIN(I,J,L)
             DQSDT_micro(I,J,L) = QSNOW(I,J,L)
             DQGDT_micro(I,J,L) = QGRAUPEL(I,J,L)
             DQADT_micro(I,J,L) = CLLS(I,J,L) + CLCN(I,J,L)
             DUDT_micro(I,J,L)  = U(I,J,L)
             DVDT_micro(I,J,L)  = V(I,J,L)
             DTDT_micro(I,J,L)  = T(I,J,L)

             ! Delta-Z layer thickness (gfdl expects this to be negative)
             DZ(I,J,L) = -1.0 * DZET(I,J,L)

             ! Zero-out local microphysics tendencies
             DQVDTmic(I,J,L) = 0.0
             DQLDTmic(I,J,L) = 0.0
             DQRDTmic(I,J,L) = 0.0
             DQIDTmic(I,J,L) = 0.0
             DQSDTmic(I,J,L) = 0.0
             DQGDTmic(I,J,L) = 0.0
             DQADTmic(I,J,L) = 0.0
             DUDTmic(I,J,L)  = 0.0
             DVDTmic(I,J,L)  = 0.0
             DTDTmic(I,J,L)  = 0.0

             ! Zero-out 3D Precipitation Fluxes
             PFI_LS(I,J,L) = 0.0
             PFL_LS(I,J,L) = 0.0

             ! Cloud fractions and condensates for radiation
             ! Using Maximum-Random Overlap for horizontal combination
             RAD_CF(I,J,L) = CLCN(I,J,L) + CLLS(I,J,L) - (CLCN(I,J,L) * CLLS(I,J,L))
             RAD_CF(I,J,L) = MIN(MAX(RAD_CF(I,J,L), 0.0), 1.0) ! Safegaurd to [0,1]
             RAD_QL(I,J,L) = QLCN(I,J,L) + QLLS(I,J,L)
             RAD_QI(I,J,L) = QICN(I,J,L) + QILS(I,J,L)
             RAD_QV(I,J,L) = Q(I,J,L)
             RAD_QR(I,J,L) = QRAIN(I,J,L)
             RAD_QS(I,J,L) = QSNOW(I,J,L)
             RAD_QG(I,J,L) = QGRAUPEL(I,J,L)
          enddo
       enddo
    enddo

        ! Run the driver
         if (GFDL_MP3) then
         call gfdl_mp_driver( &
                             ! Input water/cloud species and liquid+ice NACTL & NACTI (#/m^3)
                               RAD_QV, RAD_QL, RAD_QR, RAD_QI, RAD_QS, RAD_QG, RAD_CF, DBZ3D, NACTL, NACTI, &
                             ! Input fields
                               T, W, U, V, DZ, DP, &
                             ! Other inputs
                               DT_MOIST, RHCRIT3D, PHIS, CNV_FRC, EIS, AREA, SRF_TYPE, &
                             ! Output precipitates
                               PRCP_WATER, PRCP_RAIN, PRCP_ICE, PRCP_SNOW, PRCP_GRAUPEL, &
                             ! constant grid/time information
                               LHYDROSTATIC, 1, IM*JM, 1,LM, KLID, &
                             ! Output tendencies
                               DQADTmic, &
                             ! Output rain re-evaporation and sublimation
                               REV_LS, RSU_LS, &
                             ! Output mass flux during sedimentation (Pa kg/kg)
                               PFL_LS(:,:,1:LM), PFR_LS(:,:,1:LM), PFI_LS(:,:,1:LM), PFS_LS(:,:,1:LM), PFG_LS(:,:,1:LM), &
                             ! Output cloud liquid process sums (kg/kg/s)
                               DGQ1, DGQ2, DGQ3, DGQ4, DGQ5 )
           ! Cloud liquid process tendencies (kg/kg/s): autoconversion, accretion, instant evaporation, evaporation, condensation
           call MAPL_GetPointer(EXPORT, DQLDT_praut, 'DQLDT_praut', RC=STATUS); VERIFY_(STATUS)
           call MAPL_GetPointer(EXPORT, DQLDT_pracw, 'DQLDT_pracw', RC=STATUS); VERIFY_(STATUS)
           call MAPL_GetPointer(EXPORT, DQLDT_pinst, 'DQLDT_pinst', RC=STATUS); VERIFY_(STATUS)
           call MAPL_GetPointer(EXPORT, DQLDT_pevap, 'DQLDT_pevap', RC=STATUS); VERIFY_(STATUS)
           call MAPL_GetPointer(EXPORT, DQLDT_pcond, 'DQLDT_pcond', RC=STATUS); VERIFY_(STATUS)
           if (associated(DQLDT_praut)) DQLDT_praut = -DGQ1
           if (associated(DQLDT_pracw)) DQLDT_pracw = -DGQ2
           if (associated(DQLDT_pinst)) DQLDT_pinst = -DGQ3
           if (associated(DQLDT_pevap)) DQLDT_pevap = -DGQ4
           if (associated(DQLDT_pcond)) DQLDT_pcond =  DGQ5
           ! Convert evap/subl/cloud/precipitation flux exports from (mm/day) to (kg m-2 s-1)
           !$OMP parallel do default(none) &
           !$OMP shared(LM, JM, IM, REV_LS, RSU_LS, PFL_LS, PFI_LS, PFR_LS, PFS_LS, PFG_LS) &
           !$OMP private(I, J, L)
           do L = 1, LM
              do J = 1, JM
                 do I = 1, IM
                    REV_LS(I,J,L) = REV_LS(I,J,L) * (1.0 / 86400.0)
                    RSU_LS(I,J,L) = RSU_LS(I,J,L) * (1.0 / 86400.0)
                    PFL_LS(I,J,L) = PFL_LS(I,J,L) * (1.0 / 86400.0)
                    PFI_LS(I,J,L) = PFI_LS(I,J,L) * (1.0 / 86400.0)
                    PFR_LS(I,J,L) = PFR_LS(I,J,L) * (1.0 / 86400.0)
                    PFS_LS(I,J,L) = PFS_LS(I,J,L) * (1.0 / 86400.0)
                    PFG_LS(I,J,L) = PFG_LS(I,J,L) * (1.0 / 86400.0)
                 enddo
              enddo
           enddo
           if (do_ref) then
               call MAPL_TimerOn(MAPL,"---CLD_REF_DBZ",RC=STATUS); VERIFY_(STATUS)
               call MAPL_GetPointer(EXPORT, DBZ     , 'REF_DBZ'     , RC=STATUS); VERIFY_(STATUS)
               call MAPL_GetPointer(EXPORT, DBZ_MAX , 'REF_DBZ_MAX' , RC=STATUS); VERIFY_(STATUS)
               call MAPL_GetPointer(EXPORT, DBZ_1KM , 'REF_DBZ_1KM' , RC=STATUS); VERIFY_(STATUS)
               call MAPL_GetPointer(EXPORT, DBZ_TOP , 'REF_DBZ_TOP' , RC=STATUS); VERIFY_(STATUS)
               call MAPL_GetPointer(EXPORT, DBZ_M10C, 'REF_DBZ_M10C', RC=STATUS); VERIFY_(STATUS)
               if (associated(DBZ)) DBZ = DBZ3D
               if (associated(DBZ_MAX)) then
                   DBZ_MAX=-9999.0
                   DO L=1,LM ; DO J=1,JM ; DO I=1,IM
                      DBZ_MAX(I,J) = MAX(DBZ_MAX(I,J),DBZ3D(I,J,L))
                   END DO ; END DO ; END DO
               endif
               if (associated(DBZ_1KM)) then
                   call cs_interpolator(1, IM, 1, JM, LM, DBZ3D, 1000., ZLE0, DBZ_1KM, -20.)
               endif    
               if (associated(DBZ_TOP)) then
                   DBZ_TOP=MAPL_UNDEF
                   DO J=1,JM ; DO I=1,IM
                      DO L=LM,1,-1   
                         if (ZLE0(i,j,l) >= 25000.) continue
                         if (DBZ3D(i,j,l) >= 18.5 ) then
                             DBZ_TOP(I,J) = ZLE0(I,J,L)
                             exit
                         endif       
                      END DO
                   END DO ; END DO
               endif  
               if (associated(DBZ_M10C)) then
                   DBZ_M10C=MAPL_UNDEF
                   DO J=1,JM ; DO I=1,IM
                      DO L=LM,1,-1
                         if (ZLE0(i,j,l) >= 25000.) continue
                         if (T(i,j,l) <= MAPL_TICE-10.0) then
                             DBZ_M10C(I,J) = DBZ3D(I,J,L)
                             exit
                         endif
                      END DO
                   END DO ; END DO
               endif
               call MAPL_TimerOff(MAPL,"---CLD_REF_DBZ",RC=STATUS); VERIFY_(STATUS)
           endif
         else
         call gfdl_cloud_microphys_driver( &
                             ! Input water/cloud species and liquid+ice NACTL & NACTI (#/m^3)
                               RAD_QV, RAD_QL, RAD_QR, RAD_QI, RAD_QS, RAD_QG, RAD_CF, NACTL, NACTI, &
                             ! Output tendencies
                               DQVDTmic, DQLDTmic, DQRDTmic, DQIDTmic, &
                               DQSDTmic, DQGDTmic, DQADTmic, DTDTmic, &
                             ! Input fields
                               T, W, U, V, DUDTmic, DVDTmic, DZ, DP, &
                             ! constant inputs
                               AREA, DT_MOIST, FRLAND, CNV_FRC, SRF_TYPE, EIS, &
                               RHCRIT3D, ANV_ICEFALL, LS_ICEFALL, &
                             ! Output rain re-evaporation and sublimation
                               REV_LS, RSU_LS, &
                             ! Output fall speeds
                               VFALL_ICE, VFALL_SNOW, VFALL_GRAUPEL, VFALL_RAIN, &
                             ! Output precipitates
                               PRCP_RAIN, PRCP_SNOW, PRCP_ICE, PRCP_GRAUPEL, &
                             ! Output mass flux during sedimentation (Pa kg/kg)
                               PFL_LS(:,:,1:LM), PFI_LS(:,:,1:LM), &
                             ! constant grid/time information
                               LHYDROSTATIC, LPHYS_HYDROSTATIC, &
                               1,IM, 1,JM, 1,LM, KLID, LM)
       ! Convert precipitation fluxes from (Pa kg/kg) to (kg m-2 s-1)
           PFL_LS = PFL_LS/(MAPL_GRAV*DT_MOIST)
           PFI_LS = PFI_LS/(MAPL_GRAV*DT_MOIST)
           PFR_LS = 0.0
           PFS_LS = 0.0
           PFG_LS = 0.0
         T = T + DTDTmic * DT_MOIST
         U = U + DUDTmic * DT_MOIST
         V = V + DVDTmic * DT_MOIST
     ! Apply moist/cloud species tendencies
         RAD_QV = RAD_QV + DQVDTmic * DT_MOIST
         RAD_QL = RAD_QL + DQLDTmic * DT_MOIST
         RAD_QR = RAD_QR + DQRDTmic * DT_MOIST
         RAD_QI = RAD_QI + DQIDTmic * DT_MOIST
         RAD_QS = RAD_QS + DQSDTmic * DT_MOIST
         RAD_QG = RAD_QG + DQGDTmic * DT_MOIST
         endif
     ! CleanUp Negative Water Species
         if (REPORT_GFDL_1M_NEGATIVES) then
           call neg_adj_external(IM, JM, LM, RAD_QV, RAD_QL, RAD_QR, RAD_QI, RAD_QS, RAD_QG, &
                                 WARNING_LABEL="After GFDL_1M Driver", VM=VMG, RC=STATUS); VERIFY_(STATUS)
         else
           call neg_adj_external(IM, JM, LM, RAD_QV, RAD_QL, RAD_QR, RAD_QI, RAD_QS, RAD_QG, &
                                 VM=VMG, RC=STATUS); VERIFY_(STATUS)
         endif

     ! Update cloud fraction, redistribute clouds, and fill vapor/precip states
     !$OMP parallel do default(none) &
     !$OMP shared(LM, JM, IM, RAD_QL, RAD_QI, RAD_CF, DQADTmic, DT_MOIST, &
     !$OMP        CLCN, CLLS, QLCN, QLLS, QICN, QILS, RAD_QV, T, &
     !$OMP        Q, QRAIN, RAD_QR, QSNOW, RAD_QS, QGRAUPEL, RAD_QG) &
     !$OMP private(I, J, L)
     do L = 1, LM
        do J = 1, JM
           do I = 1, IM
              ! 1. Update cloud fraction (Replaces where/elsewhere)
              if (RAD_QL(I,J,L) + RAD_QI(I,J,L) > 0.0) then
                 RAD_CF(I,J,L) = MIN(1.0, MAX(0.0, RAD_CF(I,J,L) + DQADTmic(I,J,L) * DT_MOIST))
              else
                 RAD_CF(I,J,L) = 0.0
              endif

              ! 2. Redistribute clouds (Calls the new scalar subroutine)
              call REDISTRIBUTE_CLOUDS_SCALAR(RAD_CF(I,J,L), RAD_QL(I,J,L), RAD_QI(I,J,L), &
                                       CLCN(I,J,L), CLLS(I,J,L), QLCN(I,J,L), QLLS(I,J,L), &
                                       QICN(I,J,L), QILS(I,J,L), RAD_QV(I,J,L), T(I,J,L))

              ! 3. Fill vapor/rain/snow/graupel state (Replaces whole-array copies)
              Q(I,J,L)        = RAD_QV(I,J,L)
              QRAIN(I,J,L)    = RAD_QR(I,J,L)
              QSNOW(I,J,L)    = RAD_QS(I,J,L)
              QGRAUPEL(I,J,L) = RAD_QG(I,J,L)
           enddo
        enddo
     enddo

     ! Get fill negative export pointers if requested
     ! ----------------------------------------------                      
         call MAPL_GetPointer(EXPORT,   DQVDT_FILL,   'DQVDT_FILL_CLDMICRO', RC=STATUS); VERIFY_(STATUS)
         call MAPL_GetPointer(EXPORT, DQLLSDT_FILL, 'DQLLSDT_FILL_CLDMICRO', RC=STATUS); VERIFY_(STATUS)
         call MAPL_GetPointer(EXPORT, DQLCNDT_FILL, 'DQLCNDT_FILL_CLDMICRO', RC=STATUS); VERIFY_(STATUS)
         call MAPL_GetPointer(EXPORT, DQILSDT_FILL, 'DQILSDT_FILL_CLDMICRO', RC=STATUS); VERIFY_(STATUS)
         call MAPL_GetPointer(EXPORT, DQICNDT_FILL, 'DQICNDT_FILL_CLDMICRO', RC=STATUS); VERIFY_(STATUS)
         call MAPL_GetPointer(EXPORT,   DQRDT_FILL,   'DQRDT_FILL_CLDMICRO', RC=STATUS); VERIFY_(STATUS)
         call MAPL_GetPointer(EXPORT,   DQSDT_FILL,   'DQSDT_FILL_CLDMICRO', RC=STATUS); VERIFY_(STATUS)
         call MAPL_GetPointer(EXPORT,   DQGDT_FILL,   'DQGDT_FILL_CLDMICRO', RC=STATUS); VERIFY_(STATUS)
     ! Cleanup negative water species
     ! ------------------------------
         if (REPORT_GFDL_1M_NEGATIVES) then
           call FILLQ2ZERO( Q       , MASS, DT=DT_MOIST, DQDT=  DQVDT_FILL, WARNING_LABEL="QV   After GFDL_1M REDISTRIBUTE_CLOUDS", VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QLLS    , MASS, DT=DT_MOIST, DQDT=DQLLSDT_FILL, WARNING_LABEL="QLLS After GFDL_1M REDISTRIBUTE_CLOUDS", VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QLCN    , MASS, DT=DT_MOIST, DQDT=DQLCNDT_FILL, WARNING_LABEL="QLCN After GFDL_1M REDISTRIBUTE_CLOUDS", VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QILS    , MASS, DT=DT_MOIST, DQDT=DQILSDT_FILL, WARNING_LABEL="QILS After GFDL_1M REDISTRIBUTE_CLOUDS", VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QICN    , MASS, DT=DT_MOIST, DQDT=DQICNDT_FILL, WARNING_LABEL="QICN After GFDL_1M REDISTRIBUTE_CLOUDS", VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QRAIN   , MASS, DT=DT_MOIST, DQDT=  DQRDT_FILL, WARNING_LABEL="QR   After GFDL_1M REDISTRIBUTE_CLOUDS", VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QSNOW   , MASS, DT=DT_MOIST, DQDT=  DQSDT_FILL, WARNING_LABEL="QS   After GFDL_1M REDISTRIBUTE_CLOUDS", VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QGRAUPEL, MASS, DT=DT_MOIST, DQDT=  DQGDT_FILL, WARNING_LABEL="QG   After GFDL_1M REDISTRIBUTE_CLOUDS", VM=VMG, RC=STATUS); VERIFY_(STATUS)
         else
           call FILLQ2ZERO( Q       , MASS, DT=DT_MOIST, DQDT=  DQVDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QLLS    , MASS, DT=DT_MOIST, DQDT=DQLLSDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QLCN    , MASS, DT=DT_MOIST, DQDT=DQLCNDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QILS    , MASS, DT=DT_MOIST, DQDT=DQILSDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QICN    , MASS, DT=DT_MOIST, DQDT=DQICNDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QRAIN   , MASS, DT=DT_MOIST, DQDT=  DQRDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QSNOW   , MASS, DT=DT_MOIST, DQDT=  DQSDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)
           call FILLQ2ZERO( QGRAUPEL, MASS, DT=DT_MOIST, DQDT=  DQGDT_FILL, VM=VMG, RC=STATUS); VERIFY_(STATUS)
         endif

     ! -----------------------------------------------------------------
     ! 1. 2D Precip Diagnostics (Threaded + Div to Mult)
     ! -----------------------------------------------------------------
     !$OMP parallel do default(none) &
     !$OMP shared(IM, JM, PRCP_WATER, PRCP_RAIN, PRCP_SNOW, PRCP_ICE, PRCP_GRAUPEL, &
     !$OMP        LS_PRCP, LS_SNR, ICE, FRZR) &
     !$OMP private(I, J)
     do J = 1, JM
        do I = 1, IM
           PRCP_WATER(I,J)   = MAX(PRCP_WATER(I,J)   * (1.0 / 86400.0), 0.0)
           PRCP_RAIN(I,J)    = MAX(PRCP_RAIN(I,J)    * (1.0 / 86400.0), 0.0)
           PRCP_SNOW(I,J)    = MAX(PRCP_SNOW(I,J)    * (1.0 / 86400.0), 0.0)
           PRCP_ICE(I,J)     = MAX(PRCP_ICE(I,J)     * (1.0 / 86400.0), 0.0)
           PRCP_GRAUPEL(I,J) = MAX(PRCP_GRAUPEL(I,J) * (1.0 / 86400.0), 0.0)

           LS_PRCP(I,J) = PRCP_RAIN(I,J)
           LS_SNR(I,J)  = PRCP_SNOW(I,J)
           ICE(I,J)     = PRCP_ICE(I,J) + PRCP_GRAUPEL(I,J)
           FRZR(I,J)    = 0.0
        enddo
     enddo

     ! -----------------------------------------------------------------
     ! 2. Fused Flux Redistribution, MeltFreeze, and RadCouple
     ! -----------------------------------------------------------------
     !$OMP parallel do default(none) &
     !$OMP shared(LM, JM, IM, QLCN, RAD_QL, PFL_AN, PFL_LS, PFR_LS, QICN, RAD_QI, &
     !$OMP        PFI_AN, PFI_LS, PFS_LS, PFG_LS, LMELTFRZ_CLDMICRO, DT_MOIST, &
     !$OMP        CNV_FRC, SRF_TYPE, T, QLLS, QILS, Q, CLLS, CLCN, KLID, PLmb, &
     !$OMP        QRAIN, QSNOW, QGRAUPEL, NACTL, NACTI, RAD_QV, RAD_QR, RAD_QS, &
     !$OMP        RAD_QG, RAD_CF, CLDREFFL, CLDREFFI, FAC_RL, MIN_RL, MAX_RL, &
     !$OMP        FAC_RI, MIN_RI, MAX_RI, AREA) &
     !$OMP private(I, J, L, tmp_val)
     do L = 1, LM
       do J = 1, JM
         do I = 1, IM
           ! Redistribute precipitation fluxes for chemistry (TMP3D eliminated)
           tmp_val = MIN(1.0, MAX(QLCN(I,J,L) / MAX(RAD_QL(I,J,L), 1.E-8), 0.0))
           PFL_AN(I,J,L) = (PFL_LS(I,J,L) + PFR_LS(I,J,L)) * tmp_val
           PFL_LS(I,J,L) = (PFL_LS(I,J,L) + PFR_LS(I,J,L)) - PFL_AN(I,J,L)
           
           tmp_val = MIN(1.0, MAX(QICN(I,J,L) / MAX(RAD_QI(I,J,L), 1.E-8), 0.0))
           PFI_AN(I,J,L) = (PFI_LS(I,J,L) + PFS_LS(I,J,L) + PFG_LS(I,J,L)) * tmp_val
           PFI_LS(I,J,L) = (PFI_LS(I,J,L) + PFS_LS(I,J,L) + PFG_LS(I,J,L)) - PFI_AN(I,J,L)

           ! MeltFreeze and FixUp
           if (LMELTFRZ_CLDMICRO) then
             call MELTFRZ(DT_MOIST, CNV_FRC(I,J), SRF_TYPE(I,J), T(I,J,L), QLCN(I,J,L), QICN(I,J,L))    
             call MELTFRZ(DT_MOIST, CNV_FRC(I,J), SRF_TYPE(I,J), T(I,J,L), QLLS(I,J,L), QILS(I,J,L))
             call FIX_UP_CLOUDS(Q(I,J,L), T(I,J,L), QLLS(I,J,L), QILS(I,J,L), CLLS(I,J,L), &
                                QLCN(I,J,L), QICN(I,J,L), CLCN(I,J,L), REMOVE_CLOUDS=(L < KLID))
           endif

           call RADCOUPLE_SCALE_AWARE(T(I,J,L), PLmb(I,J,L), CLLS(I,J,L), CLCN(I,J,L), &
                 Q(I,J,L), QLLS(I,J,L), QILS(I,J,L), QLCN(I,J,L), QICN(I,J,L), &
                 QRAIN(I,J,L), QSNOW(I,J,L), QGRAUPEL(I,J,L), NACTL(I,J,L), NACTI(I,J,L), CNV_FRC(I,J), &
                 RAD_QV(I,J,L), RAD_QL(I,J,L), RAD_QI(I,J,L), RAD_QR(I,J,L), RAD_QS(I,J,L), &
                 RAD_QG(I,J,L), RAD_CF(I,J,L), CLDREFFL(I,J,L), CLDREFFI(I,J,L), &
                 FAC_RL, MIN_RL, MAX_RL, FAC_RI, MIN_RI, MAX_RI)
         enddo
       enddo
     enddo

     ! -----------------------------------------------------------------
     ! 3. Cleanup negative water species (Sequential, DO NOT THREAD)
     ! -----------------------------------------------------------------
     if (REPORT_GFDL_1M_NEGATIVES) then
       call FILLQ2ZERO( Q       , MASS, WARNING_LABEL="QV   After GFDL_1M RADCOUPLE", VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QLLS    , MASS, WARNING_LABEL="QLLS After GFDL_1M RADCOUPLE", VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QLCN    , MASS, WARNING_LABEL="QLCN After GFDL_1M RADCOUPLE", VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QILS    , MASS, WARNING_LABEL="QILS After GFDL_1M RADCOUPLE", VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QICN    , MASS, WARNING_LABEL="QICN After GFDL_1M RADCOUPLE", VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QRAIN   , MASS, WARNING_LABEL="QR   After GFDL_1M RADCOUPLE", VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QSNOW   , MASS, WARNING_LABEL="QS   After GFDL_1M RADCOUPLE", VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QGRAUPEL, MASS, WARNING_LABEL="QG   After GFDL_1M RADCOUPLE", VM=VMG, RC=STATUS); VERIFY_(STATUS)
     else
       call FILLQ2ZERO( Q       , MASS, VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QLLS    , MASS, VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QLCN    , MASS, VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QILS    , MASS, VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QICN    , MASS, VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QRAIN   , MASS, VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QSNOW   , MASS, VM=VMG, RC=STATUS); VERIFY_(STATUS)
       call FILLQ2ZERO( QGRAUPEL, MASS, VM=VMG, RC=STATUS); VERIFY_(STATUS)
     endif

     ! -----------------------------------------------------------------
     ! 4. Update microphysics tendencies (Threaded array assignments)
     ! -----------------------------------------------------------------
     !$OMP parallel do default(none) &
     !$OMP shared(LM, JM, IM, DQVDT_micro, DQLDT_micro, DQIDT_micro, DQADT_micro, &
     !$OMP        DQRDT_micro, DQSDT_micro, DQGDT_micro, DUDT_micro, DVDT_micro, &
     !$OMP        DTDT_micro, Q, QLLS, QLCN, QILS, QICN, CLLS, CLCN, QRAIN, &
     !$OMP        QSNOW, QGRAUPEL, U, V, T, DT_MOIST) &
     !$OMP private(I, J, L)
     do L = 1, LM
        do J = 1, JM
           do I = 1, IM
              DQVDT_micro(I,J,L) = (Q(I,J,L)          - DQVDT_micro(I,J,L)) / DT_MOIST
              DQLDT_micro(I,J,L) = ((QLLS(I,J,L) + QLCN(I,J,L)) - DQLDT_micro(I,J,L)) / DT_MOIST
              DQIDT_micro(I,J,L) = ((QILS(I,J,L) + QICN(I,J,L)) - DQIDT_micro(I,J,L)) / DT_MOIST
              DQADT_micro(I,J,L) = ((CLLS(I,J,L) + CLCN(I,J,L)) - DQADT_micro(I,J,L)) / DT_MOIST
              DQRDT_micro(I,J,L) = (QRAIN(I,J,L)      - DQRDT_micro(I,J,L)) / DT_MOIST
              DQSDT_micro(I,J,L) = (QSNOW(I,J,L)      - DQSDT_micro(I,J,L)) / DT_MOIST
              DQGDT_micro(I,J,L) = (QGRAUPEL(I,J,L)   - DQGDT_micro(I,J,L)) / DT_MOIST
              DUDT_micro(I,J,L)  = (U(I,J,L)          - DUDT_micro(I,J,L))  / DT_MOIST
              DVDT_micro(I,J,L)  = (V(I,J,L)          - DVDT_micro(I,J,L))  / DT_MOIST
              DTDT_micro(I,J,L)  = (T(I,J,L)          - DTDT_micro(I,J,L))  / DT_MOIST
           enddo
        enddo
     enddo
  !$OMP parallel do default(none) &
  !$OMP shared(LM, JM, IM, QLCN, QLLS, QICN, QILS, CLCN, CLLS, DT_MOIST, &
  !$OMP        DQLLSDT_micro, DQLCNDT_micro, DQILSDT_micro, DQICNDT_micro, DQALSDT_micro, DQACNDT_micro) &
  !$OMP private(I, J, L)
  do L = 1, LM
     do J = 1, JM
        do I = 1, IM
           if (associated(DQLLSDT_micro)) DQLLSDT_micro(I,J,L) = (QLLS(I,J,L) - DQLLSDT_micro(I,J,L)) / DT_MOIST
           if (associated(DQLCNDT_micro)) DQLCNDT_micro(I,J,L) = (QLCN(I,J,L) - DQLCNDT_micro(I,J,L)) / DT_MOIST
           if (associated(DQILSDT_micro)) DQILSDT_micro(I,J,L) = (QILS(I,J,L) - DQILSDT_micro(I,J,L)) / DT_MOIST
           if (associated(DQICNDT_micro)) DQICNDT_micro(I,J,L) = (QICN(I,J,L) - DQICNDT_micro(I,J,L)) / DT_MOIST
           if (associated(DQALSDT_micro)) DQALSDT_micro(I,J,L) = (CLLS(I,J,L) - DQALSDT_micro(I,J,L)) / DT_MOIST
           if (associated(DQACNDT_micro)) DQACNDT_micro(I,J,L) = (CLCN(I,J,L) - DQACNDT_micro(I,J,L)) / DT_MOIST
        enddo
     enddo
  enddo
        call MAPL_TimerOff(MAPL,"---CLDMICRO",RC=STATUS); VERIFY_(STATUS)

    if (DEBUG_TQ_ERRORS) then
         do L = 1, LM
           do J = 1, JM
             do I = 1, IM
             if (  (       T(I,J,L) > 333.0) .OR. (       T(I,J,L) /=        T(I,J,L)) .OR. &
                   (       Q(I,J,L) < 0.0  ) .OR. (       Q(I,J,L) /=        Q(I,J,L)) .OR. &
                   (    QLLS(I,J,L) < 0.0  ) .OR. (    QLLS(I,J,L) /=     QLLS(I,J,L)) .OR. &
                   (    QLCN(I,J,L) < 0.0  ) .OR. (    QLCN(I,J,L) /=     QLCN(I,J,L)) .OR. &
                   (    QILS(I,J,L) < 0.0  ) .OR. (    QILS(I,J,L) /=     QILS(I,J,L)) .OR. &
                   (    QICN(I,J,L) < 0.0  ) .OR. (    QICN(I,J,L) /=     QICN(I,J,L)) .OR. &
                   (   QRAIN(I,J,L) < 0.0  ) .OR. (   QRAIN(I,J,L) /=    QRAIN(I,J,L)) .OR. &
                   (   QSNOW(I,J,L) < 0.0  ) .OR. (   QSNOW(I,J,L) /=    QSNOW(I,J,L)) .OR. &
                   (QGRAUPEL(I,J,L) < 0.0  ) .OR. (QGRAUPEL(I,J,L) /= QGRAUPEL(I,J,L)) ) then
                 print *, "T or Q  spike detected : ", T(I,J,L)
                 print *, "    GFDL DTDT_micro Temp Increment : ", DTDT_micro(I,J,L) * DT_MOIST
                 print *, "  Latitude       =", LATS(I,J)*180.0/MAPL_PI
                 print *, "  Longitude      =", LONS(I,J)*180.0/MAPL_PI
                 print *, "  Pressure (mb)  =", PLmb(I,J,L)
                 print *, "                        CLLS=",   CLLS(I,J,L), "   CLCN=",    CLCN(I,J,L)
                 print *, "                      RAD_QL=", RAD_QL(I,J,L), " RAD_QI=",  RAD_QI(I,J,L)
                 print *, "    QV=",   Q(I,J,L), " QLLS=",   QLLS(I,J,L), "   QLCN=",    QLCN(I,J,L)
                 print *, "                        QILS=",   QILS(I,J,L), "   QICN=",    QICN(I,J,L)
                 print *, "    QR=",QRAIN(I,J,L),"   QS=",  QSNOW(I,J,L), "     QG=", QGRAUPEL(I,J,L)
               endif
             enddo
           enddo
         enddo
    endif

        call MAPL_TimerOn(MAPL,"---CLDDIAGS",RC=STATUS); VERIFY_(STATUS)

        call MAPL_GetPointer(EXPORT, PTR3D, 'DQRL', RC=STATUS); VERIFY_(STATUS)
        if(associated(PTR3D)) PTR3D = DQRDT_macro + DQRDT_micro

        ! dissipative heating tendency from KE across the macro/micro physics
        call MAPL_GetPointer(EXPORT, PTR3D, 'DTDTFRIC', RC=STATUS); VERIFY_(STATUS)
        if(associated(PTR3D)) then
          call dissipative_ke_heating(IM,JM,LM, MASS,U0,V0, &
                                      DUDT_macro+DUDT_micro,&
                                      DVDT_macro+DVDT_micro,PTR3D)
        endif

        ! Call the shared radar diagnostics routine
        call MAPL_TimerOn(MAPL,"---RADAR_DIAGS",RC=STATUS); VERIFY_(STATUS)
        call compute_radar_diagnostics(EXPORT, CLOCK, IM, JM, LM, &
                                       Q, QRAIN, QSNOW, QGRAUPEL, T, PLmb, W, ZLE0, &
                                       STATUS); VERIFY_(STATUS)
        call MAPL_TimerOff(MAPL,"---RADAR_DIAGS",RC=STATUS); VERIFY_(STATUS)

        call MAPL_GetPointer(EXPORT, PTR3D, 'QRTOT', RC=STATUS); VERIFY_(STATUS)
        if (associated(PTR3D)) PTR3D = QRAIN

        call MAPL_GetPointer(EXPORT, PTR3D, 'QSTOT', RC=STATUS); VERIFY_(STATUS)
        if (associated(PTR3D)) PTR3D = QSNOW

        call MAPL_GetPointer(EXPORT, PTR3D, 'QGTOT', RC=STATUS); VERIFY_(STATUS)
        if (associated(PTR3D)) PTR3D = QGRAUPEL

        call MAPL_GetPointer(EXPORT, PTR2D, 'LWP', RC=STATUS); VERIFY_(STATUS)
        if (associated(PTR2D)) PTR2D = SUM( ( QLCN+QLLS+QRAIN ) *MASS , 3 )

        call MAPL_GetPointer(EXPORT, PTR2D, 'IWP', RC=STATUS); VERIFY_(STATUS)
        if (associated(PTR2D)) PTR2D = SUM( ( QICN+QILS+QSNOW+QGRAUPEL ) *MASS , 3 )

        call MAPL_GetPointer(EXPORT, PTR3D, 'NCPL_VOL', RC=STATUS); VERIFY_(STATUS)
        if (associated(PTR3D)) PTR3D = NACTL

        call MAPL_GetPointer(EXPORT, PTR3D, 'NCPI_VOL', RC=STATUS); VERIFY_(STATUS)
        if (associated(PTR3D)) PTR3D = NACTI

        call MAPL_TimerOff(MAPL,"---CLDDIAGS",RC=STATUS); VERIFY_(STATUS)
    endif ! USE_PYMOIST_GFDL1M

     call MAPL_TimerOff(MAPL,"--GFDL_1M",RC=STATUS); VERIFY_(STATUS)

end subroutine GFDL_1M_Run

subroutine GFDL_1M_Finalize(gc, import, export, rc)

  type(ESMF_GridComp), intent(inout) :: GC     ! Gridded component
  type(ESMF_State),    intent(inout) :: IMPORT ! Import state
  type(ESMF_State),    intent(inout) :: EXPORT ! Export state
  integer, optional,   intent(  out) :: RC     ! Error code

  type (MAPL_MetaComp), pointer   :: MAPL

  ! Get my internal MAPL_Generic state
  !-----------------------------------
  call MAPL_GetObjectFromGC ( GC, MAPL, RC=STATUS)
  VERIFY_(STATUS)


  if (USE_PYMOIST_GFDL1M) then
    call MAPL_pybridge_gcfinalize( "pyMoist.fortran.param_interfaces.microphysics.GFDL1M_interface", MAPL, IMPORT, EXPORT )
  endif

end subroutine GFDL_1M_Finalize

      subroutine calc_rhcrit_lugh(fac_eis, p_mb, rhcrit_out)
        real, intent(in)  :: fac_eis, p_mb
        real, intent(out) :: rhcrit_out
        real :: w_unst, w_stab, rhc_unst, rhc_stab

        w_unst     = 0.5 * (1.0 + tanh((p_mb - RHC_UNST_PMID) / RHC_UNST_PWID))
        rhc_unst   = RHC_UNST_TOP + (RHC_UNST_SFC - RHC_UNST_TOP) * w_unst
        w_stab     = 0.5 * (1.0 + tanh((p_mb - RHC_STAB_PMID) / RHC_STAB_PWID))
        rhc_stab   = RHC_STAB_TOP + (RHC_STAB_SFC - RHC_STAB_TOP) * w_stab
        rhcrit_out = (1.0 - fac_eis) * rhc_unst + fac_eis * rhc_stab
      end subroutine calc_rhcrit_lugh

      subroutine calc_rhcrit_height(fac_eis, min_rhc, turn_rhc, min_rh_free, z_l, rhcrit_out)
        real, intent(in)  :: fac_eis, min_rhc, turn_rhc, min_rh_free, z_l
        real, intent(out) :: rhcrit_out
        real :: transition_thickness, start_height, upper_scale, x_norm

        transition_thickness = 0.25 * turn_rhc
        start_height         = turn_rhc - transition_thickness

        if (z_l >= turn_rhc) then
          if (z_l < TURNRHCRIT_TOP) then
            upper_scale = (z_l - turn_rhc) / (TURNRHCRIT_TOP - turn_rhc)
            rhcrit_out  = min_rhc - (min_rhc - min_rh_free) * upper_scale
          else
            rhcrit_out  = min_rh_free
          endif
        else if (z_l <= start_height) then
          rhcrit_out = MAX_RH_CRIT
        else
          x_norm     = max(0.0, min(1.0, (turn_rhc - z_l) / transition_thickness))
          rhcrit_out = min_rhc + (MAX_RH_CRIT - min_rhc) * (x_norm * x_norm * (3.0 - 2.0 * x_norm))
        endif
      end subroutine calc_rhcrit_height

end module GEOS_GFDL_1M_InterfaceMod
