! $Id: GEOS_PhysicsGridComp.F90,v 1.119.4.3.2.7.2.1.8.1.2.13.6.1.20.1.2.1.2.5.2.2.2.1.12.1 2019/07/23 15:30:41 mmanyin Exp $

#include "MAPL_Generic.h"

#define debug 0

!=============================================================================
!BOP

! !MODULE: GEOS_PhysicsGridCompMod -- A Module to combine Short-Wave, Long-Wave Radiation Moist-Physics and Turbulence Gridded Components

! !INTERFACE:

module GEOS_PhysicsGridCompMod

! !USES:

  use ESMF
  use MAPL
  use stoch_module
  use GEOS_ConfigMod, only: config_of, CFG_KROK

  use GEOS_SurfaceGridCompMod,    only : SurfSetServices      => SetServices
  use GEOS_MoistGridCompMod,      only : MoistSetServices     => SetServices
  use GEOS_TurbulenceGridCompMod, only : TurblSetServices     => SetServices
  use GEOS_RadiationGridCompMod,  only : RadiationSetServices => SetServices
  use GEOS_ChemGridCompMod,       only : AChemSetServices     => SetServices
  use GEOS_GwdGridCompMod,        only : GwdSetServices       => SetServices

  use GEOS_UtilsMod, only: GEOS_Qsat
  use Bundle_IncrementMod
  use MBundle_IncrementMod

! PGI Module that contains the initialization
! routines for the GPUs
#ifdef _CUDA
  use cudafor
#endif

  implicit none
  private

! !PUBLIC MEMBER FUNCTIONS:

  public SetServices

!=============================================================================

! !DESCRIPTION: This gridded component (GC) combines the Radiation (Short-Wave and Long-Wave),
!   Moist-Physics, Chem, Surface and Turbulence GCs into a new composite Physics GC.
!   The Export Couplings of the Physics GC are the union of the Export
!   Couplings of the individual child GCs, plus the combined tendencies needed by
!   the dynamics. These last are the pressure-weighted tendencies of the atmospheric
!   state variables U,V,T (due to external diabatic forcing), the tendency of the
!   edge pressures, and a collection of "Friendly" tracers for advection. In the current
!   version, the only friendly tracers are variables from Moist-Physics and Chem.
!
!\begin{verbatim}
!       DUDT .... Mass-Weighted U-Wind      Tendency (Pa m /s)
!       DVDT .... Mass-Weighted V-Wind      Tendency (Pa m /s)
!       DPEDT ... Edge-Pressure             Tendency (Pa   /s)
!       DTDT .... Mass-Weighted Temperature Tendency (Pa K /s)
!       TRACER .. Friendly Tracers                   (unknown)
!     If Non-Hydrostatic Dynamics
!       DWDT .... Mass-Weighted W-Wind      Tendency (Pa m /s)
!\end{verbatim}

!EOP

  integer ::        GWD
  integer ::        SURF
  integer ::        CHEM
  integer ::        MOIST
  integer ::        TURBL
  integer ::        RAD

! Persistent work arrays for SEQUENTIAL_PHYSICS (allocated on first use)
  real, allocatable, dimension(:,:,:), save :: SEQ_U, SEQ_V, SEQ_T, SEQ_TH
  real, allocatable, dimension(:,:,:), save :: SEQ_PK, SEQ_GZ, SEQ_HGT
  real, allocatable, dimension(:,:,:), save :: SEQ_TPRE, SEQ_QAFM

contains



!BOP

! !IROUTINE: SetServices -- Sets ESMF services for this component

! !INTERFACE:

    subroutine SetServices ( GC, RC )

! !ARGUMENTS:

    type(ESMF_GridComp), intent(INOUT) :: GC  ! gridded component
    integer,             intent(  OUT) :: RC  ! return code

! !DESCRIPTION:  The SetServices for the Physics GC needs to register its
!   Initialize and Run.  It uses the MAPL\_Generic construct for defining
!   state specs and couplings among its children.  In addition, it creates the
!   children GCs (SURF, CHEM, RADIATION, MOIST, TURBULENCE) and runs their
!   respective SetServices.

!EOP

!=============================================================================
!
! ErrLog Variables

    character(len=ESMF_MAXSTR)              :: IAm
    integer                                 :: STATUS
    character(len=ESMF_MAXSTR)              :: COMP_NAME

! Locals

    type (MAPL_MetaComp),  pointer          :: MAPL
    CHARACTER(LEN=ESMF_MAXSTR)              :: RATsProviderName
    type (ESMF_Config)                      :: CF

    integer                                 :: DO_OBIO, DO_CO2CNNEE, ATM_CO2
    integer                                 :: DO_WAVES, DO_SEA_SPRAY

    real                                    :: SYNCUV
    real                                    :: SYNCTQ
    real                                    :: SEQ_PHYS
    character(len=ESMF_MAXSTR)              :: SURFRC
    type(ESMF_Config)                       :: SCF

    ! <<>> MSL DEV
    character(len=ESMF_MAXSTR)              :: co2provider
    real                                    :: co2_

!=============================================================================

! Begin...

! Get my name and set-up traceback handle
! ---------------------------------------

    Iam = 'SetServices'
    call ESMF_GridCompGet( GC, NAME=COMP_NAME, CONFIG=CF, _RC)
    Iam = trim(COMP_NAME) // "::" // Iam

! Register services for this component
! ------------------------------------

    call MAPL_GridCompSetEntryPoint ( GC, ESMF_METHOD_INITIALIZE, Initialize, _RC)
    call MAPL_GridCompSetEntryPoint ( GC, ESMF_METHOD_RUN,  Run,        _RC)

! Create children`s gridded components and invoke their SetServices
! -----------------------------------------------------------------

! Note chemistry must be added before surface so that chemistry has
! a change to put the fields in the AERO_DP bundle. Otherwise when
! surface reads the import restart AERO_DP will be empty and it will
! not be properly restarted
    GWD = MAPL_AddChild(GC, NAME='GWD', SS=GwdSetServices, _RC)
    MOIST = MAPL_AddChild(GC, NAME='MOIST', SS=MoistSetServices, _RC)
    TURBL = MAPL_AddChild(GC, NAME='TURBULENCE', SS=TurblSetServices, _RC)
    CHEM = MAPL_AddChild(GC, NAME='CHEMISTRY', SS=AChemSetServices, _RC)
    SURF = MAPL_AddChild(GC, NAME='SURFACE', SS=SurfSetServices, _RC)
    RAD = MAPL_AddChild(GC, NAME='RADIATION', SS=RadiationSetServices, _RC)

! Set the state variable specs.
! -----------------------------

    call MAPL_GetObjectFromGC ( GC, MAPL, _RC)

    call MAPL_GetResource ( MAPL, DO_OBIO, Label="USE_OCEANOBIOGEOCHEM:",DEFAULT=0, _RC)

    call MAPL_GetResource ( MAPL, DO_WAVES, Label="USE_WAVES:",DEFAULT=0, _RC)
    call MAPL_GetResource ( MAPL, DO_SEA_SPRAY, Label="USE_SEA_SPRAY:",DEFAULT=0, _RC)

    call MAPL_GetResource (MAPL, SURFRC, label = 'SURFRC:', default = 'GEOS_SurfaceGridComp.rc', _RC)
    SCF = ESMF_ConfigCreate(_RC)
    call ESMF_ConfigLoadFile(SCF,SURFRC,_RC)
    call ESMF_ConfigGetAttribute (SCF, label='ATM_CO2:',   value=ATM_CO2,   DEFAULT=0, __RC__ )
    call ESMF_ConfigDestroy      (SCF, __RC__)

    SCF = ESMF_ConfigCreate(_RC)
    call ESMF_ConfigLoadFile(SCF,'CO2_GridComp.rc',_RC)
    call ESMF_ConfigGetAttribute (SCF, label='USE_CNNEE:', value=DO_CO2CNNEE,   DEFAULT=0, __RC__ )
    call ESMF_ConfigDestroy      (SCF, __RC__)

! Get SYNCTQ & SYNCUV flag from config to know whether to terminate some imports
! ---------------------------------------------------------------------------
    call MAPL_GetResource ( MAPL, SYNCUV, Label="SYNCUV:", DEFAULT= 1.0, _RC)
    call MAPL_GetResource ( MAPL, SYNCTQ, Label="SYNCTQ:", DEFAULT= 1.0, _RC)
    call MAPL_GetResource ( MAPL, SEQ_PHYS, Label="SEQUENTIAL_PHYSICS:", DEFAULT= 0.0, _RC)

!BOS

! !INTERNAL STATE
    call MAPL_AddInternalSpec(GC,                                  &
         SHORT_NAME = 'QW',                                        &
         LONG_NAME  = 'mass_fraction_of_wet_air',                  &
         UNITS      = 'kg kg-1',                                   &
         RESTART    = MAPL_RestartSkip,                            &
         FRIENDLYTO = 'TURBULENCE:MOIST',                          &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationCenter,             _RC)


! !IMPORT STATE:

    call MAPL_AddImportSpec(GC,                                    &
         SHORT_NAME = 'U',                                         &
         LONG_NAME  = 'eastward_wind',                             &
         UNITS      = 'm s-1',                                     &
         DIMS       =  MAPL_DimsHorzVert,                          &
         VLOCATION  =  MAPL_VLocationCenter,                       &
                                                        _RC)

    call MAPL_AddImportSpec(GC,                                    &
         SHORT_NAME = 'V',                                         &
         LONG_NAME  = 'northward_wind',                            &
         UNITS      = 'm s-1',                                     &
         DIMS       =  MAPL_DimsHorzVert,                          &
         VLOCATION  =  MAPL_VLocationCenter,                       &
                                                        _RC)

    call MAPL_AddImportSpec(GC,                                    &
         SHORT_NAME = 'W',                                         &
         LONG_NAME  = 'northward_wind',                            &
         UNITS      = 'm s-1',                                     &
         DIMS       =  MAPL_DimsHorzVert,                          &
         VLOCATION  =  MAPL_VLocationCenter,                       &
                                                        _RC)

    call MAPL_AddImportSpec(GC,                                    &
         SHORT_NAME = 'DZ',                                        &
         LONG_NAME  = 'surface_layer_height',                      &
         UNITS      = 'm',                                         &
         DIMS       =  MAPL_DimsHorzOnly,                          &
         VLOCATION  =  MAPL_VLocationNone,                         &
                                                        _RC)

    call MAPL_AddImportSpec(GC,                                    &
         SHORT_NAME = 'T',                                         &
         LONG_NAME  = 'air_temperature',                           &
         UNITS      = 'K',                                         &
         DIMS       =  MAPL_DimsHorzVert,                          &
         VLOCATION  =  MAPL_VLocationCenter,                       &
                                                        _RC)

    call MAPL_AddImportSpec(GC,                                    &
         SHORT_NAME = 'S',                                         &
         LONG_NAME  = 'dry_static_energy',                         &
         UNITS      = 'm+2 s-2',                                   &
         DIMS       =  MAPL_DimsHorzVert,                          &
         VLOCATION  =  MAPL_VLocationCenter,                       &
                                                        _RC)

    call MAPL_AddImportSpec(GC,                                    &
         SHORT_NAME = 'ZLE',                                       &
         LONG_NAME  = 'geopotential_height',                       &
         UNITS      = 'm',                                         &
         DIMS       =  MAPL_DimsHorzVert,                          &
         VLOCATION  =  MAPL_VLocationEdge,                         &
                                                        _RC)

    call MAPL_AddImportSpec(GC,                                    &
         SHORT_NAME = 'PLE',                                       &
         LONG_NAME  = 'air_pressure',                              &
         UNITS      = 'Pa',                                        &
         DIMS       =  MAPL_DimsHorzVert,                          &
         VLOCATION  =  MAPL_VLocationEdge,                         &
                                                        _RC)

    call MAPL_AddImportSpec(GC,                                    &
         SHORT_NAME = 'DTDTDYN',                                     &
         LONG_NAME  = 'tendency_of_air_temperature_due_to_dynamics', &
         UNITS      = 'K s-1',                                     &
         DIMS       = MAPL_DimsHorzVert,                             &
         VLOCATION  = MAPL_VLocationCenter,             _RC)

    call MAPL_AddImportSpec ( gc,                                      &
         SHORT_NAME = 'DQVDTDYN',                                      &
         LONG_NAME  = 'tendency_of_specific_humidity_due_to_dynamics', &
         UNITS      = 'kg/kg/s',                                     &
         DIMS       = MAPL_DimsHorzVert,                               &
         VLOCATION  = MAPL_VLocationCenter,                 _RC)

    call MAPL_AddImportSpec ( gc,                                 &
         SHORT_NAME = 'QV_DYN_IN',                                 &
         LONG_NAME  = 'spec_humidity_at_begin_of_time_step',       &
         UNITS      = 'kg kg-1',                                   &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationCenter,             _RC)

    call MAPL_AddImportSpec ( gc,                                 &
         SHORT_NAME = 'T_DYN_IN',                                 &
         LONG_NAME  = 'temperature_at_begin_of_time_step',       &
         UNITS      = 'K',                                   &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationCenter,             _RC)

    call MAPL_AddImportSpec ( gc,                                 &
         SHORT_NAME = 'U_DYN_IN',                                 &
         LONG_NAME  = 'u_wind_at_begin_of_time_step',       &
         UNITS      = 'm s-1',                                   &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationCenter,             _RC)

    call MAPL_AddImportSpec ( gc,                                 &
         SHORT_NAME = 'V_DYN_IN',                                 &
         LONG_NAME  = 'v_wind_at_begin_of_time_step',       &
         UNITS      = 'm s-1',                                   &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationCenter,             _RC)

    call MAPL_AddImportSpec ( gc,                                 &
         SHORT_NAME = 'PLE_DYN_IN',                                 &
         LONG_NAME  = 'edge_pressure_at_begin_of_time_step',       &
         UNITS      = 'Pa',                                   &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationEdge,             _RC)

    call MAPL_AddImportSpec(GC,                                    &
         SHORT_NAME = 'AREA',                                      &
         LONG_NAME  = 'Grid-Cell Area',                            &
         UNITS      = 'm+2',                                       &
         DIMS       = MAPL_DimsHorzOnly,                           &
         VLOCATION  = MAPL_VLocationNone,               _RC)

! !EXPORT STATE:

!-----------------------------------------------------------
    call MAPL_AddExportSpec(GC,                                                       &
         SHORT_NAME = 'DTDT',                                                         &
         LONG_NAME  = 'pressure_weighted_tendency_of_air_temperature_due_to_physics', &
         UNITS      = 'Pa K s-1',                                                     &
         DIMS       =  MAPL_DimsHorzVert,                                             &
         VLOCATION  =  MAPL_VLocationCenter,                                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                     &
         SHORT_NAME = 'DTDTTOT',                                    &
         LONG_NAME  = 'tendency_of_air_temperature_due_to_physics', &
         UNITS      = 'K s-1',                                      &
         DIMS       =  MAPL_DimsHorzVert,                           &
         VLOCATION  =  MAPL_VLocationCenter,                        &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DTDTRAD',                                      &
         LONG_NAME  = 'tendency_of_air_temperature_due_to_radiation', &
         UNITS      = 'K s-1',                                        &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         SHORT_NAME = 'DUDT',                                      &
         LONG_NAME  = 'tendency_of_eastward_wind_due_to_physics',  &
         UNITS      = 'm s-2',                                     &
         DIMS       =  MAPL_DimsHorzVert,                          &
         VLOCATION  =  MAPL_VLocationCenter,                       &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         SHORT_NAME = 'DVDT',                                      &
         LONG_NAME  = 'tendency_of_northward_wind_due_to_physics', &
         UNITS      = 'm s-2',                                     &
         DIMS       =  MAPL_DimsHorzVert,                          &
         VLOCATION  =  MAPL_VLocationCenter,                       &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         SHORT_NAME = 'DWDT',                                      &
         LONG_NAME  = 'tendency_of_vertical_velocity_due_to_physics',  &
         UNITS      = 'm s-2',                                     &
         DIMS       =  MAPL_DimsHorzVert,                          &
         VLOCATION  =  MAPL_VLocationCenter,                       &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         SHORT_NAME = 'DPDTPHY',                                   &
         LONG_NAME  = 'tendency_of_pressure_at_bottom_edges_levels_due_to_physics',&
         UNITS      = 'Pa s-1',                                    &
         DIMS       =  MAPL_DimsHorzVert,                          &
         VLOCATION  =  MAPL_VLocationCenter,                       &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         SHORT_NAME = 'DPEDT',                                     &
         LONG_NAME  = 'tendency_of_pressure_at_layer_edges_due_to_physics',&
         UNITS      = 'Pa s-1',                                    &
         DIMS       =  MAPL_DimsHorzVert,                          &
         VLOCATION  =  MAPL_VLocationEdge,                         &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         SHORT_NAME = 'DMDT',                                      &
         LONG_NAME  = 'vertically_integrated_mass_tendency_due_to_physics', &
         UNITS      = 'kg m-2 s-1',                                &
         DIMS       =  MAPL_DimsHorzOnly,                          &
         VLOCATION  =  MAPL_VLocationNone,                         &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         SHORT_NAME = 'TIM',                                       &
         LONG_NAME  = 'tendency_of_air_temperature_due_to_moist_processes',&
         UNITS      = 'K s-1',                                     &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationCenter,                        &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         SHORT_NAME = 'TIMFRIC',                                   &
         LONG_NAME  = 'tendency_of_air_temperature_due_to_moist_processes_friction',&
         UNITS      = 'K s-1',                                     &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationCenter,                        &
         _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'SIT',                                       &
         CHILD_ID   = TURBL,                                       &
                                                        _RC)

    call MAPL_AddExportSpec(GC,                                        &
         SHORT_NAME = 'TIT',                                           &
         LONG_NAME  = 'tendency_of_air_temperature_due_to_turbulence', &
         UNITS      = 'K s-1',                                         &
         DIMS       = MAPL_DimsHorzVert,                               &
         VLOCATION  = MAPL_VLocationCenter,                            &
         _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'UIT',                                       &
         CHILD_ID   = TURBL,                                       &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'VIT',                                       &
         CHILD_ID   = TURBL,                                       &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'QVIT',                                      &
         CHILD_ID   = TURBL,                                       &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'QLLSIT',                                    &
         CHILD_ID   = TURBL,                                       &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'QILSIT',                                    &
         CHILD_ID   = TURBL,                                       &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'TKESHOCIT',                                 &
         CHILD_ID   = TURBL,                                       &
                                                        _RC)

    call MAPL_AddExportSpec(GC,                                      &
         SHORT_NAME = 'TIF',                                         &
         LONG_NAME  = 'tendency_of_air_temperature_due_to_friction', &
         UNITS      = 'K s-1',                                       &
         DIMS       = MAPL_DimsHorzVert,                             &
         VLOCATION  = MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         SHORT_NAME = 'TRADV ',                                    &
         LONG_NAME  = 'advected_quantities',                       &
         UNITS      = 'X',                                         &
         DATATYPE   = MAPL_BundleItem,                             &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         SHORT_NAME = 'H2ORTRI',                                   &
         LONG_NAME  = 'H2O_rescale_increments',                    &
         UNITS      = 'UNITS s-1',                                 &
         DATATYPE   = MAPL_BundleItem,                             &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         SHORT_NAME = 'MTRI',                                      &
         LONG_NAME  = 'moist_quantities',                          &
         UNITS      = 'UNITS s-1',                                 &
         DATATYPE   = MAPL_BundleItem,                             &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         SHORT_NAME = 'MCHEMTRI',                                  &
         LONG_NAME  = 'moist_quantities',                          &
         UNITS      = 'UNITS s-1',                                 &
         DATATYPE   = MAPL_BundleItem,                             &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         LONG_NAME  = 'upward_net_turbulence_heat_flux',           &
         UNITS      = 'W m-2',                                     &
         SHORT_NAME = 'FTB',                                       &
         DIMS       = MAPL_DimsHorzVert,                           &
         VLOCATION  = MAPL_VLocationEdge,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         LONG_NAME  = 'upward_net_turbulence_eastward_momentum_flux', &
         UNITS      = 'm+2 s-2',                                      &
         SHORT_NAME = 'FTU',                                          &
         DIMS       = MAPL_DimsHorzVert,                              &
         VLOCATION  = MAPL_VLocationEdge,                             &
         _RC)

    call MAPL_AddExportSpec(GC,                                        &
         LONG_NAME  = 'upward_net_turbulence_northward_momentum_flux', &
         UNITS      = 'm+2 s-2',                                       &
         SHORT_NAME = 'FTV',                                           &
         DIMS       = MAPL_DimsHorzVert,                               &
         VLOCATION  = MAPL_VLocationEdge,                              &
         _RC)

    call MAPL_AddExportSpec(GC,                                    &
         SHORT_NAME = 'TRANA',                                     &
         LONG_NAME  = 'analyzed_quantities',                       &
         UNITS      = 'X',                                         &
         DATATYPE   = MAPL_BundleItem,                             &
         _RC)

    call MAPL_AddExportSpec ( gc,                                                           &
         SHORT_NAME = 'KEPHY',                                                              &
         LONG_NAME  = 'vertically_integrated_kinetic_energy_tendency_across_physics',       &
         UNITS      = 'W m-2',                                                              &
         DIMS       = MAPL_DimsHorzOnly,                                                    &
         VLOCATION  = MAPL_VLocationNone,                                        _RC)

    call MAPL_AddExportSpec ( gc,                                                           &
         SHORT_NAME = 'PEPHY',                                                              &
         LONG_NAME  = 'vertically_integrated_potential_energy_tendency_across_physics',     &
         UNITS      = 'W m-2',                                                              &
         DIMS       = MAPL_DimsHorzOnly,                                                    &
         VLOCATION  = MAPL_VLocationNone,                                        _RC)

    call MAPL_AddExportSpec ( gc,                                                           &
         SHORT_NAME = 'PERAD',                                                              &
         LONG_NAME  = 'vertically_integrated_potential_energy_tendency_across_radiation',   &
         UNITS      = 'W m-2',                                                              &
         DIMS       = MAPL_DimsHorzOnly,                                                    &
         VLOCATION  = MAPL_VLocationNone,                                        _RC)

    call MAPL_AddExportSpec ( gc,                                                           &
         SHORT_NAME = 'PETRB',                                                              &
         LONG_NAME  = 'vertically_integrated_potential_energy_tendency_across_turbulence',  &
         UNITS      = 'W m-2',                                                              &
         DIMS       = MAPL_DimsHorzOnly,                                                    &
         VLOCATION  = MAPL_VLocationNone,                                        _RC)

    call MAPL_AddExportSpec ( gc,                                                           &
         SHORT_NAME = 'PEMST',                                                              &
         LONG_NAME  = 'vertically_integrated_potential_energy_tendency_across_moist',       &
         UNITS      = 'W m-2',                                                              &
         DIMS       = MAPL_DimsHorzOnly,                                                    &
         VLOCATION  = MAPL_VLocationNone,                                        _RC)

    call MAPL_AddExportSpec ( gc,                                                           &
         SHORT_NAME = 'PEFRI',                                                              &
         LONG_NAME  = 'vertically_integrated_potential_energy_tendency_due_to_friction',    &
         UNITS      = 'W m-2',                                                              &
         DIMS       = MAPL_DimsHorzOnly,                                                    &
         VLOCATION  = MAPL_VLocationNone,                                        _RC)

    call MAPL_AddExportSpec ( gc,                                                           &
         SHORT_NAME = 'PEGWD',                                                              &
         LONG_NAME  = 'vertically_integrated_potential_energy_tendency_across_gwd',         &
         UNITS      = 'W m-2',                                                              &
         DIMS       = MAPL_DimsHorzOnly,                                                    &
         VLOCATION  = MAPL_VLocationNone,                                        _RC)

    call MAPL_AddExportSpec ( gc,                                                           &
         SHORT_NAME = 'PECUF',                                                              &
         LONG_NAME  = 'vertically_integrated_potential_energy_tendency_due_to_cumulus_friction', &
         UNITS      = 'W m-2',                                                              &
         DIMS       = MAPL_DimsHorzOnly,                                                    &
         VLOCATION  = MAPL_VLocationNone,                                        _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQVDTTRBINT',                                                       &
         LONG_NAME  = 'vertically_integrated_water_vapor_tendency_due_to_turbulence',      &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQVDTMSTINT',                                                       &
         LONG_NAME  = 'vertically_integrated_water_vapor_tendency_due_to_moist_processes', &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQVDTCHMINT',                                                       &
         LONG_NAME  = 'vertically_integrated_water_vapor_tendency_due_to_chemistry',       &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQLDTMSTINT',                                                       &
         LONG_NAME  = 'vertically_integrated_liquid_water_tendency_due_to_moist_processes',&
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQIDTMSTINT',                                                       &
         LONG_NAME  = 'vertically_integrated_ice_tendency_due_to_moist_processes',         &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQRDTMSTINT',                                                       &
         LONG_NAME  = 'vertically_integrated_rain_tendency_due_to_moist_processes',        &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQSDTMSTINT',                                                       &
         LONG_NAME  = 'vertically_integrated_snow_tendency_due_to_moist_processes',        &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQGDTMSTINT',                                                       &
         LONG_NAME  = 'vertically_integrated_graupel_tendency_due_to_moist_processes',     &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DOXDTCHMINT',                                                       &
         LONG_NAME  = 'vertically_integrated_odd_oxygen_tendency_due_to_chemistry',        &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQVDTPHYINT',                                                       &
         LONG_NAME  = 'vertically_integrated_water_vapor_tendency_due_to_physics',         &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQLDTPHYINT',                                                       &
         LONG_NAME  = 'vertically_integrated_liquid_water_tendency_due_to_physics',        &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQIDTPHYINT',                                                       &
         LONG_NAME  = 'vertically_integrated_ice_tendency_due_to_physics',                 &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQRDTPHYINT',                                                       &
         LONG_NAME  = 'vertically_integrated_rain_tendency_due_to_physics',                &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQSDTPHYINT',                                                       &
         LONG_NAME  = 'vertically_integrated_snow_tendency_due_to_physics',                &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DQGDTPHYINT',                                                       &
         LONG_NAME  = 'vertically_integrated_graupel_tendency_due_to_physics',             &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'DOXDTPHYINT',                                                       &
         LONG_NAME  = 'vertically_integrated_odd_oxygen_tendency_due_to_physics',          &
         UNITS      = 'kg m-2 s-1',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQVDTSCL',                                     &
         LONG_NAME  = 'tendency_of_water_vapor_due_to_mass_scaling',  &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQLDTSCL',                                     &
         LONG_NAME  = 'tendency_of_cloud_water_due_to_mass_scaling',  &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQIDTSCL',                                     &
         LONG_NAME  = 'tendency_of_cloud_ice_due_to_mass_scaling',    &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQVDT_FILL_PHYS0',                             &
         LONG_NAME  = 'tendency_of_water_vapor_due_to_negative_fill_before_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQLLSDT_FILL_PHYS0',                           &
         LONG_NAME  = 'tendency_of_liquid_ls_due_to_negative_fill_before_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQLCNDT_FILL_PHYS0',                           &
         LONG_NAME  = 'tendency_of_liquid_cn_due_to_negative_fill_before_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQILSDT_FILL_PHYS0',                           &
         LONG_NAME  = 'tendency_of_ice_ls_due_to_negative_fill_before_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQICNDT_FILL_PHYS0',                           &
         LONG_NAME  = 'tendency_of_ice_cn_due_to_negative_fill_before_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQRDT_FILL_PHYS0',                             &
         LONG_NAME  = 'tendency_of_rain_due_to_negative_fill_before_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQSDT_FILL_PHYS0',                             &
         LONG_NAME  = 'tendency_of_snow_due_to_negative_fill_before_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQGDT_FILL_PHYS0',                             &
         LONG_NAME  = 'tendency_of_graupel_due_to_negative_fill_before_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)


    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQVDT_FILL_AFMST',                             &
         LONG_NAME  = 'tendency_of_water_vapor_due_to_negative_fill_after_moist', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQLLSDT_FILL_AFMST',                           &
         LONG_NAME  = 'tendency_of_liquid_ls_due_to_negative_fill_after_moist', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQLCNDT_FILL_AFMST',                           &
         LONG_NAME  = 'tendency_of_liquid_cn_due_to_negative_fill_after_moist', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQILSDT_FILL_AFMST',                           &
         LONG_NAME  = 'tendency_of_ice_ls_due_to_negative_fill_after_moist', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQICNDT_FILL_AFMST',                           &
         LONG_NAME  = 'tendency_of_ice_cn_due_to_negative_fill_after_moist', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQRDT_FILL_AFMST',                             &
         LONG_NAME  = 'tendency_of_rain_due_to_negative_fill_after_moist', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQSDT_FILL_AFMST',                             &
         LONG_NAME  = 'tendency_of_snow_due_to_negative_fill_after_moist', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQGDT_FILL_AFMST',                             &
         LONG_NAME  = 'tendency_of_graupel_due_to_negative_fill_after_moist', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQVDT_FILL_AFSTG1',                             &
         LONG_NAME  = 'tendency_of_water_vapor_due_to_negative_fill_after_stage1', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQLLSDT_FILL_AFSTG1',                           &
         LONG_NAME  = 'tendency_of_liquid_ls_due_to_negative_fill_after_stage1', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQLCNDT_FILL_AFSTG1',                           &
         LONG_NAME  = 'tendency_of_liquid_cn_due_to_negative_fill_after_stage1', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQILSDT_FILL_AFSTG1',                           &
         LONG_NAME  = 'tendency_of_ice_ls_due_to_negative_fill_after_stage1', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQICNDT_FILL_AFSTG1',                           &
         LONG_NAME  = 'tendency_of_ice_cn_due_to_negative_fill_after_stage1', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQRDT_FILL_AFSTG1',                             &
         LONG_NAME  = 'tendency_of_rain_due_to_negative_fill_after_stage1', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQSDT_FILL_AFSTG1',                             &
         LONG_NAME  = 'tendency_of_snow_due_to_negative_fill_after_stage1', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQGDT_FILL_AFSTG1',                             &
         LONG_NAME  = 'tendency_of_graupel_due_to_negative_fill_after_stage1', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQVDT_FILL_AFSTG2',                             &
         LONG_NAME  = 'tendency_of_water_vapor_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQLLSDT_FILL_AFSTG2',                           &
         LONG_NAME  = 'tendency_of_liquid_ls_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQLCNDT_FILL_AFSTG2',                           &
         LONG_NAME  = 'tendency_of_liquid_cn_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQILSDT_FILL_AFSTG2',                           &
         LONG_NAME  = 'tendency_of_ice_ls_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQICNDT_FILL_AFSTG2',                           &
         LONG_NAME  = 'tendency_of_ice_cn_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQRDT_FILL_AFSTG2',                             &
         LONG_NAME  = 'tendency_of_rain_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQSDT_FILL_AFSTG2',                             &
         LONG_NAME  = 'tendency_of_snow_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQGDT_FILL_AFSTG2',                             &
         LONG_NAME  = 'tendency_of_graupel_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQVDT_FILL_PHYS1',                             &
         LONG_NAME  = 'tendency_of_water_vapor_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQLLSDT_FILL_PHYS1',                           &
         LONG_NAME  = 'tendency_of_liquid_ls_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQLCNDT_FILL_PHYS1',                           &
         LONG_NAME  = 'tendency_of_liquid_cn_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQILSDT_FILL_PHYS1',                           &
         LONG_NAME  = 'tendency_of_ice_ls_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQICNDT_FILL_PHYS1',                           &
         LONG_NAME  = 'tendency_of_ice_cn_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQRDT_FILL_PHYS1',                             &
         LONG_NAME  = 'tendency_of_rain_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQSDT_FILL_PHYS1',                             &
         LONG_NAME  = 'tendency_of_snow_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQGDT_FILL_PHYS1',                             &
         LONG_NAME  = 'tendency_of_graupel_due_to_negative_fill_after_phys', &
         UNITS      = 'kg m-2 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DTDTUNPERT',                                   &
         LONG_NAME  = 'unperturbed_air_temperature_tendency',         &
         UNITS      = 'K s-1',                                        &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)
    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DUDTUNPERT',                                   &
         LONG_NAME  = 'unperturtbed_tendency_of_eastward_wind',       &
         UNITS      = 'm s-2 s-1',                                    &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)
    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DVDTUNPERT',                                   &
         LONG_NAME  = 'unperturtbed_tendency_of_northward_wind',      &
         UNITS      = 'm s-2 s-1',                                    &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)
    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'QVUNPERT',                                     &
         LONG_NAME  = 'unperturbed_water_vapor',                      &
         UNITS      = 'kg kg-1',                                      &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)
    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQVDTUNPERT',                                  &
         LONG_NAME  = 'unperturbed_tendency_of_water_vapor',          &
         UNITS      = 'kg kg-1 s-1',                                  &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)
    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'QVPERT',                                       &
         LONG_NAME  = 'stochastically_pert_water_vapor',              &
         UNITS      = 'kg kg-1',                                      &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)
    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQVDTPERT',                                    &
         LONG_NAME  = 'stochastically_pert_tendency_of_water_vapor',  &
         UNITS      = 'kg kg-1 s-1',                                   &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)
    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DUDTSTOCH',                                    &
         LONG_NAME  = 'eastward_wind_tendency_due_to_stochastic_physics', &
         UNITS      = 'm s-2 s-1',                                    &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)
    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DVDTSTOCH',                                    &
         LONG_NAME  = 'northward_wind_tendency_due_to_stochastic_physics', &
         UNITS      = 'm s-2 s-1',                                    &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)
    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DTDTSTOCH',                                    &
         LONG_NAME  = 'air_temperature_tendency_due_to_stochastic_physics', &
         UNITS      = 'K s-1',                                        &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)
    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'DQVDTSTOCH',                                   &
         LONG_NAME  = 'water_vapor_tendency_due_to_stochastic_physics', &
         UNITS      = 'kg kg-1 s-1',                                  &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)
    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'RNDPTR',                                       &
         LONG_NAME  = 'sppt_stochastic_pattern',                      &
         UNITS      = 'n/a',                                          &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)
    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'SKEBU',                                        &
         LONG_NAME  = 'skeb_perturbation_for_eastward_wind_tendency', &
         UNITS      = 'm s-2',                                        &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)
    call MAPL_AddExportSpec(GC,                                       &
         SHORT_NAME = 'SKEBV',                                        &
         LONG_NAME  = 'skeb_perturbation_for_northward_wind_tendency',&
         UNITS      = 'm s-2',                                        &
         DIMS       =  MAPL_DimsHorzVert,                             &
         VLOCATION  =  MAPL_VLocationCenter,                          &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'TIME_IN_GWD',                                                       &
         LONG_NAME  = 'time_spent_in_gwd_physics',                 &
         UNITS      = 's',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'TIME_IN_MST',                                                       &
         LONG_NAME  = 'time_spent_in_moist_physics',                 &
         UNITS      = 's',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'TIME_IN_TRB',                                                       &
         LONG_NAME  = 'time_spent_in_turbulence_physics',                 &
         UNITS      = 's',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'TIME_IN_SFC',                                                       &
         LONG_NAME  = 'time_spent_in_surface_physics',                 &
         UNITS      = 's',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'TIME_IN_CHM',                                                       &
         LONG_NAME  = 'time_spent_in_chemistry_physics',                 &
         UNITS      = 's',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

    call MAPL_AddExportSpec(GC,                                                            &
         SHORT_NAME = 'TIME_IN_RAD',                                                       &
         LONG_NAME  = 'time_spent_in_radiation_physics',                 &
         UNITS      = 's',                                                        &
         DIMS       = MAPL_DimsHorzOnly,                                                   &
         VLOCATION  = MAPL_VLocationNone,                                                  &
         _RC)

! Ozone (ppmv) and Odd Oxygen (mol/mol)
!   Note: GMI currently provides just O3 as Odd Oxygen
! ----------------------------------------------------------
    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'O3PPMV',                                    &
         CHILD_ID   = CHEM,                                        &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'OX',                                        &
         CHILD_ID   = CHEM,                                        &
                                                        _RC)

! The following are exported up for Atmos Ana purposes
! ----------------------------------------------------
    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'PPBL',                                      &
         CHILD_ID   = TURBL,                                       &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'Q',                                         &
         CHILD_ID = MOIST,                                         &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'QCTOT',                                     &
         CHILD_ID = MOIST,                                         &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'U10M',                                      &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'V10M',                                      &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'U10N',                                      &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'V10N',                                      &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'SNOMAS',                                    &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'WET1',                                      &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'TSOIL1',                                    &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'LWI',                                       &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'TS',                                        &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'FRLAND',                                    &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'FRLANDICE',                                 &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'FRLAKE',                                    &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'FROCEAN',                                   &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'FRACI',                                     &
         CHILD_ID = SURF,                                          &
                                                        _RC)

    call MAPL_AddExportSpec ( GC   ,                               &
         SHORT_NAME = 'Z0',                                        &
         CHILD_ID = SURF,                                          &
                                                        _RC)

!EOS


! Set internal connections between the children`s IMPORTS and EXPORTS
! -------------------------------------------------------------------


! !CONNECTIONS:

! Turbulence imports
!-------------------

    call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = (/ 'RADLW ', 'RADLWC' /),                   &
         DST_ID      =  TURBL,                                     &
         SRC_ID      =  RAD,                                       &
                                                        _RC)

    call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = [character(len=7) ::                        &
                         'QV','QLTOT','QITOT','QRTOT','QSTOT','QGTOT','FCLD', &
                         'WTHV2','WQT_DC','EIS','CNV_FRC'],        &
         DST_ID      = TURBL,                                      &
         SRC_ID      = MOIST,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SHORT_NAME  = (/'CT    ','CM    ','CQ    ',               &
                         'BSTAR ','USTAR ','Z0    ','Z0H   ',      &
                         'FRLAND','EVAP  ','SH    '/),             &
         DST_ID      = TURBL,                                      &
         SRC_ID      = SURF,                                       &
                                                        _RC)

! Radiation Imports
!-------------------

     call MAPL_AddConnectivity ( GC,                            &
         SHORT_NAME  = [character(len=4) ::                     &
                           'QV','QL','QI','QR','QS','QG',       &
                         'FCLD','RL','RI','RR','RS','RG'],      &
         DST_ID      = RAD,                                     &
         SRC_ID      = MOIST,                                   &
                                                     _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SHORT_NAME  = (/'ALBVR  ','ALBVF  ','ALBNR  ','ALBNF  ',  &
                         'EMIS   ','TS     ',                      &
                         'FRLAND ','FROCEAN'                  /),  &
         DST_ID      = RAD,                                        &
         SRC_ID      = SURF,                                       &
                                                        _RC)

! -----------------------------------------------------------------
! Radiatively active species and required units
!  Specie  Units   Contents
!  ------ -------  -------------------
!  OX     mol/mol  Odd oxygen or ozone volume mixing ratio
!  O3      kg/kg   Ozone mass fraction
!  CH4    mol/mol  Methane
!  N2O    mol/mol  Nitrous oxide
!  CFC11  mol/mol  CFC-11 (CCl3F)
!  CFC12  mol/mol  CFC-12 (CCl2F2)
!  HCFC22 mol/mol  HCFC-22 (CHClF2)
! -----------------------------------------------------------------
      CALL MAPL_AddConnectivity( GC, &
            SHORT_NAME  = (/'OX    ','O3    ','CH4   ','N2O   ', &
                            'CFC11 ','CFC12 ','HCFC22'       /), &
                           DST_ID=RAD, SRC_ID=CHEM, _RC)

! <<>> MSL DEV
! CO2 is not listed as a RAT, so add it here outside of the RATs code logic
! It also doesn't appear in PCHEM, so we can't make it part of the RATs list
  ! -- get info from AGCM.rc
  call ESMF_ConfigGetAttribute(CF, co2provider, Default='None', &
                               Label="CO2_PROVIDER:", __RC__ )
  call ESMF_ConfigGetAttribute(CF, co2_, Default=-1.0, &
                               Label="CO2:", __RC__ )
  if (trim(co2provider) .eq. 'GOCART' .and. CO2_ .eq. -2.0) then
     CALL MAPL_AddConnectivity( GC, &
          SHORT_NAME  = (/'CO2'/), &
          DST_ID=RAD, SRC_ID=CHEM, _RC)
  endif
  if (trim(co2provider) .eq. 'RRG' .and. CO2_ .eq. -2.0) then
     CALL MAPL_AddConnectivity( GC, &
          SHORT_NAME  = (/'CO2'/), &
          DST_ID=RAD, SRC_ID=CHEM, _RC)
  endif
! -----------------------------------------------------------------

     call MAPL_AddConnectivity ( GC,                               &
         SHORT_NAME  = (/'AERO'/),                                 &
         DST_ID      =  RAD,                                       &
         SRC_ID      =  CHEM,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'TS',                                       &
         DST_NAME    = 'TSINST',                                   &
         SRC_ID      = SURF,                                       &
         DST_ID      = RAD,                                        &
                                                        _RC)

! Surface Imports
!----------------

    call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = (/'PCU    ', 'PLS    ', 'SNO    ',          &
                         'ICE    ', 'FRZR   ', 'TPREC  ',          &
                         'CN_PRCP' /),                             &
         DST_ID      = SURF,                                       &
         SRC_ID      = MOIST,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SHORT_NAME  = (/'ALW   ','BLW   ',                        &
                         'DRPARN','DFPARN','DRNIRN',               &
                         'DFNIRN','DRUVRN','DFUVRN'    /),         &
         DST_ID      = SURF,                                       &
         SRC_ID      = RAD,                                        &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'LWS0',                                     &
         DST_NAME    = 'LWDNSRF',                                  &
         SRC_ID      = RAD,                                        &
         DST_ID      = SURF,                                       &
                                                        _RC)

     IF((DO_OBIO /= 0) .OR. (ATM_CO2 == 4)) THEN
        call MAPL_AddConnectivity ( GC,                               &
             SRC_NAME    = 'CO2SC001',                                &
             DST_NAME    = 'CO2SC',                                   &
             SRC_ID      = CHEM,                                      &
             DST_ID      = SURF,                                      &
             _RC)
     ENDIF

     IF (DO_OBIO /= 0) THEN
     call MAPL_AddConnectivity ( GC,                               &
             SHORT_NAME  = (/'DROBIO', 'DFOBIO'/),                    &
             SRC_ID      = RAD,                                       &
         DST_ID      = SURF,                                       &
                                                        _RC)
     ENDIF

     call MAPL_AddConnectivity ( GC,                               &
         SHORT_NAME  = (/'AERO_DP'/),                              &
         SRC_ID      = CHEM,                                       &
         DST_ID      = SURF,                                       &
                                                        _RC)

! Imports for GWD
!----------------
    call MAPL_AddConnectivity ( GC,                                    &
         SHORT_NAME  = [character(len=7) :: 'Q', 'CNV_FRC' ],          &
         DST_ID      = GWD,                                            &
         SRC_ID      = MOIST,                                          &
                                                        _RC)
    call MAPL_AddConnectivity ( GC,                                      &
         SRC_NAME    = 'DTDT_micro',                                     &
         DST_NAME    = 'HT_mi',                                          &
         DST_ID      = GWD,                                              &
         SRC_ID      = MOIST,                                            &
                                                       _RC)
    call MAPL_AddConnectivity ( GC,                                      &
         SRC_NAME    = 'DTDT_DC',                                        &
         DST_NAME    = 'HT_dc',                                          &
         DST_ID      = GWD,                                              &
         SRC_ID      = MOIST,                                            &
                                                       _RC)

! Chemistry Imports
! -----------------

     call MAPL_AddConnectivity ( GC,                                      &
        SHORT_NAME  = (/ 'RL      ',  'QL      ', 'QLTOT   ', 'DQLDT   ', &
                         'RI      ',  'QI      ', 'QITOT   ', 'DQIDT   ', &
                         'QLCN    ',  'PFL_CN  ', 'PFL_LSAN', 'ZLCL    ', &
                         'QICN    ',  'PFI_CN  ', 'PFI_LSAN', 'ZLFC    ', &
                         'FCLD    ',  'QCTOT   ', 'CNV_QC  ',             &
                         'REV_LS  ',  'REV_AN  ', 'REV_CN  ', 'TPREC   ', &
                         'Q       ',  'DQDT    ', 'DQRL    ', 'DQRC    ', &
                         'CNV_MFC ',  'CNV_MFD ', 'CNV_CVW ', 'CNV_FRC ', &
                         'LFR_GCC ',  'RH2     ',                         &
                         'BYNCY   ',  'CAPE    ', 'INHB    ' /),          &
        DST_ID      = CHEM,                                               &
        SRC_ID      = MOIST,                                              &
                                                       _RC)

     call MAPL_AddConnectivity ( GC,                              &
        SRC_NAME  = (/ 'Q         ','FCLD      ' /),              &
        DST_NAME  = (/ 'Q_avg24   ','FCLD_avg24' /),              &
        DST_ID      = CHEM,                                       &
        SRC_ID      = MOIST,                                      &
                                                       _RC)

     call MAPL_AddConnectivity ( GC,                              &
         SHORT_NAME  = (/'ZPBL','PPBL'/),                         &
         DST_ID      = CHEM,                                      &
         SRC_ID      = TURBL,                                     &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                              &
        SHORT_NAME  = (/ 'LWI      ', 'FRLAND   ', 'FRLANDICE',   &
                         'FROCEAN  ', 'FRLAKE   ',                &
                         'GRN      ', 'USTAR    ', 'U10M     ',   &
                         'V10M     ', 'SH       ', 'Z0H      ',   &
                         'LAI      ', 'TSOIL1   ', 'FRACI    ',   &
                         'TA       ', 'T2M      ', 'SWNDSRF  ',   &
                         'ALBVF    ', 'ASNOW    ', 'U10N     ',   &
                         'V10N     ', 'TS       ', 'CM       ',   &
                         'CN       ', 'RHOS     ', 'WET2     ',   &
                         'SNOMAS   ', 'SNOWDP   ', 'ITY      ',   &
                         'LHFX     ', 'Q2M      ', 'Q10M     ',   &
                         'T10M     ', 'WCSF     ', 'CN_PRCP  ',   &
                         'PRECTOT  '                          /), &
        DST_ID      = CHEM,                                       &
        SRC_ID      = SURF,                                       &
                                                       _RC)

     ! NOTE: GOCART's dust code expects WET1 to have all the cells with MAPL_UNDEF
     !       (aka not land) to be replaced with 1.0. We want WET1 to have
     !       MAPL_UNDEF over non-land points, so we need a separate export to pass
     !       to GOCART which is WET1 with all non-land points set to 1.0.
     call MAPL_AddConnectivity ( GC,                              &
        SRC_NAME  = [ 'WET1_FOR_CHEM' ],                          &
        SRC_ID      = SURF,                                       &
        DST_NAME  = [ 'WET1' ],                                   &
        DST_ID      = CHEM,                                       &
                                                       _RC)

     if (DO_CO2CNNEE == 1) then
        call MAPL_AddConnectivity ( GC,                           &
             SHORT_NAME  = (/'CNNEE'/),                           &
             DST_ID      = CHEM,                                  &
             SRC_ID      = SURF,                                  &
             _RC)
     endif

     call MAPL_AddConnectivity ( GC,                              &
        SHORT_NAME  = (/ 'TAUCLI', 'TAUCLW', 'CLDTT ',            &
                         'DFPAR ', 'DRPAR '                   /), &
        DST_ID      =  CHEM,                                      &
        SRC_ID      =  RAD,                                       &
                                                       _RC)

     call MAPL_AddConnectivity ( GC,                              &
        SRC_NAME  = (/ 'TAUCLI      ', 'TAUCLW      '/),          &
        DST_NAME  = (/ 'TAUCLI_avg24', 'TAUCLW_avg24'/),          &
        DST_ID      =  CHEM,                                      &
        SRC_ID      =  RAD,                                       &
                                                       _RC)

! Moist Imports
!--------------

    call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = (/'U','V','T'/),                            &
         DST_ID      = MOIST,                                      &
         SRC_ID      = GWD,                                        &
                                                        _RC)

    call MAPL_AddConnectivity ( GC,                                          &
         SHORT_NAME  = (/'KH           ', 'KPBL         ', 'KPBL_SC      ',     &
                         'TKE          ', 'TKESHOC      ', 'PDF_A        ',     &
                         'SL2          ', 'SL3          ', 'W2           ',     &
                         'W3           ', 'SLQT         ', 'WQT          ',     &
                         'WSL          ', 'QT2          ', 'QT3          '/),    &
         DST_ID      = MOIST,                                      &
         SRC_ID      = TURBL,                                      &
                                                        _RC)

    call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = (/'TS' /),                                  &
         DST_ID      = MOIST,                                      &
         SRC_ID      = SURF,                                       &
                                                        _RC)

    call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = (/'SNOMAS   ','FRLAND   ','FROCEAN  ',      &
                         'FRLANDICE','FRACI    '/),                &
         DST_ID      = MOIST,                                      &
         SRC_ID      = SURF,                                       &
                                                        _RC)

    call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = (/'T2M ', 'Q2M ', 'TA  ', 'QA  ', 'SH  ',   &
                         'EVAP'                                    &
                       /),                                         &
         DST_ID      = MOIST,                                      &
         SRC_ID      = SURF,                                       &
                                                        _RC)


    !-------------- DONIF Additional Moist Imports


    !Aerosol
    call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = (/'AERO'/),                           &
         DST_ID      =  MOIST,                                     &
         SRC_ID      =  CHEM,                                      &
                                                        _RC)

   call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = (/'TAUOROX'/),                                 &
         DST_ID      =  MOIST,                                     &
         SRC_ID      =  GWD,                                      &
                                                        _RC)

   call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = (/'TAUOROY'/),                                 &
         DST_ID      =  MOIST,                                     &
         SRC_ID      =  GWD,                                      &
                                                        _RC)

   call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = (/'RADLW'/),                                 &
         DST_ID      =  MOIST,                                     &
         SRC_ID      =  RAD,                                      &
                                                       _RC)

   call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = (/'RADSW'/),                                 &
         DST_ID      =  MOIST,                                     &
         SRC_ID      =  RAD,                                      &
                                                       _RC)

   call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = (/'ALH', 'KM ', 'RI '/),                                 &
         DST_ID      =  MOIST,                                     &
         SRC_ID      =  TURBL,                                      &
                                                        _RC)

!EOP

! Disable connectivities of Surface imports that are not supplied by
!  turbulence.
!------------------------------------------------------------------------

     call MAPL_TerminateImport    ( GC,   &
          SHORT_NAME = (/'DEWL ','FRSL ','DDEWL','DFRSL'/),   &
          CHILD      = SURF,           &
          _RC)

! Surface values and their changes: SURF -> TURBL
!------------------------------------------------
     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'SHAT',                                    &
         DST_NAME    = 'SHAT',                                    &
         SRC_ID      = SURF,                                      &
         DST_ID      = TURBL,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'UHAT',                                    &
         DST_NAME    = 'UHAT',                                    &
         SRC_ID      = SURF,                                      &
         DST_ID      = TURBL,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'VHAT',                                    &
         DST_NAME    = 'VHAT',                                    &
         SRC_ID      = SURF,                                      &
         DST_ID      = TURBL,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'QHAT',                                    &
         DST_NAME    = 'QHAT',                                    &
         SRC_ID      = SURF,                                      &
         DST_ID      = TURBL,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'DELSS',                                   &
         DST_NAME    = 'SDEL',                                    &
         SRC_ID      = SURF,                                      &
         DST_ID      = TURBL,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'DELUS',                                   &
         DST_NAME    = 'UDEL',                                    &
         SRC_ID      = SURF,                                      &
         DST_ID      = TURBL,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'DELVS',                                   &
         DST_NAME    = 'VDEL',                                    &
         SRC_ID      = SURF,                                      &
         DST_ID      = TURBL,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'DELQS',                                   &
         DST_NAME    = 'QDEL',                                    &
         SRC_ID      = SURF,                                      &
         DST_ID      = TURBL,                                      &
                                                        _RC)

! Surface fluxes and their derivatives: TURBL -> SURF
!------------------------------------------------
     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'SFLX',                                    &
         DST_NAME    = 'SH',                                      &
         SRC_ID      = TURBL,                                      &
         DST_ID      = SURF,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'UFLX',                                    &
         DST_NAME    = 'TAUX',                                    &
         SRC_ID      = TURBL,                                      &
         DST_ID      = SURF,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'VFLX',                                    &
         DST_NAME    = 'TAUY',                                    &
         SRC_ID      = TURBL,                                      &
         DST_ID      = SURF,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'QFLX',                                    &
         DST_NAME    = 'EVAP',                                    &
         SRC_ID      = TURBL,                                      &
         DST_ID      = SURF,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'SDFL',                                    &
         DST_NAME    = 'DSH',                                     &
         SRC_ID      = TURBL,                                      &
         DST_ID      = SURF,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'UDFL',                                    &
         DST_NAME    = 'DFU',                                     &
         SRC_ID      = TURBL,                                      &
         DST_ID      = SURF,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'VDFL',                                    &
         DST_NAME    = 'DFV',                                     &
         SRC_ID      = TURBL,                                      &
         DST_ID      = SURF,                                      &
                                                        _RC)

     call MAPL_AddConnectivity ( GC,                               &
         SRC_NAME    = 'QDFL',                                    &
         DST_NAME    = 'DEVAP',                                   &
         SRC_ID      = TURBL,                                      &
         DST_ID      = SURF,                                      &
                                                        _RC)

! terminate imports to SURF for SYNCUV
     if ( SYNCUV.ge.1. .or. SEQ_PHYS.ge.1.) then
       call MAPL_TerminateImport    ( GC,  &
          SHORT_NAME = [character(len=5) :: 'UA','VA','SPEED' ], &
          CHILD      = SURF,               &
          _RC)
     endif
! terminate imports to SURF for SYNCTQ
     if ( SYNCTQ.ge.1. .or. SEQ_PHYS.ge.1.) then
       call MAPL_TerminateImport    ( GC,  &
          SHORT_NAME = [character(len=5) :: 'TA','QA' ], &
          CHILD      = SURF,               &
          _RC)
     endif

     if (DO_WAVES/=0) then
       call MAPL_TerminateImport    ( GC,  &
          SHORT_NAME = (/ 'CHARNOCK'/), &
          CHILD      = SURF,               &
          _RC)
     endif

     if (DO_WAVES/=0 .and. DO_SEA_SPRAY/=0) then
       call MAPL_TerminateImport    ( GC,  &
          SHORT_NAME = (/ 'SHFX_SPRAY', 'LHFX_SPRAY'/), &
          CHILD      = TURBL,                           &
          _RC)
     endif

     call MAPL_TerminateImport    ( GC,        &
          SHORT_NAME = (/'TR ' /),             &
          CHILD      = TURBL,                  &
          _RC)

! Moist's after-Moist winds go to Turbulence for computing the mixing
! coefficients under SYNCUV. Turbulence's U/V imports are not terminated;
! they connect to Physics' own U/V imports and are the winds diffused.
! Under SEQUENTIAL_PHYSICS Turbulence is given its state by Physics, so the
! MOIST->TURBL connectivity is skipped and these imports are terminated.
     if ( SEQ_PHYS.lt.1.) then
       call MAPL_AddConnectivity ( GC,                               &
            SHORT_NAME  = (/'UAFMOIST','VAFMOIST'/),                 &
            DST_ID      = TURBL,                                     &
            SRC_ID      = MOIST,                                     &
            _RC)
     else
       call MAPL_TerminateImport    ( GC,  &
          SHORT_NAME = (/'UAFMOIST','VAFMOIST'/), &
          CHILD      = TURBL,              &
          _RC)
       call MAPL_TerminateImport    ( GC,  &
          SHORT_NAME = (/'U','V'/),        &
          CHILD      = TURBL,              &
          _RC)
       call MAPL_TerminateImport    ( GC,  &
          SHORT_NAME = (/'U','V','T'/),    &
          CHILD      = MOIST,              &
          _RC)
     endif

! terminate imports to turb for SYNCTQ
     if ( SYNCTQ.ge.1. .or. SEQ_PHYS.ge.1.) then
       call MAPL_TerminateImport    ( GC,  &
          SHORT_NAME = (/'T ','TH' /),     &
          CHILD      = TURBL,              &
          _RC)
     endif

     call MAPL_TerminateImport    ( GC,    &
          SHORT_NAME = (/'DQLDTTRB','DQIDTTRB'/),          &
          CHILD = MOIST,                   &
          _RC)
     
     call MAPL_TerminateImport    ( GC,    &
          SHORT_NAME = (/'MTR'/),          &
          CHILD = MOIST,                   &
          _RC)

     call MAPL_TerminateImport    ( GC,    &
          SHORT_NAME = (/'DQDT_BL','DTDT_BL'/),          &
          CHILD = MOIST,                   &
          _RC)

! terminate imports to chem for SYNCTQ
     if ( SYNCTQ.eq.1. .or. SEQ_PHYS.ge.1.) then
       call MAPL_TerminateImport  ( GC,    &
          SHORT_NAME = (/'T ','TH'/),      &
          CHILD = CHEM,                    &
          _RC)
     endif

! terminate imports to RAD for SYNCTQ
     if ( SYNCTQ.ge.1. .or. SEQ_PHYS.ge.1.) then
       call MAPL_TerminateImport  ( GC,    &
          SHORT_NAME = (/'T'/),            &
          CHILD = RAD,                     &
          _RC)
     endif

    call MAPL_TimerAdd(GC, name="INITIALIZE"    ,_RC)

! Set a profiling timer for GPU initialization
! --------------------------------------------
#ifdef _CUDA
    call MAPL_TimerAdd(GC, name="-GPUINIT"      ,_RC)
#endif

    call MAPL_TimerAdd(GC, name="RUN"           ,_RC)

    call MAPL_GenericSetServices ( GC, _RC)

    RETURN_(ESMF_SUCCESS)

  end subroutine SetServices


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! !IROUTINE: Initialize -- Initialize method for the composite Physics Gridded Component

! !INTERFACE:

  subroutine Initialize ( GC, IMPORT, EXPORT, CLOCK, RC )

! !ARGUMENTS:

  type(ESMF_GridComp), intent(inout) :: GC     ! Gridded component
  type(ESMF_State),    intent(inout) :: IMPORT ! Import state
  type(ESMF_State),    intent(inout) :: EXPORT ! Export state
  type(ESMF_Clock),    intent(inout) :: CLOCK  ! The clock
  integer, optional,   intent(  out) :: RC     ! Error code

! !DESCRIPTION: The Initialize method of the Physics Composite Gridded Component.
  !  It acts as a driver for the initializtion of the five children: Radiation,
!  Turbulence, Moist, Chem, and Surface. It also sets up the frieldly connections
!  between the children and their sibling Turbulence, as well as with their
!  ``uncles'' Advection and Analysis.
!
!   For the turbulence tracer bundle, U and V come from
!   the import state, S is computed here from T and Z and kept
!   in the export state, the rest are friendlies from MOIST and CHEM.
!
!   The turbulence default behavior is a friendly with a zero flux
!   lower boundary condition and not producing a tendency.
!   Default tracers are put at the end of the bundles with a single
!   call; all others have to be done manually.
!
!   Any of the children`s exports that are friendly to advection or analysis
!   are put in the respective bundles by a single MAPL_Generic call. Remember
!   that friendly exports are were automatically allocated by the children
!   during the initialization sequence of the entire tree below Physics, which
!   is the first thing done here.

!   The increment tracer bundle for Moist is created with empty fields
!   except for those tracers which have explicit tendency Exports.
!   Turbulence's built-in tendencies (SIT, UIT, VIT, QVIT, ...) are Turbulence
!   exports passed up by Physics. Tracer tendencies (TRI_increments::) are
!   only available from Turbulence.
!
!EOP

! ErrLog Variables

  character(len=ESMF_MAXSTR)           :: IAm
  integer                              :: STATUS
  character(len=ESMF_MAXSTR)           :: COMP_NAME

! Local derived type aliases

   type (MAPL_MetaComp),       pointer :: STATE
   type (ESMF_GridComp),       pointer :: GCS(:)
   type (ESMF_State),          pointer :: GIM(:)
   type (ESMF_FieldBundle)             :: BUNDLE, iBUNDLE
   type (ESMF_Field)                   :: TempField
   type (ESMF_Grid)                    :: GRID

   integer                             :: NUM_TRACERS
   integer                             :: I
   integer                             :: NA
   character(len=ESMF_MAXSTR), pointer :: NAMES(:)
   character(len=ESMF_MAXSTR)          :: myNAME
   character(len=ESMF_MAXSTR)          :: fieldname

! Variables needed for GPU initialization

#ifdef _CUDA
   type (ESMF_VM)                      :: VM
   integer                             :: MYID  ! MPI Rank
   integer                             :: NCPUS ! MPI Size
   integer                             :: num_devices
   integer                             :: devicenum, inum
#endif

!=============================================================================

! Begin...

! Get the target components name and set-up traceback handle.
! -----------------------------------------------------------

!define PRINT_STATES

    Iam = "Initialize"
    call ESMF_GridCompGet ( GC, name=COMP_NAME, GRID=GRID, _RC)
    Iam = trim(COMP_NAME) // "::" // Iam

! Get my MAPL_Generic state
!--------------------------

    call MAPL_GetObjectFromGC ( GC, STATE, _RC)

#ifdef _CUDA

! Initialize the GPUs
! -------------------

!! Step One: Get our rank and size
!! -------------------------------

    call ESMF_VmGetCurrent(VM, _RC)

    call ESMF_VmGet(VM, localPet=MYID, petCount=NCPUS, _RC)

!! Step Two: Initialize the GPUs
!! -----------------------------

    call MAPL_TimerOn(STATE,"TOTAL")
    call MAPL_TimerOn(STATE,"INITIALIZE")

    call MAPL_TimerOn(STATE,"-GPUINIT")

    STATUS = cudaGetDeviceCount(num_devices)
    if (STATUS /= 0) then
       write (*,*) "cudaGetDeviceCount failed: ", cudaGetErrorString(STATUS)
       _ASSERT(.FALSE.,'needs informative message')
    end if

    devicenum = mod(MYID, num_devices)

    STATUS = cudaSetDevice(devicenum)
    if (STATUS /= 0) then
       write (*,*) "cudaSetDevice failed: ", cudaGetErrorString(STATUS)
       _ASSERT(.FALSE.,'needs informative message')
    end if

    STATUS = cudaDeviceSetCacheConfig(cudaFuncCachePreferL1)
    if (STATUS /= 0) then
       write (*,*) "cudaDeviceSetCacheConfig failed: ", cudaGetErrorString(STATUS)
       _ASSERT(.FALSE.,'needs informative message')
    end if

    call MAPL_TimerOff(STATE,"-GPUINIT")

    call MAPL_TimerOff(STATE,"INITIALIZE")
    call MAPL_TimerOff(STATE,"TOTAL")

#endif

! Call Initialize for every Child
!--------------------------------

    call MAPL_GenericInitialize ( GC, IMPORT, EXPORT, CLOCK,  _RC)

    call MAPL_TimerOn(STATE,"TOTAL")
    call MAPL_TimerOn(STATE,"INITIALIZE")

#ifdef PRINT_STATES
    call WRITE_PARALLEL ( trim(Iam)//": IMPORT State" )
    if ( MAPL_am_I_root() ) call ESMF_StatePrint ( IMPORT, rc=STATUS )
    call WRITE_PARALLEL ( trim(Iam)//": EXPORT State" )
    if ( MAPL_am_I_root() ) call ESMF_StatePrint ( EXPORT, rc=STATUS )
#endif


! Get children and their im/ex states from my generic state.
!----------------------------------------------------------

    call MAPL_Get ( STATE, GCS=GCS, GIM=GIM, _RC)


!   Fill the turbulence tracer bundle: S, U, and V come from
!   the import state, the rest are friendlies from MOIST and CHEM.
!   For now, only S, U, V, and QV are non-default. Default tracers go last
!   in the bundle. This will have to be done better later by using
!   a default attribute.
!
!   The turbulence default behavior is a friendly with a zero flux
!   boundary condition, Default tracers do not expect a surface values
!   and do not produce produce a tendency or other products.
!
!   Default tracers are put at the end of the bundles with a single
!   call; all others have to be done manually.
! -----------------------------------------------------------------

    call ESMF_StateGet   (GIM(TURBL),  'TR' , BUNDLE,                     _RC)

! S, U, V, TKESHOC and QT2 are not in the bundle; Turbulence diffuses them
! directly from its imports and internal state.

! Add Friendlies from Physics
    call MAPL_GridCompGetFriendlies(GC, "TURBULENCE", BUNDLE, _RC)
! Add Friendlies from Moist (We assume QV is among these, all others are treated as default)
    call MAPL_GridCompGetFriendlies(GCS(MOIST) , "TURBULENCE", BUNDLE, _RC)
! Add Friendlies from Chem (These are default tracers--zero surface flux)
    call MAPL_GridCompGetFriendlies(GCS(CHEM), "TURBULENCE", BUNDLE, _RC)
! Print what is in the BUNDLE
    call ESMF_FieldBundleGet ( BUNDLE, fieldCount=NUM_TRACERS, _RC)
    allocate( NAMES(NUM_TRACERS),STAT=STATUS )
    VERIFY_(STATUS)
    call ESMF_FieldBundleGet ( BUNDLE, fieldNameList=NAMES, _RC)
    do I=1,NUM_TRACERS
       call WRITE_PARALLEL ( trim(NAMES(I))//": in the TURBULENCE Bundle" )
    end do
    deallocate ( NAMES )

! Fill export bundle of child quantities to be advected
!------------------------------------------------------

    call ESMF_StateGet(EXPORT, 'TRADV', BUNDLE, _RC)
! Add Friendlies to DYNAMICS from all children of physics
    call MAPL_GridCompGetFriendlies(GC,  "DYNAMICS", BUNDLE, _RC)
! Add Friendlies to DYNAMICS from all children of physics
    call MAPL_GridCompGetFriendlies(GCS, "DYNAMICS", BUNDLE, _RC)
! Print what is in the BUNDLE
    call ESMF_FieldBundleGet ( BUNDLE, fieldCount=NUM_TRACERS, _RC)
    allocate( NAMES(NUM_TRACERS),STAT=STATUS )
    VERIFY_(STATUS)
    call ESMF_FieldBundleGet ( BUNDLE, fieldNameList=NAMES, _RC)
    do I=1,NUM_TRACERS
       call WRITE_PARALLEL ( trim(NAMES(I))//": in the DYNAMICS Advection Bundle" )
    end do
    deallocate ( NAMES )

! Initialize Water rescale tendency bundle
!--------------------------------------------
    call Initialize_IncBundle_init(GC, EXPORT, EXPORT, H2Oinc, __RC__)

! Fill export bundle of child quantities to be analyzed
!------------------------------------------------------

    call ESMF_StateGet(EXPORT, 'TRANA', BUNDLE, _RC)
! Add Friendlies to MOIST from Physics
    call MAPL_GridCompGetFriendlies(GC, "ANALYSIS", BUNDLE, _RC)
! Add Friendlies ta ANALYSIS from all children of physics
    call MAPL_GridCompGetFriendlies(GCS, "ANALYSIS", BUNDLE, _RC)
! Print what is in the BUNDLE
    call ESMF_FieldBundleGet ( BUNDLE, fieldCount=NUM_TRACERS, _RC)
    allocate( NAMES(NUM_TRACERS),STAT=STATUS )
    VERIFY_(STATUS)
    call ESMF_FieldBundleGet ( BUNDLE, fieldNameList=NAMES, _RC)
    do I=1,NUM_TRACERS
       call WRITE_PARALLEL ( trim(NAMES(I))//": in the ANALYSIS Bundle" )
    end do
    deallocate ( NAMES )

! Fill export bundle of child quantities to go thru CONVECTIVE transport
!  No need for tendencies at this point; scavenging may be controled by
!  field attributes (TBD)
!-----------------------------------------------------------------------

    call ESMF_StateGet       (GIM(MOIST), 'MTR', BUNDLE, _RC)
! Add Friendlies to MOIST from Physics
    call MAPL_GridCompGetFriendlies(GC, "MOIST", BUNDLE, _RC)
! Add Friendlies to MOIST from all children of physics
    call MAPL_GridCompGetFriendlies(GCS, "MOIST", BUNDLE, _RC)
! Print what is in the BUNDLE
    call ESMF_FieldBundleGet ( BUNDLE, fieldCount=NUM_TRACERS, _RC)
    allocate( NAMES(NUM_TRACERS),STAT=STATUS )
    VERIFY_(STATUS)
    call ESMF_FieldBundleGet ( BUNDLE, fieldNameList=NAMES, _RC)
    do I=1,NUM_TRACERS
       call WRITE_PARALLEL ( trim(NAMES(I))//": in the MOIST Convective transport Bundle" )
    end do
    deallocate ( NAMES )

! Fill the moist increments bundles
!----------------------------------

! The original 3D increments:

    call Initialize_IncBundle_init(GC, GIM(MOIST), EXPORT, MTRIinc, __RC__)

#ifdef PRINT_STATES
    call ESMF_StateGet(EXPORT, 'MTRI', iBUNDLE, _RC)

    call WRITE_PARALLEL ( trim(Iam)//": MTRI - Convective Transport and Scavenging 3D Tendency Bundle" )
    if ( MAPL_am_I_root() ) call ESMF_FieldBundlePrint ( iBUNDLE, rc=STATUS )
#endif

! The 2D vertically summed, mass weighted increments:

    call Initialize_IncMBundle_init(GC, GIM(MOIST), EXPORT, __RC__)

#ifdef PRINT_STATES
    call ESMF_StateGet(EXPORT, 'MCHEMTRI', iBUNDLE, _RC)

    call WRITE_PARALLEL ( trim(Iam)//": MCHEMTRI - Convective Transport and Scavenging 2D Tendency Bundle" )
    if ( MAPL_am_I_root() ) call ESMF_FieldBundlePrint ( iBUNDLE, rc=STATUS )
#endif

    call MAPL_TimerOff(STATE,"INITIALIZE")
    call MAPL_TimerOff(STATE,"TOTAL")


! All Done
!---------

    RETURN_(ESMF_SUCCESS)
 end subroutine Initialize

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!BOP

! !IROUTINE: Run -- Run method for the composite Physics Gridded Component

! !INTERFACE:

   subroutine Run ( GC, IMPORT, EXPORT, CLOCK, RC )

! !ARGUMENTS:

  type(ESMF_GridComp), intent(inout) :: GC     ! Gridded component
  type(ESMF_State),    intent(inout) :: IMPORT ! Import state
  type(ESMF_State),    intent(inout) :: EXPORT ! Export state
  type(ESMF_Clock),    intent(inout) :: CLOCK  ! The clock
  integer, optional,   intent(  out) :: RC     ! Error code

! !DESCRIPTION: The run method for the physics calls the children`s
!   run methods. It also prepares inputs and couplings amongst them.
!   Its main outputs are the combined tendencies needed by the dynamics.

!EOP

! ErrLog Variables

   character(len=ESMF_MAXSTR)          :: IAm
   integer                             :: STATUS
   character(len=ESMF_MAXSTR)          :: COMP_NAME

! Local derived type aliases

   type (MAPL_MetaComp),      pointer  :: STATE
   type (MAPL_MetaComp),      pointer  :: CMETA
   type (ESMF_GridComp),      pointer  :: GCS(:)
   type (ESMF_State),         pointer  :: GIM(:)
   type (ESMF_State),         pointer  :: GEX(:)
   type (ESMF_State)                   :: INTERNAL
   type (ESMF_Grid)                    :: grid
   type( ESMF_VM )                     :: VMG

   type (ESMF_Config)                  :: CF
   type (ESMF_FieldBundle)             :: BUNDLE
   character(len=ESMF_MAXSTR),pointer  :: GCNames(:)
   character(len=ESMF_MAXSTR)          :: DUMMY
   integer                             :: I, J, L, K, N
   integer                             :: IM, JM, LM, NQ
   integer                             :: ISPPT,ISKEB
   logical                             :: DO_SPPT,DO_SKEB
   logical                             :: NEED_TOT
   logical                             :: NEED_FRI
   logical                             :: NEED_STN
   logical                             :: DPEDT_PHYS
   real                                :: DT
   logical                             :: DEBUG_SYNCTQ, DEBUG_PHYINC
   real                                :: SYNCUV, SYNCTQ, DOPHYSICS
   real                                :: SEQ_PHYS
   real                                :: HGT_SURFACE

   real, pointer, dimension(:,:,:)     :: S, T, ZLE, PLE, PK, U, V, W
   real, pointer, dimension(:,:,:)     :: DM, DPI, TOT, FRI, TTN, STN,TMP
   real, pointer, dimension(:,:,:)     :: QW, QV, QLLS, QLCN, QILS, QICN, QRAIN, QSNOW, QGRAUPEL
   real, pointer, dimension(:,:,:)     :: ptr3d

   real, pointer, dimension(:,:,:)     :: DUDT
   real, pointer, dimension(:,:,:)     :: DVDT
   real, pointer, dimension(:,:,:)     :: DWDT
   real, pointer, dimension(:,:,:)     :: DTDT
   real, pointer, dimension(:,:,:)     :: DTDTTOT
   real, pointer, dimension(:,:,:)     :: DTDTRAD
   real, pointer, dimension(:,:,:)     :: DPDTPHY
   real, pointer, dimension(:,:,:)     :: DPDT
   real, pointer, dimension(:,:)       :: DMDT
   real, pointer, dimension(:    )     :: PREF

   real, pointer, dimension(:,:,:)     :: DOXDTCHM
   real, pointer, dimension(:,:,:)     :: DQVDTMST, DQVDTTRB, DQVDTCHM
   real, pointer, dimension(:,:,:)     :: DQLDTTRB, DQIDTTRB, TKEIT
   real, pointer, dimension(:,:,:)     :: DQLDTSCL, DQIDTSCL, DQVDTSCL
   real, pointer, dimension(:,:,:)     :: DQLDTMST, DQIDTMST
   real, pointer, dimension(:,:,:)     :: DQRDTMST, DQSDTMST, DQGDTMST
   real, pointer, dimension(:,:,:)     :: DPDTMST,  DPDTTRB
   real, pointer, dimension(:,:,:)     :: DQLMST, DQIMST
   
   real, pointer, dimension(:,:,:)     ::   DQVDT_FILL
   real, pointer, dimension(:,:,:)     :: DQLLSDT_FILL
   real, pointer, dimension(:,:,:)     :: DQLCNDT_FILL
   real, pointer, dimension(:,:,:)     :: DQILSDT_FILL
   real, pointer, dimension(:,:,:)     :: DQICNDT_FILL
   real, pointer, dimension(:,:,:)     ::   DQRDT_FILL
   real, pointer, dimension(:,:,:)     ::   DQSDT_FILL
   real, pointer, dimension(:,:,:)     ::   DQGDT_FILL

   real, pointer, dimension(:,:,:)     :: RNDPERT,RNDPTR
   real, pointer, dimension(:,:,:)     :: SKEBU_WT,SKEBV_WT
   real, pointer, dimension(:,:,:)     :: SKEBU,SKEBV
   real, pointer, dimension(:,:,:)     :: DUDTSTOCH, DVDTSTOCH, DTDTSTOCH, DQVDTSTOCH
   real, pointer, dimension(:,:,:)     :: DQVDTPERT
   real, pointer, dimension(:,:,:)     :: QVPERT, QVUNPERT
   real, pointer, dimension(:,:,:)     :: DTDTUNPERT, DUDTUNPERT, DVDTUNPERT, DQVDTUNPERT
   real, pointer, dimension(:,:,:)     :: TIR, TIM, TIMFRIC, TIT, TIF
   real, pointer, dimension(:,:,:)     :: UIM, VIM, WIM
   real, pointer, dimension(:,:,:)     :: UIT, VIT, SIT
   real, pointer, dimension(:,:,:)     :: UIG, VIG, TIG, TICU
   real, pointer, dimension(:,:,:)     :: FTU, FTV
   real, pointer, dimension(:,:,:)     :: INTDIS, TOPDIS
   real, pointer, dimension(:,:  )     :: SRFDIS

   real, pointer, dimension(:,:  )     :: DQVDTPHYINT, DQLDTPHYINT, DQIDTPHYINT, DOXDTPHYINT
   real, pointer, dimension(:,:  )     :: DQRDTPHYINT, DQSDTPHYINT, DQGDTPHYINT
   real, pointer, dimension(:,:  )     :: DQVDTTRBINT, DQVDTMSTINT, DQVDTCHMINT
   real, pointer, dimension(:,:  )     :: DQLDTMSTINT, DQIDTMSTINT, DOXDTCHMINT
   real, pointer, dimension(:,:  )     :: DQRDTMSTINT, DQSDTMSTINT, DQGDTMSTINT
   real, pointer, dimension(:,:  )     :: PERAD,PETRB,PEMST,PEFRI,PEGWD,PECUF
   real, pointer, dimension(:,:  )     :: PEPHY
   real, pointer, dimension(:,:  )     :: KEPHY
   real, pointer, dimension(:,:  )     :: AREA

   real*8, allocatable, dimension(:,:,:) :: ple_new

   character(len=ESMF_MAXSTR), allocatable  :: NAMES(:)



! SYNCTQ & UV pointers
   real, pointer, dimension(:,:,:)     :: UAFMOIST, VAFMOIST,  SAFMOIST, TAFMOIST, QAFMOIST, THAFMOIST
   real, pointer, dimension(:,:)       ::  UFORSURF, VFORSURF, TFORSURF, QFORSURF, SPD4SURF
   real, pointer, dimension(:,:,:)     ::  UFORCHEM, VFORCHEM, TFORCHEM, THFORCHEM
   real, pointer, dimension(:,:,:)     ::                      TFORTURB, THFORTURB, SFORTURB
   real, pointer, dimension(:,:,:)     ::                      TFORRAD
   real, pointer, dimension(:,:,:)     :: UAFDIFFUSE, VAFDIFFUSE
   real, pointer, dimension(:,:,:)     :: SAFDIFFUSE, SAFUPDATE

   real, allocatable, dimension(:,:,:) :: TMP3D
   real, allocatable, dimension(:,:,:) :: HGT
   real, allocatable, dimension(:,:,:) :: TDPOLD, TDPNEW
   real, allocatable, dimension(:,:,:) :: TFORQS
   real, allocatable, dimension(:,:)   :: qs,pmean

   logical :: isPresent, SCM_NO_RAD
   real, allocatable, target :: zero(:,:,:)

   real(kind=MAPL_R8), allocatable, dimension(:,:) :: sumdq
   real(kind=MAPL_R8), allocatable, dimension(:,:) ::  dpe
   real(kind=MAPL_R8), allocatable, dimension(:,:,:) :: dq

   real, pointer, dimension(:,:,:)     :: DTDT_BL, DQDT_BL
   real, pointer, dimension(:,:)       :: LONS, LATS
   real, pointer, dimension(:,:)       :: PTR2D
   real(kind=8) :: t1, t2

   real*8, allocatable, dimension(:,:)   :: sum_qdp_b4
   real*8, allocatable, dimension(:,:)   :: sum_qdp_af
   real,   allocatable, dimension(:,:,:) ::     qdp_b4
   real,   allocatable, dimension(:,:,:) ::     qdp_af
   real,   allocatable, dimension(:,:,:) ::    ple_mst
   real,   allocatable, dimension(:,:,:) ::     dp_mst
   real,   allocatable, dimension(:,:)   :: qdp_b4_int
   real,   allocatable, dimension(:,:)   :: qdp_af_int

   real*8                                ::       gamma
   real*8                                ::  qdp_b4_ave
   real*8                                ::  qdp_af_ave

!=============================================================================

! Begin...

! Get the target components name and set-up traceback handle.
! -----------------------------------------------------------

    Iam = "Run"
    call ESMF_GridCompGet ( GC, name=COMP_NAME, VM=VMG, config=CF, _RC)
    Iam = trim(COMP_NAME) // "::" // Iam

    call ESMF_GridCompGet ( GC, grid=grid, _RC)

! Get my internal MAPL_Generic state
!-----------------------------------

    call MAPL_GetObjectFromGC ( GC, STATE, _RC)

    call MAPL_TimerOn(STATE,"TOTAL")
    call MAPL_TimerOn(STATE,"RUN")

    call MAPL_GetResource(STATE, SCM_NO_RAD, Label="SCM_NO_RAD:", default=.FALSE., _RC)

    call MAPL_GetResource(STATE, DPEDT_PHYS, Label="DPEDT_PHYS:", default=.TRUE., _RC)

! Get the children`s states from the generic state
!-------------------------------------------------

    call MAPL_Get ( STATE,   &
        GCS=GCS, GIM=GIM, GEX=GEX,       &
        IM = IM, JM = JM, LM = LM,       &
        LONS=LONS, LATS=LATS,            &
        GCNames = GCNames,               &
        INTERNAL_ESMF_STATE = INTERNAL,  &
                               _RC)

    call ESMF_ConfigGetAttribute(CF, DT, Label="RUN_DT:" , _RC)

    call ESMF_ConfigGetAttribute(CF, ISPPT, Label="SPPT:", DEFAULT = 0 , _RC)
    DO_SPPT = (ISPPT/=0)
    call ESMF_ConfigGetAttribute(CF, ISKEB, Label="SKEB:", DEFAULT = 0 , _RC)
    DO_SKEB = (ISKEB/=0)

    call ESMF_StateGet (EXPORT, 'TRADV', BUNDLE, _RC)

    allocate(zero(IM,JM,LM),stat=status)
    VERIFY_(status)
    zero = 0.0

    call ESMFL_BundleGetPointertoData( BUNDLE,'Q'   ,QV  , _RC)
    call ESMFL_BundleGetPointertoData( BUNDLE,'QLLS',QLLS, _RC)
    call ESMFL_BundleGetPointertoData( BUNDLE,'QLCN',QLCN, _RC)
    call ESMFL_BundleGetPointertoData( BUNDLE,'QILS',QILS, _RC)
    call ESMFL_BundleGetPointertoData( BUNDLE,'QICN',QICN, _RC)
    call ESMF_FieldBundleGet ( BUNDLE, fieldName='QRAIN', isPresent=isPresent, RC=STATUS)
    if (isPresent) then
       call ESMFL_BundleGetPointerToData( BUNDLE, 'QRAIN', QRAIN, _RC)
    else
       QRAIN => zero
    end if
    call ESMF_FieldBundleGet ( BUNDLE, fieldName='QSNOW', isPresent=isPresent, RC=STATUS)
    if (isPresent) then
       call ESMFL_BundleGetPointerToData( BUNDLE, 'QSNOW', QSNOW, _RC)
    else
       QSNOW => zero
    end if
    call ESMF_FieldBundleGet ( BUNDLE, fieldName='QGRAUPEL', isPresent=isPresent, RC=STATUS)
    if (isPresent) then
       call ESMFL_BundleGetPointerToData( BUNDLE, 'QGRAUPEL', QGRAUPEL, _RC)
    else
       QGRAUPEL => zero
    end if

! Get Global PHYSICS Parameters
! -----------------------------
    call MAPL_GetResource(STATE, SYNCUV,    'SYNCUV:',    DEFAULT= 1.0, _RC)
    call MAPL_GetResource(STATE, SYNCTQ,    'SYNCTQ:',    DEFAULT= 1.0, _RC)
    call MAPL_GetResource(STATE, SEQ_PHYS,  'SEQUENTIAL_PHYSICS:', DEFAULT= 0.0, _RC)
    call MAPL_GetResource(STATE, DEBUG_SYNCTQ, Label="DEBUG_SYNCTQ:", DEFAULT= .false., _RC)
    call MAPL_GetResource(STATE, DEBUG_PHYINC, Label="DEBUG_PHYINC:", DEFAULT= .false., _RC)
    call MAPL_GetResource(STATE, DOPHYSICS, 'DOPHYSICS:', DEFAULT= 1.0, _RC)
                    HGT_SURFACE = 50.0
    if (config_of(STATE, 'SFC', LM) /= CFG_KROK) HGT_SURFACE =  0.0
    call MAPL_GetResource(STATE, HGT_SURFACE, Label="HGT_SURFACE:", DEFAULT= HGT_SURFACE, RC=STATUS)
    VERIFY_(STATUS)


! Pointers to Imports
!--------------------

    call MAPL_GetPointer(IMPORT,  U,       'U'      , _RC)
    call MAPL_GetPointer(IMPORT,  V,       'V'      , _RC)
    call MAPL_GetPointer(IMPORT,  W,       'W'      , _RC)
    call MAPL_GetPointer(IMPORT,  T,       'T'      , _RC)
    call MAPL_GetPointer(IMPORT,  S,       'S'      , _RC)
    call MAPL_GetPointer(IMPORT,  ZLE,     'ZLE'    , _RC)
    call MAPL_GetPointer(IMPORT,  PLE,     'PLE'    , _RC)
    call MAPL_GetPointer(IMPORT,  AREA,    'AREA'   , _RC)

    allocate(DM(IM,JM,LM),stat=STATUS)
    VERIFY_(STATUS)
    DM = (PLE(:,:,1:LM)-PLE(:,:,0:LM-1))/MAPL_GRAV

    allocate(DPI(IM,JM,LM),stat=STATUS)
    VERIFY_(STATUS)
    DPI = 1./(PLE(:,:,1:LM)-PLE(:,:,0:LM-1))

    allocate( TDPOLD(IM,JM,LM),stat=STATUS )
    VERIFY_(STATUS)
    TDPOLD = T(:,:,1:LM) / DPI

    allocate( TMP3D(IM,JM,LM),stat=STATUS )
    VERIFY_(STATUS)

! Get fill negative export pointers if requested
! ----------------------------------------------
    call MAPL_GetPointer(EXPORT,   DQVDT_FILL,   'DQVDT_FILL_PHYS0', _RC)
    call MAPL_GetPointer(EXPORT, DQLLSDT_FILL, 'DQLLSDT_FILL_PHYS0', _RC)
    call MAPL_GetPointer(EXPORT, DQLCNDT_FILL, 'DQLCNDT_FILL_PHYS0', _RC)
    call MAPL_GetPointer(EXPORT, DQILSDT_FILL, 'DQILSDT_FILL_PHYS0', _RC)
    call MAPL_GetPointer(EXPORT, DQICNDT_FILL, 'DQICNDT_FILL_PHYS0', _RC)
    call MAPL_GetPointer(EXPORT,   DQRDT_FILL,   'DQRDT_FILL_PHYS0', _RC)
    call MAPL_GetPointer(EXPORT,   DQSDT_FILL,   'DQSDT_FILL_PHYS0', _RC)
    call MAPL_GetPointer(EXPORT,   DQGDT_FILL,   'DQGDT_FILL_PHYS0', _RC)

! Cleanup negative water species
! ------------------------------
    call FILLQ2ZERO( QV      , DM, DT=DT, DQDT=  DQVDT_FILL, WARNING_LABEL="QV Before Physics"  , VM=VMG, _RC)
    call FILLQ2ZERO( QLLS    , DM, DT=DT, DQDT=DQLLSDT_FILL, WARNING_LABEL="QLLS Before Physics", VM=VMG, _RC)
    call FILLQ2ZERO( QLCN    , DM, DT=DT, DQDT=DQLCNDT_FILL, WARNING_LABEL="QLCN Before Physics", VM=VMG, _RC)
    call FILLQ2ZERO( QILS    , DM, DT=DT, DQDT=DQILSDT_FILL, WARNING_LABEL="QILS Before Physics", VM=VMG, _RC)
    call FILLQ2ZERO( QICN    , DM, DT=DT, DQDT=DQICNDT_FILL, WARNING_LABEL="QICN Before Physics", VM=VMG, _RC)
    call FILLQ2ZERO( QRAIN   , DM, DT=DT, DQDT=  DQRDT_FILL, WARNING_LABEL="QR Before Physics"  , VM=VMG, _RC)
    call FILLQ2ZERO( QSNOW   , DM, DT=DT, DQDT=  DQSDT_FILL, WARNING_LABEL="QS Before Physics"  , VM=VMG, _RC)
    call FILLQ2ZERO( QGRAUPEL, DM, DT=DT, DQDT=  DQGDT_FILL, WARNING_LABEL="QG Before Physics"  , VM=VMG, _RC)

! Initialize Passive Tracer QW
! ----------------------------
    call MAPL_GetPointer(INTERNAL, QW, 'QW', _RC)
    QW = QV+QLLS+QLCN+QILS+QICN+QRAIN+QSNOW+QGRAUPEL

! Pointers to Exports
!--------------------

    call MAPL_GetPointer(EXPORT, DUDT,     'DUDT'    , _RC)
    call MAPL_GetPointer(EXPORT, DVDT,     'DVDT'    , _RC)
    call MAPL_GetPointer(EXPORT, DWDT,     'DWDT'    , _RC)
    call MAPL_GetPointer(EXPORT, DTDT,     'DTDT'    , _RC)
    call MAPL_GetPointer(EXPORT, DTDTTOT,  'DTDTTOT' , _RC)
    call MAPL_GetPointer(EXPORT, DTDTRAD,  'DTDTRAD' , _RC)
    call MAPL_GetPointer(EXPORT, DPDTPHY,  'DPDTPHY' , _RC)
    call MAPL_GetPointer(EXPORT, DPDT,     'DPEDT'   , _RC)
    call MAPL_GetPointer(EXPORT, DMDT,     'DMDT'    , _RC)
    call MAPL_GetPointer(EXPORT, TIT,      'TIT'     , _RC)
    call MAPL_GetPointer(EXPORT, TIM,      'TIM'     , _RC)
    call MAPL_GetPointer(EXPORT, TIMFRIC,  'TIMFRIC' , _RC)
    call MAPL_GetPointer(EXPORT, TIF,      'TIF'     , _RC)
    call MAPL_GetPointer(EXPORT, FTU,      'FTU'     , _RC)
    call MAPL_GetPointer(EXPORT, FTV,      'FTV'     , _RC)
    call MAPL_GetPointer(EXPORT, KEPHY,    'KEPHY'   , _RC)
    call MAPL_GetPointer(EXPORT, PEPHY,    'PEPHY'   , _RC)
    call MAPL_GetPointer(EXPORT, PERAD,    'PERAD'   , _RC)
    call MAPL_GetPointer(EXPORT, PETRB,    'PETRB'   , _RC)
    call MAPL_GetPointer(EXPORT, PEMST,    'PEMST'   , _RC)
    call MAPL_GetPointer(EXPORT, PEFRI,    'PEFRI'   , _RC)
    call MAPL_GetPointer(EXPORT, PEGWD,    'PEGWD'   , _RC)
    call MAPL_GetPointer(EXPORT, PECUF,    'PECUF'   , _RC)

    call MAPL_GetPointer(EXPORT, DQVDTMSTINT, 'DQVDTMSTINT', _RC)
    call MAPL_GetPointer(EXPORT, DQLDTMSTINT, 'DQLDTMSTINT', _RC)
    call MAPL_GetPointer(EXPORT, DQIDTMSTINT, 'DQIDTMSTINT', _RC)
    call MAPL_GetPointer(EXPORT, DQRDTMSTINT, 'DQRDTMSTINT', _RC)
    call MAPL_GetPointer(EXPORT, DQSDTMSTINT, 'DQSDTMSTINT', _RC)
    call MAPL_GetPointer(EXPORT, DQGDTMSTINT, 'DQGDTMSTINT', _RC)

    call MAPL_GetPointer(EXPORT, DQVDTTRBINT, 'DQVDTTRBINT', _RC)

    call MAPL_GetPointer(EXPORT, DQVDTCHMINT, 'DQVDTCHMINT', _RC)
    call MAPL_GetPointer(EXPORT, DOXDTCHMINT, 'DOXDTCHMINT', _RC)

    call MAPL_GetPointer(EXPORT, DQVDTPHYINT, 'DQVDTPHYINT', _RC)
    call MAPL_GetPointer(EXPORT, DQLDTPHYINT, 'DQLDTPHYINT', _RC)
    call MAPL_GetPointer(EXPORT, DQIDTPHYINT, 'DQIDTPHYINT', _RC)
    call MAPL_GetPointer(EXPORT, DQRDTPHYINT, 'DQRDTPHYINT', _RC)
    call MAPL_GetPointer(EXPORT, DQSDTPHYINT, 'DQSDTPHYINT', _RC)
    call MAPL_GetPointer(EXPORT, DQGDTPHYINT, 'DQGDTPHYINT', _RC)
    call MAPL_GetPointer(EXPORT, DOXDTPHYINT, 'DOXDTPHYINT', _RC)

! Get and allocate pointers to Exports that have been put in turbulence
!   bundle, as well as the required tendencies in the children`s exports.
!------------------------------------------------------------------------

    if(associated(DUDT)) then
       call MAPL_GetPointer(EXPORT     ,   UIT,     'UIT', alloc=.true., _RC)
       call MAPL_GetPointer(GEX(MOIST) ,   UIM,    'DUDT', alloc=.true., _RC)
       call MAPL_GetPointer(GEX(GWD)   ,   UIG,    'DUDT', alloc=.true., _RC)
    end if

    if(associated(DVDT)) then
       call MAPL_GetPointer(EXPORT     ,   VIT,     'VIT', alloc=.true., _RC)
       call MAPL_GetPointer(GEX(MOIST) ,   VIM,    'DVDT', alloc=.true., _RC)
       call MAPL_GetPointer(GEX(GWD)   ,   VIG,    'DVDT', alloc=.true., _RC)
    end if

    if(associated(DWDT)) then
       call MAPL_GetPointer(GEX(MOIST) ,   WIM,    'DWDT', alloc=.true., _RC)
    end if

    if(associated(DTDT) .or. associated(TIM) .or. associated(DTDTTOT)) then
       call MAPL_GetPointer(GEX(MOIST) ,   TTN,   'DTDT', alloc=.true., _RC)
    end if

    if(associated(DTDT) .or. associated(TIT) .or. associated(DTDTTOT)) then
       call MAPL_GetPointer(EXPORT     ,   SIT,     'SIT', alloc=.true., _RC)
    end if

    if(associated(DTDT) .or. associated(DTDTRAD) .or. associated(DTDTTOT)) then
       call MAPL_GetPointer(GEX(RAD ) ,    TIR,    'DTDT', alloc=.true., _RC)
    end if

    if(associated(DTDT) .or. associated(TIF) .or. associated(DTDTTOT)) then
       call MAPL_GetPointer(GEX(TURBL), INTDIS,  'INTDIS', alloc=.true., _RC)
       call MAPL_GetPointer(GEX(TURBL), TOPDIS,  'TOPDIS', alloc=.true., _RC)
       call MAPL_GetPointer(GEX(TURBL), SRFDIS,  'SRFDIS', alloc=.true., _RC)
       call MAPL_GetPointer(GEX(GWD ) ,    TIG,    'DTDT', alloc=.true., _RC)
       call MAPL_GetPointer(GEX(MOIST),   TICU,'DTDTFRIC', alloc=.true., _RC)
    end if
    
       call MAPL_GetPointer ( EXPORT,     DQVDTTRB, 'QVIT',     alloc=.true., _RC)
       call MAPL_GetPointer ( EXPORT,     DQLDTTRB, 'QLLSIT',   alloc=.true., _RC)
       call MAPL_GetPointer ( EXPORT,     DQIDTTRB, 'QILSIT',   alloc=.true., _RC)
       call MAPL_GetPointer ( EXPORT,     TKEIT,   'TKESHOCIT', alloc=.true., _RC)
       call MAPL_GetPointer ( GEX(TURBL), DPDTTRB , 'DPDTTRB',  alloc=.true., _RC)
       call MAPL_GetPointer ( GEX(MOIST), DPDTMST , 'DPDTMST',  alloc=.true., _RC)
       call MAPL_GetPointer ( GEX(MOIST), DQVDTMST, 'DQDT',     alloc=.true., _RC)
       call MAPL_GetPointer ( GEX(CHEM),  DQVDTCHM, 'H2O_TEND', alloc=.true., _RC)
       call MAPL_GetPointer ( GEX(MOIST), DQLDTMST, 'DQLDT',    alloc=.true., _RC)
       call MAPL_GetPointer ( GEX(MOIST), DQIDTMST, 'DQIDT',    alloc=.true., _RC)
       call MAPL_GetPointer ( GEX(MOIST), DQRDTMST, 'DQRDT',    alloc=.true., _RC)
       call MAPL_GetPointer ( GEX(MOIST), DQSDTMST, 'DQSDT',    alloc=.true., _RC)
       call MAPL_GetPointer ( GEX(MOIST), DQGDTMST, 'DQGDT',    alloc=.true., _RC)

       ! Pass Turbulence QL, QI tendencies to Moist Import state
       call MAPL_GetPointer ( GIM(MOIST), DQLMST, 'DQLDTTRB', RC=STATUS)
       DQLMST = DQLDTTRB
       call MAPL_GetPointer ( GIM(MOIST), DQIMST, 'DQLDTTRB', RC=STATUS)
       DQIMST = DQIDTTRB
       
       call MAPL_GetPointer (EXPORT, DQVDTSCL, 'DQVDTSCL', _RC)
       call MAPL_GetPointer (EXPORT, DQLDTSCL, 'DQLDTSCL', _RC)
       call MAPL_GetPointer (EXPORT, DQIDTSCL, 'DQIDTSCL', _RC)
    if (DO_SPPT) then
       call MAPL_GetPointer (EXPORT, RNDPTR,    'RNDPTR',    _RC)
       call MAPL_GetPointer (EXPORT, DTDTUNPERT, 'DTDTUNPERT',   _RC)
       call MAPL_GetPointer (EXPORT, DUDTUNPERT, 'DUDTUNPERT',  _RC)
       call MAPL_GetPointer (EXPORT, DVDTUNPERT, 'DVDTUNPERT',  _RC)
       call MAPL_GetPointer (EXPORT, DQVDTUNPERT, 'DQVDTUNPERT',   _RC)
       call MAPL_GetPointer (EXPORT, DQVDTPERT, 'DQVDTPERT',  _RC)
       call MAPL_GetPointer (EXPORT, QVUNPERT,  'QVUNPERT',   _RC)
       call MAPL_GetPointer (EXPORT, QVPERT,    'QVPERT',     _RC)
       call MAPL_GetPointer (EXPORT, DUDTSTOCH, 'DUDTSTOCH', _RC)
       call MAPL_GetPointer (EXPORT, DVDTSTOCH, 'DVDTSTOCH', _RC)
       call MAPL_GetPointer (EXPORT, DTDTSTOCH, 'DTDTSTOCH', _RC)
       call MAPL_GetPointer (EXPORT, DQVDTSTOCH, 'DQVDTSTOCH', _RC)
    endif
    if (DO_SKEB) then
       call MAPL_GetPointer (EXPORT, SKEBU,    'SKEBU',    alloc=.true., _RC)
       call MAPL_GetPointer (EXPORT, SKEBV,    'SKEBV',    alloc=.true., _RC)
    endif

    if(associated(DOXDTCHMINT)) then
       call MAPL_GetPointer ( GEX(CHEM),  DOXDTCHM,  'OX_TEND', alloc=.true., _RC)
    end if

!----------------------

    if ( DOPHYSICS.eq.1. ) then

     if ( (SYNCTQ.ge.1.) .OR. (SYNCUV.ge.1.) ) then
      !  Will need PK to get from T to TH and back
      allocate(PK(IM,JM,LM),stat=STATUS);VERIFY_(STATUS)
      PK = ((0.5*(PLE(:,:,0:LM-1)+PLE(:,:,1:LM))) / MAPL_P00)**MAPL_KAPPA
      if ( HGT_SURFACE .gt. 0.0 ) then
         allocate(HGT(IM,JM,LM+1),stat=STATUS);VERIFY_(STATUS)
         do k = 1,LM+1
           HGT(:,:,k) = (ZLE(:,:,k-1) - ZLE(:,:,LM))
         enddo
      endif
     endif

! Gravity Wave Drag
!  (must be first to use Q from dynamics,
!    as it was when it was in superdyn.)
!----------------------------------------

    I=GWD
    call MAPL_TimerOn (STATE,GCNames(I))
     t1 = MPI_Wtime(status); VERIFY_(STATUS)
     call ESMF_GridCompRun (GCS(I), importState=GIM(I), exportState=GEX(I), clock=CLOCK, userRC=STATUS ); VERIFY_(STATUS)
     t2 = MPI_Wtime(status); VERIFY_(STATUS)
     call MAPL_GetPointer (EXPORT, PTR2D, 'TIME_IN_GWD', _RC)
     if (associated(PTR2D)) PTR2D = t2-t1
     call MAPL_GenericRunCouplers (STATE, I,        CLOCK,    _RC)
    call MAPL_TimerOff(STATE,GCNames(I))

    if ( SEQ_PHYS.ge.1. ) then

! Sequential fast/slow physics: SURF1 -> TURBL1 -> MOIST -> TURBL2 -> SURF2 -> TURBL3 -> CHEM -> RAD
!----------------------------------------------------------------------------------------------------
     call SequentialStages ( STATE, GCS, GIM, GEX, EXPORT, CLOCK, GCNames, VMG,   &
                             IM, JM, LM, DT, HGT_SURFACE, DEBUG_PHYINC,           &
                             associated(DUDT), associated(DVDT),                  &
                             U, V, T, S, ZLE, PLE, DM, DPI,                       &
                             QV, QLLS, QLCN, QILS, QICN, QRAIN, QSNOW, QGRAUPEL,  &
                             UIG, VIG, TIG, UIM, VIM, TTN, UIT, VIT, SIT, _RC)

    else

! Moist Processes
!----------------

    call Initialize_IncBundle_run( GIM(MOIST), EXPORT, MTRIinc, __RC__)  ! 3D non-weighted
    call Initialize_IncMBundle_run(GIM(MOIST), EXPORT, DM=DM,   __RC__)  ! 2D mass-weighted

    I=MOIST

    call MAPL_TimerOn (STATE,GCNames(I))
     t1 = MPI_Wtime(status); VERIFY_(STATUS)
     call ESMF_GridCompRun (GCS(I), importState=GIM(I), exportState=GEX(I), clock=CLOCK, userRC=STATUS ); VERIFY_(STATUS)
     t2 = MPI_Wtime(status); VERIFY_(STATUS)
     call MAPL_GetPointer (EXPORT, PTR2D, 'TIME_IN_MST', _RC)
     if (associated(PTR2D)) PTR2D = t2-t1
     call MAPL_GenericRunCouplers (STATE, I,        CLOCK,    _RC)
    call MAPL_TimerOff(STATE,GCNames(I))

! Get fill negative export pointers if requested
! ----------------------------------------------
    call MAPL_GetPointer(EXPORT,   DQVDT_FILL,   'DQVDT_FILL_AFMST', _RC)
    call MAPL_GetPointer(EXPORT, DQLLSDT_FILL, 'DQLLSDT_FILL_AFMST', _RC)
    call MAPL_GetPointer(EXPORT, DQLCNDT_FILL, 'DQLCNDT_FILL_AFMST', _RC)
    call MAPL_GetPointer(EXPORT, DQILSDT_FILL, 'DQILSDT_FILL_AFMST', _RC)
    call MAPL_GetPointer(EXPORT, DQICNDT_FILL, 'DQICNDT_FILL_AFMST', _RC)
    call MAPL_GetPointer(EXPORT,   DQRDT_FILL,   'DQRDT_FILL_AFMST', _RC)
    call MAPL_GetPointer(EXPORT,   DQSDT_FILL,   'DQSDT_FILL_AFMST', _RC)
    call MAPL_GetPointer(EXPORT,   DQGDT_FILL,   'DQGDT_FILL_AFMST', _RC)

! Cleanup negative water species
! ------------------------------
    call FILLQ2ZERO( QV      , DM, DT=DT, DQDT=  DQVDT_FILL, WARNING_LABEL="QV After Moist"  , VM=VMG, _RC)
    call FILLQ2ZERO( QLLS    , DM, DT=DT, DQDT=DQLLSDT_FILL, WARNING_LABEL="QLLS After Moist", VM=VMG, _RC)
    call FILLQ2ZERO( QLCN    , DM, DT=DT, DQDT=DQLCNDT_FILL, WARNING_LABEL="QLCN After Moist", VM=VMG, _RC)
    call FILLQ2ZERO( QILS    , DM, DT=DT, DQDT=DQILSDT_FILL, WARNING_LABEL="QILS After Moist", VM=VMG, _RC)
    call FILLQ2ZERO( QICN    , DM, DT=DT, DQDT=DQICNDT_FILL, WARNING_LABEL="QICN After Moist", VM=VMG, _RC)
    call FILLQ2ZERO( QRAIN   , DM, DT=DT, DQDT=  DQRDT_FILL, WARNING_LABEL="QR After Moist"  , VM=VMG, _RC)
    call FILLQ2ZERO( QSNOW   , DM, DT=DT, DQDT=  DQSDT_FILL, WARNING_LABEL="QS After Moist"  , VM=VMG, _RC)
    call FILLQ2ZERO( QGRAUPEL, DM, DT=DT, DQDT=  DQGDT_FILL, WARNING_LABEL="QG After Moist"  , VM=VMG, _RC)

    call MAPL_GetObjectFromGC ( GCS(I), CMETA, _RC)

    call Compute_IncBundle( GIM(MOIST), EXPORT, MTRIinc, STATE, __RC__)  ! 3D non-weighted
    call Compute_IncMBundle(GIM(MOIST), EXPORT, CMETA, DM=DM,   __RC__)  ! 2D mass-weighted

!  SYNCUV - Stage 1 SYNC of U/V
!--------------------------------------
    if ( SYNCUV.ge.1. ) then
    ! From Moist
     call MAPL_GetPointer ( GEX(MOIST),  UAFMOIST,  'UAFMOIST', _RC)
     call MAPL_GetPointer ( GEX(MOIST),  VAFMOIST,  'VAFMOIST', _RC)
    ! For SURF
     call MAPL_GetPointer ( GIM(SURF),  UFORSURF,  'UA',    _RC)
     call MAPL_GetPointer ( GIM(SURF),  VFORSURF,  'VA',    _RC)
     call MAPL_GetPointer ( GIM(SURF),  SPD4SURF,  'SPEED', _RC)
     if ( HGT_SURFACE .gt. 0.0 ) then
       call VertInterp(UFORSURF,UAFMOIST,-HGT,-HGT_SURFACE, _RC)
       call VertInterp(VFORSURF,VAFMOIST,-HGT,-HGT_SURFACE, _RC)
     else
       UFORSURF = UAFMOIST(:,:,LM)
       VFORSURF = VAFMOIST(:,:,LM)
     endif
     SPD4SURF = SQRT( UFORSURF*UFORSURF + VFORSURF*VFORSURF )
    ! TURBL gets UAFMOIST/VAFMOIST directly from MOIST (see SetServices)
    endif

!  SYNCTQ - Stage 1 SYNC of T/Q and U/V
!--------------------------------------
    if ( SYNCTQ.ge.1. ) then
     call MAPL_GetPointer(GIM(MOIST), DTDT_BL, 'DTDT_BL', alloc = .true. ,_RC)
     call MAPL_GetPointer(GIM(MOIST), DQDT_BL, 'DQDT_BL', alloc = .true. ,_RC)
    ! From Moist
     call MAPL_GetPointer ( GEX(MOIST),  TAFMOIST,  'TAFMOIST', _RC)
     call MAPL_GetPointer ( GEX(MOIST), THAFMOIST, 'THAFMOIST', _RC)
     call MAPL_GetPointer ( GEX(MOIST),  QAFMOIST,  'QAFMOIST', _RC)
    ! Boundary Layer Tendencies for GF
     DTDT_BL=TAFMOIST
     DQDT_BL=QV
    ! For SURF
     call MAPL_GetPointer ( GIM(SURF),  TFORSURF,  'TA',    _RC)
     call MAPL_GetPointer ( GIM(SURF),  QFORSURF,  'QA',    _RC)
     call MAPL_GetPointer ( GIM(SURF),  SPD4SURF,  'SPEED', _RC)
     if ( HGT_SURFACE .gt. 0.0 ) then
       call VertInterp(TFORSURF,TAFMOIST,-HGT,-HGT_SURFACE, _RC)
       call VertInterp(QFORSURF,QAFMOIST,-HGT,-HGT_SURFACE, positive_definite=.true., _RC)
     else
       TFORSURF = TAFMOIST(:,:,LM)
       QFORSURF = QAFMOIST(:,:,LM)
     endif
    ! For CHEM
     if ( SYNCTQ.eq.1. ) then
       call MAPL_GetPointer ( GIM(CHEM), TFORCHEM,   'T',  _RC)
       call MAPL_GetPointer ( GIM(CHEM), THFORCHEM,  'TH', _RC)
        TFORCHEM =  TAFMOIST
       THFORCHEM = THAFMOIST
     endif
    ! For TURBL
     call MAPL_GetPointer ( GIM(TURBL), TFORTURB,   'T', _RC)
     call MAPL_GetPointer ( GIM(TURBL), THFORTURB, 'TH', _RC)
      TFORTURB =  TAFMOIST
     THFORTURB = THAFMOIST
     ! Physics' own S import; MAPL connects Turbulence's S import to it
     SFORTURB => S
     call MAPL_GetPointer ( GEX(MOIST),  SAFMOIST,  'SAFMOIST', _RC)
      SFORTURB = SAFMOIST
    endif

    if (DEBUG_SYNCTQ) then
       if ( SYNCTQ.ge.1. ) then
         call MAPL_MaxMin('DEBUG S: SFORTURB', SFORTURB)
         call MAPL_MaxMin('SYNCTQ: TAFMOIST', TAFMOIST)
         call MAPL_MaxMin('SYNCTQ: QAFMOIST', QAFMOIST)
         call MAPL_MaxMin('SYNCTQ: TFORSURF', TFORSURF)
         call MAPL_MaxMin('SYNCTQ: QFORSURF', QFORSURF)
       endif
       if ( SYNCUV.ge.1. ) then
         call MAPL_MaxMin('SYNCTQ: UFORSURF', UFORSURF)
         call MAPL_MaxMin('SYNCTQ: VFORSURF', VFORSURF)
       endif
       call MAPL_GetPointer ( GIM(SURF), PTR2D, 'TPREC', _RC)
       call MAPL_MaxMin('SYNCTQ: TPREC   ', PTR2D)
       call MAPL_GetPointer ( GIM(SURF), PTR2D, 'CN_PRCP', _RC)
       call MAPL_MaxMin('SYNCTQ: CN_PRCP ', PTR2D)
       call MAPL_GetPointer ( GIM(SURF), PTR2D, 'PCU', _RC)
       call MAPL_MaxMin('SYNCTQ: PCU     ', PTR2D)
       call MAPL_GetPointer ( GIM(SURF), PTR2D, 'PLS', _RC)
       call MAPL_MaxMin('SYNCTQ: PLS     ', PTR2D)
       call MAPL_GetPointer ( GIM(SURF), PTR2D, 'SNO', _RC)
       call MAPL_MaxMin('SYNCTQ: SNO     ', PTR2D)
       call MAPL_GetPointer ( GIM(SURF), PTR2D, 'ICE', _RC)
       call MAPL_MaxMin('SYNCTQ: ICE     ', PTR2D)
       call MAPL_GetPointer ( GIM(SURF), PTR2D, 'FRZR', _RC)
       call MAPL_MaxMin('SYNCTQ: FRZR    ', PTR2D)
    endif

! Surface Stage 1
!----------------

    I=SURF

    call MAPL_TimerOn(STATE,GCNames(I))
     t1 = MPI_Wtime(status); VERIFY_(STATUS)
     call ESMF_GridCompRun (GCS(I), importState=GIM(I), exportState=GEX(I), clock=CLOCK, PHASE=1, userRC=STATUS ); VERIFY_(STATUS)
     t2 = MPI_Wtime(status); VERIFY_(STATUS)
     call MAPL_GetPointer (EXPORT, PTR2D, 'TIME_IN_SFC', _RC)
     if (associated(PTR2D)) PTR2D = t2-t1
    call MAPL_TimerOff(STATE,GCNames(I))

! Aerosol/Chemistry Stage 1
!--------------------------

    I=CHEM

    call MAPL_TimerOn(STATE,GCNames(I))
     t1 = MPI_Wtime(status); VERIFY_(STATUS)
     call ESMF_GridCompRun (GCS(I), importState=GIM(I), exportState=GEX(I), clock=CLOCK, phase=1, userRC=STATUS ); VERIFY_(STATUS)
     t2 = MPI_Wtime(status); VERIFY_(STATUS)
     call MAPL_GetPointer (EXPORT, PTR2D, 'TIME_IN_CHM', _RC)
     if (associated(PTR2D)) PTR2D = t2-t1
     call MAPL_GenericRunCouplers (STATE, I,        CLOCK,    _RC)
    call MAPL_TimerOff(STATE,GCNames(I))

! Turbulence Stage 1
!-------------------

    I=TURBL

    call MAPL_TimerOn(STATE,GCNames(I))
     t1 = MPI_Wtime(status); VERIFY_(STATUS)
     call ESMF_GridCompRun (GCS(I), importState=GIM(I), exportState=GEX(I), clock=CLOCK, PHASE=1, userRC=STATUS ); VERIFY_(STATUS)
     t2 = MPI_Wtime(status); VERIFY_(STATUS)
     call MAPL_GetPointer (EXPORT, PTR2D, 'TIME_IN_TRB', _RC)
     if (associated(PTR2D)) PTR2D = t2-t1
    call MAPL_TimerOff(STATE,GCNames(I))

! Get fill negative export pointers if requested
! ----------------------------------------------
    call MAPL_GetPointer(EXPORT,   DQVDT_FILL,   'DQVDT_FILL_AFSTG1', _RC)
    call MAPL_GetPointer(EXPORT, DQLLSDT_FILL, 'DQLLSDT_FILL_AFSTG1', _RC)
    call MAPL_GetPointer(EXPORT, DQLCNDT_FILL, 'DQLCNDT_FILL_AFSTG1', _RC)
    call MAPL_GetPointer(EXPORT, DQILSDT_FILL, 'DQILSDT_FILL_AFSTG1', _RC)
    call MAPL_GetPointer(EXPORT, DQICNDT_FILL, 'DQICNDT_FILL_AFSTG1', _RC)
    call MAPL_GetPointer(EXPORT,   DQRDT_FILL,   'DQRDT_FILL_AFSTG1', _RC)
    call MAPL_GetPointer(EXPORT,   DQSDT_FILL,   'DQSDT_FILL_AFSTG1', _RC)
    call MAPL_GetPointer(EXPORT,   DQGDT_FILL,   'DQGDT_FILL_AFSTG1', _RC)

! Cleanup negative water species
! ------------------------------
    call FILLQ2ZERO( QV      , DM, DT=DT, DQDT=  DQVDT_FILL, WARNING_LABEL="QV After Stage1"  , VM=VMG, _RC)
    call FILLQ2ZERO( QLLS    , DM, DT=DT, DQDT=DQLLSDT_FILL, WARNING_LABEL="QLLS After Stage1", VM=VMG, _RC)
    call FILLQ2ZERO( QLCN    , DM, DT=DT, DQDT=DQLCNDT_FILL, WARNING_LABEL="QLCN After Stage1", VM=VMG, _RC)
    call FILLQ2ZERO( QILS    , DM, DT=DT, DQDT=DQILSDT_FILL, WARNING_LABEL="QILS After Stage1", VM=VMG, _RC)
    call FILLQ2ZERO( QICN    , DM, DT=DT, DQDT=DQICNDT_FILL, WARNING_LABEL="QICN After Stage1", VM=VMG, _RC)
    call FILLQ2ZERO( QRAIN   , DM, DT=DT, DQDT=  DQRDT_FILL, WARNING_LABEL="QR After Stage1"  , VM=VMG, _RC)
    call FILLQ2ZERO( QSNOW   , DM, DT=DT, DQDT=  DQSDT_FILL, WARNING_LABEL="QS After Stage1"  , VM=VMG, _RC)
    call FILLQ2ZERO( QGRAUPEL, DM, DT=DT, DQDT=  DQGDT_FILL, WARNING_LABEL="QG After Stage1"  , VM=VMG, _RC)

!  SYNCUV - Stage 2 SYNC of U/V
!--------------------------------------
    if ( SYNCUV.ge.1. ) then
    ! From TURBL Run 1
     call MAPL_GetPointer ( GEX(TURBL), UAFDIFFUSE, 'UAFDIFFUSE', _RC)
     call MAPL_GetPointer ( GEX(TURBL), VAFDIFFUSE, 'VAFDIFFUSE', _RC)
    ! For SURF
     call MAPL_GetPointer ( GIM(SURF),  UFORSURF,  'UA',    _RC)
     call MAPL_GetPointer ( GIM(SURF),  VFORSURF,  'VA',    _RC)
     if ( HGT_SURFACE .gt. 0.0  ) then
       call VertInterp(UFORSURF,UAFDIFFUSE,-HGT,-HGT_SURFACE, _RC)
       call VertInterp(VFORSURF,VAFDIFFUSE,-HGT,-HGT_SURFACE, _RC)
     else
       UFORSURF = UAFDIFFUSE(:,:,LM)
       VFORSURF = VAFDIFFUSE(:,:,LM)
     endif
     call MAPL_GetPointer ( GIM(SURF),  SPD4SURF,  'SPEED', _RC)
     SPD4SURF = SQRT( UFORSURF*UFORSURF + VFORSURF*VFORSURF )
    endif

!  SYNCTQ - Stage 2 SYNC of T/Q
!--------------------------------------
    if ( SYNCTQ.ge.1. ) then
    ! For TURBL
     call MAPL_GetPointer ( GEX(TURBL), SAFDIFFUSE, 'SAFDIFFUSE', _RC)
     call MAPL_GetPointer ( GIM(TURBL), TFORTURB,   'T', _RC)
     call MAPL_GetPointer ( GIM(TURBL), THFORTURB, 'TH', _RC)
     ! For Stage 2 - Changes in S from TURBL assumed to be all in T
     TFORTURB = (SAFDIFFUSE - MAPL_GRAV*0.5*(ZLE(:,:,1:LM)+ZLE(:,:,0:LM-1)))/MAPL_CP
     THFORTURB = TFORTURB/PK
     SFORTURB => S
     if (DEBUG_SYNCTQ) then
       call MAPL_MaxMin('DEBUG S: S_FRM_TURB', SFORTURB)
       call MAPL_MaxMin('DEBUG S: SAFDIFFUSE', SAFDIFFUSE)
     endif
     SFORTURB = SAFDIFFUSE
     if (DEBUG_SYNCTQ) then
       call MAPL_MaxMin('DEBUG S: SFORTURB', SFORTURB)
     endif
    ! For SURF
     call MAPL_GetPointer ( GIM(SURF),  TFORSURF,  'TA',    _RC)
     call MAPL_GetPointer ( GIM(SURF),  QFORSURF,  'QA',    _RC)
     if ( HGT_SURFACE .gt. 0.0 ) then
       call VertInterp(TFORSURF,TFORTURB,-HGT,-HGT_SURFACE, _RC)
       call VertInterp(QFORSURF,QV      ,-HGT,-HGT_SURFACE, positive_definite=.true., _RC)
     else
       TFORSURF =   TFORTURB(:,:,LM)
       QFORSURF =         QV(:,:,LM)
     endif
    endif

    if (DEBUG_SYNCTQ) then
     if ( SYNCTQ.ge.1. ) then
       call MAPL_MaxMin('SYNCTQ: TFORSURF', TFORSURF)
       call MAPL_MaxMin('SYNCTQ: QFORSURF', QFORSURF)
       call MAPL_MaxMin('SYNCTQ: TFORTURB', TFORTURB)
     endif
     if ( SYNCUV.ge.1. ) then
       call MAPL_MaxMin('SYNCTQ: UFORSURF', UFORSURF)
       call MAPL_MaxMin('SYNCTQ: VFORSURF', VFORSURF)
     endif
     call MAPL_GetPointer ( GIM(SURF), PTR2D, 'TPREC', _RC)
     call MAPL_MaxMin('SYNCTQ: TPREC   ', PTR2D)
     call MAPL_GetPointer ( GIM(SURF), PTR2D, 'CN_PRCP', _RC)
     call MAPL_MaxMin('SYNCTQ: CN_PRCP ', PTR2D)
     call MAPL_GetPointer ( GIM(SURF), PTR2D, 'PCU', _RC)
     call MAPL_MaxMin('SYNCTQ: PCU     ', PTR2D)
     call MAPL_GetPointer ( GIM(SURF), PTR2D, 'PLS', _RC)
     call MAPL_MaxMin('SYNCTQ: PLS     ', PTR2D)
     call MAPL_GetPointer ( GIM(SURF), PTR2D, 'SNO', _RC)
     call MAPL_MaxMin('SYNCTQ: SNO     ', PTR2D)
     call MAPL_GetPointer ( GIM(SURF), PTR2D, 'ICE', _RC)
     call MAPL_MaxMin('SYNCTQ: ICE     ', PTR2D)
     call MAPL_GetPointer ( GIM(SURF), PTR2D, 'FRZR', _RC)
     call MAPL_MaxMin('SYNCTQ: FRZR    ', PTR2D)
    endif

! Surface Stage 2
!----------------

    I=SURF

    call MAPL_TimerOn(STATE,GCNames(I))
     t1 = MPI_Wtime(status); VERIFY_(STATUS)
     call ESMF_GridCompRun (GCS(I), importState=GIM(I), exportState=GEX(I), clock=CLOCK, PHASE=2, userRC=STATUS ); VERIFY_(STATUS)
     t2 = MPI_Wtime(status); VERIFY_(STATUS)
     call MAPL_GetPointer (EXPORT, PTR2D, 'TIME_IN_SFC', _RC)
     if (associated(PTR2D)) PTR2D = PTR2D + t2-t1
     call MAPL_GenericRunCouplers (STATE, I,        CLOCK,    _RC)
    call MAPL_TimerOff(STATE,GCNames(I))

! Turbulence Stage 2
!-------------------

    I=TURBL

    call MAPL_TimerOn(STATE,GCNames(I))
     t1 = MPI_Wtime(status); VERIFY_(STATUS)
     call ESMF_GridCompRun (GCS(I), importState=GIM(I), exportState=GEX(I), clock=CLOCK, PHASE=2, userRC=STATUS ); VERIFY_(STATUS)
     t2 = MPI_Wtime(status); VERIFY_(STATUS)
     call MAPL_GetPointer (EXPORT, PTR2D, 'TIME_IN_TRB', _RC)
     if (associated(PTR2D)) PTR2D = PTR2D + t2-t1
     call MAPL_GenericRunCouplers (STATE, I,        CLOCK,    _RC)
    call MAPL_TimerOff(STATE,GCNames(I))

! Get fill negative export pointers if requested
! ----------------------------------------------
    call MAPL_GetPointer(EXPORT,   DQVDT_FILL,   'DQVDT_FILL_AFSTG2', _RC)
    call MAPL_GetPointer(EXPORT, DQLLSDT_FILL, 'DQLLSDT_FILL_AFSTG2', _RC)
    call MAPL_GetPointer(EXPORT, DQLCNDT_FILL, 'DQLCNDT_FILL_AFSTG2', _RC)
    call MAPL_GetPointer(EXPORT, DQILSDT_FILL, 'DQILSDT_FILL_AFSTG2', _RC)
    call MAPL_GetPointer(EXPORT, DQICNDT_FILL, 'DQICNDT_FILL_AFSTG2', _RC)
    call MAPL_GetPointer(EXPORT,   DQRDT_FILL,   'DQRDT_FILL_AFSTG2', _RC)
    call MAPL_GetPointer(EXPORT,   DQSDT_FILL,   'DQSDT_FILL_AFSTG2', _RC)
    call MAPL_GetPointer(EXPORT,   DQGDT_FILL,   'DQGDT_FILL_AFSTG2', _RC)

! Cleanup negative water species
! ------------------------------
    call FILLQ2ZERO( QV      , DM, DT=DT, DQDT=  DQVDT_FILL, WARNING_LABEL="QV After Stage2"  , VM=VMG, _RC)
    call FILLQ2ZERO( QLLS    , DM, DT=DT, DQDT=DQLLSDT_FILL, WARNING_LABEL="QLLS After Stage2", VM=VMG, _RC)
    call FILLQ2ZERO( QLCN    , DM, DT=DT, DQDT=DQLCNDT_FILL, WARNING_LABEL="QLCN After Stage2", VM=VMG, _RC)
    call FILLQ2ZERO( QILS    , DM, DT=DT, DQDT=DQILSDT_FILL, WARNING_LABEL="QILS After Stage2", VM=VMG, _RC)
    call FILLQ2ZERO( QICN    , DM, DT=DT, DQDT=DQICNDT_FILL, WARNING_LABEL="QICN After Stage2", VM=VMG, _RC)
    call FILLQ2ZERO( QRAIN   , DM, DT=DT, DQDT=  DQRDT_FILL, WARNING_LABEL="QR After Stage2"  , VM=VMG, _RC)
    call FILLQ2ZERO( QSNOW   , DM, DT=DT, DQDT=  DQSDT_FILL, WARNING_LABEL="QS After Stage2"  , VM=VMG, _RC)
    call FILLQ2ZERO( QGRAUPEL, DM, DT=DT, DQDT=  DQGDT_FILL, WARNING_LABEL="QG After Stage2"  , VM=VMG, _RC)

    if ( SYNCTQ.ge.1. ) then
    ! For RAD
     call MAPL_GetPointer ( GIM(RAD), TFORRAD, 'T',  _RC)
     ! For Stage 2 - Changes in S from TURBL assumed to be all in T
     call MAPL_GetPointer ( GEX(TURBL), SAFUPDATE, 'SAFUPDATE', _RC)
     TFORRAD = (SAFUPDATE - MAPL_GRAV*0.5*(ZLE(:,:,1:LM)+ZLE(:,:,0:LM-1)))/MAPL_CP
     SFORTURB => S
     if (DEBUG_SYNCTQ) then
       call MAPL_MaxMin('DEBUG S: S_FRM_TURB', SFORTURB)
       call MAPL_MaxMin('DEBUG S: SAFUPDATE', SAFUPDATE)
     endif
     SFORTURB = SAFUPDATE
     if (DEBUG_SYNCTQ) then
       call MAPL_MaxMin('DEBUG S: SFORTURB', SFORTURB)
     endif
     ! For CHEM use the same T as RAD
     if ( SYNCTQ.eq.1. ) then
       call MAPL_GetPointer ( GIM(CHEM), TFORCHEM,   'T',  _RC)
       call MAPL_GetPointer ( GIM(CHEM), THFORCHEM,  'TH', _RC)
        TFORCHEM = TFORRAD
       THFORCHEM = TFORRAD/PK
     endif

     if (DEBUG_SYNCTQ) then
     call MAPL_MaxMin('SYNCTQ: QFORRAD ', QV)
     call MAPL_MaxMin('SYNCTQ: TFORRAD ', TFORRAD)
     endif
        do L=1,LM
          do J=1,JM
           do I=1,IM
             if ( (TFORRAD(I,J,L) > 333.0) .OR. (QV(I,J,L) < 0.0) .OR. (QV(I,J,L) > 1.0) ) then
                 print *, "SYNTQ for Radiation error  T= : ", TFORRAD(I,J,L)
                 print *, "                           Q= : ", QV(I,J,L)
                 print *, "  Latitude       =", LATS(I,J)*180.0/MAPL_PI
                 print *, "  Longitude      =", LONS(I,J)*180.0/MAPL_PI
                 print *, "  Pressure (mb)  =", 0.5*(PLE(I,J,L)+PLE(I,J,L-1))/100.0
             endif
           end do ! IM loop
         end do ! JM loop
       end do ! LM loop

    endif

! Boundary Layer Tendencies for GF
!--------------------------
    if ( SYNCTQ.ge.1. ) then
       DTDT_BL=(TFORRAD-DTDT_BL)/DT
       DQDT_BL=(QV-DQDT_BL)/DT
    endif

! Aerosol/Chemistry Stage 2
!--------------------------

    I=CHEM

    call MAPL_TimerOn(STATE,GCNames(I))
     t1 = MPI_Wtime(status); VERIFY_(STATUS)
     call ESMF_GridCompRun (GCS(I), importState=GIM(I), exportState=GEX(I), clock=CLOCK, PHASE=2, userRC=STATUS ); VERIFY_(STATUS)
     t2 = MPI_Wtime(status); VERIFY_(STATUS)
     call MAPL_GetPointer (EXPORT, PTR2D, 'TIME_IN_CHM', _RC)
     if (associated(PTR2D)) PTR2D = PTR2D + t2-t1
     call MAPL_GenericRunCouplers (STATE, I,        CLOCK,    _RC)
    call MAPL_TimerOff(STATE,GCNames(I))

! Radiation
!----------

    I=RAD

    call MAPL_TimerOn (STATE,GCNames(I))
     t1 = MPI_Wtime(status); VERIFY_(STATUS)
     call ESMF_GridCompRun (GCS(I), importState=GIM(I), exportState=GEX(I), clock=CLOCK, userRC=STATUS ); VERIFY_(STATUS)
     t2 = MPI_Wtime(status); VERIFY_(STATUS)
     call MAPL_GetPointer (EXPORT, PTR2D, 'TIME_IN_RAD', _RC)
     if (associated(PTR2D)) PTR2D = t2-t1
     call MAPL_GenericRunCouplers (STATE, I,        CLOCK,    _RC)
    call MAPL_TimerOff(STATE,GCNames(I))

    if (DEBUG_SYNCTQ) then
      call MAPL_MaxMin('SYNCTQ: TAFRAD ', TFORRAD + DT*TIR*DPI)
    endif

    endif     !   end of legacy (SEQUENTIAL_PHYSICS=0) stage order

! Clean up SYNTQ things
    if ( SYNCTQ.ge.1. ) then
      deallocate(PK)
      if ( HGT_SURFACE .gt. 0.0 ) then
          deallocate(HGT)
      endif
    endif

    endif     !   end of if do physics condition

!-------------------------------
!-stochastic-physics
! Update SPPT and/or SKEB pattern and perts

    if(DO_SPPT) then
       allocate(RNDPERT(IM,JM,LM),stat=STATUS)
       VERIFY_(STATUS)
       RNDPERT = 0.
       call MAPL_GetPointer ( GIM(GWD),  PREF,  'PREF', _RC)
       call sppt_pattern(CF,grid,RNDPERT,PREF,IM,JM,LM,DT)
       if( associated(RNDPTR) ) RNDPTR = RNDPERT
    endif

    if(DO_SKEB) then
       allocate(SKEBU_WT(IM,JM,LM),stat=STATUS)
       VERIFY_(STATUS)
       allocate(SKEBV_WT(IM,JM,LM),stat=STATUS)
       VERIFY_(STATUS)

       call MAPL_GetPointer ( GIM(GWD),  PREF,  'PREF', _RC)

       SKEBU_WT = 0. ; SKEBV_WT = 0.
       call skeb_pattern(CF,grid,SKEBU_WT,SKEBV_WT,PREF,IM,JM,LM,DT)
       if(associated (SKEBU) .and. associated(SKEBV)) then
          SKEBU = SKEBU_WT
          SKEBV = SKEBV_WT
       endif
    endif
!-stochastic-physics

! Fill the physics tendencies for the dynamics state variables.
! Q and other tracers are updated by their respective components
! and may be friendly to dynamics.
!---------------------------------------------------------------

!   NEED_TOT = associated(DTDTTOT) .or. associated(DTDT)
    NEED_TOT = .TRUE.
    NEED_FRI = associated(    TIF) .or. NEED_TOT
    NEED_STN = associated(    TIT) .or. NEED_TOT

    if(NEED_FRI) then
       allocate(FRI(IM,JM,LM),stat=STATUS)
       VERIFY_(STATUS)
       FRI = INTDIS + TOPDIS
    end if

    if(NEED_STN) then
       allocate(STN(IM,JM,LM),stat=STATUS)
       VERIFY_(STATUS)
       STN = SIT/MAPL_CP
    end if

    if(associated(DUDT   )) DUDT    = UIM + UIT + UIG
    if(associated(DVDT   )) DVDT    = VIM + VIT + VIG
    if(associated(DWDT   )) DWDT    = WIM

!-stochastic-physics
    IF( DO_SPPT ) THEN
       allocate(TMP(IM,JM,LM),stat=STATUS)
       VERIFY_(STATUS)
       if( associated(DUDT) .and. associated(DVDT) ) then
          if( associated(DUDTUNPERT) ) DUDTUNPERT = DUDT
          if( associated(DVDTUNPERT) ) DVDTUNPERT = DVDT
          TMP = 0.
          DO L=1,LM
              TMP(:,:,L) = DUDT(:,:,L)*RNDPERT(:,:,L)
             DUDT(:,:,L) = DUDT(:,:,L) +   TMP(:,:,L)
          ENDDO
          if( associated(DUDTSTOCH) ) DUDTSTOCH = TMP
          TMP = 0.
          DO L=1,LM
              TMP(:,:,L) = DVDT(:,:,L)*RNDPERT(:,:,L)
             DVDT(:,:,L) = DVDT(:,:,L) +   TMP(:,:,L)
          ENDDO
          if( associated(DVDTSTOCH) ) DVDTSTOCH = TMP
       endif
    ENDIF

    IF ( DO_SKEB .and. associated(DUDT) .and. associated(DVDT) ) THEN
       DO L=1,LM
          DUDT(:,:,L)= DUDT(:,:,L) + SKEBU(:,:,L)
          DVDT(:,:,L)= DVDT(:,:,L) + SKEBV(:,:,L)
       ENDDO
    ENDIF
!-stochastic-physics

    if(associated(KEPHY   )) KEPHY = 0.0
    if(associated(PEPHY   )) PEPHY = 0.0
    if(associated(PERAD   )) PERAD = 0.0
    if(associated(PETRB   )) PETRB = 0.0
    if(associated(PEMST   )) PEMST = 0.0
    if(associated(PEFRI   )) PEFRI = 0.0
    if(associated(PEGWD   )) PEGWD = 0.0
    if(associated(PECUF   )) PECUF = 0.0

    if(associated(DUDT) .and. associated(DVDT) .and. associated(KEPHY)) then
       do L=1,LM
          KEPHY  = KEPHY  +  ((U(:,:,L)+(0.5*DT)*DUDT(:,:,L))*DUDT(:,:,L) +     &
                              (V(:,:,L)+(0.5*DT)*DVDT(:,:,L))*DVDT(:,:,L)   ) * &
                              DM(:,:,L)
       end do
    end if

    if(NEED_TOT) then
       allocate(TOT(IM,JM,LM),stat=STATUS)
       VERIFY_(STATUS)

       if ( .not.associated(TIR) .or. .not.associated(STN) .or. &
            .not.associated(TTN) .or. .not.associated(FRI) .or. &
            .not.associated(TIG) .or. .not.associated(TICU) ) then
            status=99
            if( MAPL_am_I_root() ) print*, "GEOS_PhysicsGridComp: missing T-tend pointer, aborting ..."
            VERIFY_(STATUS)
       endif

       if (SCM_NO_RAD) then
          TOT = STN   &  ! Mass-Weighted Temperature Tendency due to Turbulent Mixing
              + TTN   &  ! Mass-Weighted Temperature Tendency due to Moist Processes
              + FRI   &  ! Mass-Weighted Temperature Tendency due to Friction (Turbulence)
              + TIG   &  ! Mass-Weighted Temperature Tendency due to GWD
              + TICU     ! Mass-Weighted Temperature Tendency due to Cumulus Friction
       else
          TOT = TIR   &  ! Mass-Weighted Temperature Tendency due to Radiation
              + STN   &  ! Mass-Weighted Temperature Tendency due to Turbulent Mixing
              + TTN   &  ! Mass-Weighted Temperature Tendency due to Moist Processes
              + FRI   &  ! Mass-Weighted Temperature Tendency due to Friction (Turbulence)
              + TIG   &  ! Mass-Weighted Temperature Tendency due to GWD
              + TICU     ! Mass-Weighted Temperature Tendency due to Cumulus Friction
       end if

      if (DEBUG_SYNCTQ) then
        call MAPL_GetPointer ( GEX(RAD), PTR3D, 'RADLW', _RC)
        if (associated(PTR3D)) call MAPL_MaxMin('RAD: LW  ', TDPOLD*DPI + DT*PTR3D)
        call MAPL_GetPointer ( GEX(RAD), PTR3D, 'RADLWC', _RC)
        if (associated(PTR3D)) call MAPL_MaxMin('RAD: LWC ', TDPOLD*DPI + DT*PTR3D)
        call MAPL_GetPointer ( GEX(RAD), PTR3D, 'RADLWNA', _RC)
        if (associated(PTR3D)) call MAPL_MaxMin('RAD: LWNA', TDPOLD*DPI + DT*PTR3D)

        call MAPL_GetPointer ( GEX(RAD), PTR3D, 'RADSW', _RC)
        if (associated(PTR3D)) call MAPL_MaxMin('RAD: SW  ', TDPOLD*DPI + DT*PTR3D)
        call MAPL_GetPointer ( GEX(RAD), PTR3D, 'RADSWC', _RC)
        if (associated(PTR3D)) call MAPL_MaxMin('RAD: SWC ', TDPOLD*DPI + DT*PTR3D)
        call MAPL_GetPointer ( GEX(RAD), PTR3D, 'RADSWNA', _RC)
        if (associated(PTR3D)) call MAPL_MaxMin('RAD: SWNA', TDPOLD*DPI + DT*PTR3D)
      endif

      if (DEBUG_PHYINC) then
        call MAPL_MaxMin('FRI: INT ', (TDPOLD + DT*INTDIS)*DPI)
        call MAPL_MaxMin('FRI: TOP ', (TDPOLD + DT*TOPDIS)*DPI)
        call MAPL_MaxMin('PHYINC: OLD ', (TDPOLD          )*DPI)
     !  call MAPL_MaxMin('PHYINC: TIG ', (TDPOLD + DT*TIG )*DPI)
     !  call MAPL_MaxMin('PHYINC: TTN ', (TDPOLD + DT*TIG + DT*TTN )*DPI)
     !  call MAPL_MaxMin('PHYINC: TICU', (TDPOLD + DT*TIG + DT*TTN + DT*TICU )*DPI)
     !  call MAPL_MaxMin('PHYINC: STN ', (TDPOLD + DT*TIG + DT*TTN + DT*TICU + DT*STN )*DPI)
     !  call MAPL_MaxMin('PHYINC: FRI ', (TDPOLD + DT*TIG + DT*TTN + DT*TICU + DT*STN + DT*FRI )*DPI)
     !  call MAPL_MaxMin('PHYINC: TIR ', (TDPOLD + DT*TIG + DT*TTN + DT*TICU + DT*STN + DT*FRI + DT*TIR)*DPI)
        call MAPL_MaxMin('PHYINC: TIG ', (TDPOLD + DT*TIG )*DPI)
        call MAPL_MaxMin('PHYINC: TTN ', (TDPOLD + DT*TTN )*DPI)
        call MAPL_MaxMin('PHYINC: TICU', (TDPOLD + DT*TICU)*DPI)
        call MAPL_MaxMin('PHYINC: STN ', (TDPOLD + DT*STN )*DPI)
        call MAPL_MaxMin('PHYINC: FRI ', (TDPOLD + DT*FRI )*DPI)
        call MAPL_MaxMin('PHYINC: TIR ', (TDPOLD + DT*TIR )*DPI)
        call MAPL_MaxMin('PHYINC: TOT ', (TDPOLD + DT*TOT )*DPI)
      endif

       IF(DO_SPPT) THEN
          allocate(TFORQS(IM,JM,LM))
          TFORQS = T + DT*TOT*DPI
          if( associated(DTDTUNPERT) ) DTDTUNPERT = TOT
          DO L=1,LM
            TMP(:,:,L) = (TOT(:,:,L) - TIG(:,:,L) ) *RNDPERT(:,:,L) ! Remove contribution from GWD before rndpert
            TOT(:,:,L) =  TOT(:,:,L) + TMP(:,:,L)
          ENDDO
          if( associated(DTDTSTOCH) ) DTDTSTOCH = TMP * DPI
       ENDIF

       if(associated(PERAD   )) then
          do L=1,LM
             PERAD = PERAD + TIR(:,:,L)*(MAPL_CP/MAPL_GRAV)
          end do
       end if

       if(associated(PETRB   )) then
          do L=1,LM
             PETRB = PETRB + STN(:,:,L)*(MAPL_CP/MAPL_GRAV)
          end do
       end if

       if(associated(PEMST   )) then
          do L=1,LM
             PEMST = PEMST + TTN(:,:,L)*(MAPL_CP/MAPL_GRAV)
          end do
       end if

       if(associated(PEFRI   )) then
          do L=1,LM
             PEFRI = PEFRI + FRI(:,:,L)*(MAPL_CP/MAPL_GRAV)
          end do
       end if

       if(associated(PEGWD   )) then
          do L=1,LM
             PEGWD = PEGWD + TIG(:,:,L)*(MAPL_CP/MAPL_GRAV)
          end do
       end if

       if(associated(PECUF   )) then
          do L=1,LM
             PECUF = PECUF + TICU(:,:,L)*(MAPL_CP/MAPL_GRAV)
          end do
       end if

       if(associated(DTDT    )) then
          DTDT     = TOT
          if(associated(PEPHY   )) then
             do L=1,LM
                PEPHY = PEPHY + DTDT(:,:,L)*(MAPL_CP/MAPL_GRAV)
             end do
          end if
       end if

       if(associated(DTDTTOT)) DTDTTOT = TOT * DPI
       if (DO_SPPT) then
          if(associated(DTDTUNPERT)) DTDTUNPERT = DTDTUNPERT * DPI
       end if
       deallocate(TOT)
    end if


    if(associated(DTDTRAD)) DTDTRAD = TIR * DPI
    if(associated(TIM    )) TIM     = TTN * DPI
    if(associated(TIMFRIC)) TIMFRIC = TICU* DPI
    if(associated(TIT    )) TIT     = STN * DPI
    if(associated(TIF    )) TIF     = FRI * DPI

! Get fill negative export pointers if requested
! ----------------------------------------------
    call MAPL_GetPointer(EXPORT,   DQVDT_FILL,   'DQVDT_FILL_PHYS1', _RC)
    call MAPL_GetPointer(EXPORT, DQLLSDT_FILL, 'DQLLSDT_FILL_PHYS1', _RC)
    call MAPL_GetPointer(EXPORT, DQLCNDT_FILL, 'DQLCNDT_FILL_PHYS1', _RC)
    call MAPL_GetPointer(EXPORT, DQILSDT_FILL, 'DQILSDT_FILL_PHYS1', _RC)
    call MAPL_GetPointer(EXPORT, DQICNDT_FILL, 'DQICNDT_FILL_PHYS1', _RC)
    call MAPL_GetPointer(EXPORT,   DQRDT_FILL,   'DQRDT_FILL_PHYS1', _RC)
    call MAPL_GetPointer(EXPORT,   DQSDT_FILL,   'DQSDT_FILL_PHYS1', _RC)
    call MAPL_GetPointer(EXPORT,   DQGDT_FILL,   'DQGDT_FILL_PHYS1', _RC)

! Cleanup negative water species
! ------------------------------
    call FILLQ2ZERO( QV      , DM, DT=DT, DQDT=  DQVDT_FILL, WARNING_LABEL="QV After Physics"  , VM=VMG, _RC)
    call FILLQ2ZERO( QLLS    , DM, DT=DT, DQDT=DQLLSDT_FILL, WARNING_LABEL="QLLS After Physics", VM=VMG, _RC)
    call FILLQ2ZERO( QLCN    , DM, DT=DT, DQDT=DQLCNDT_FILL, WARNING_LABEL="QLCN After Physics", VM=VMG, _RC)
    call FILLQ2ZERO( QILS    , DM, DT=DT, DQDT=DQILSDT_FILL, WARNING_LABEL="QILS After Physics", VM=VMG, _RC)
    call FILLQ2ZERO( QICN    , DM, DT=DT, DQDT=DQICNDT_FILL, WARNING_LABEL="QICN After Physics", VM=VMG, _RC)
    call FILLQ2ZERO( QRAIN   , DM, DT=DT, DQDT=  DQRDT_FILL, WARNING_LABEL="QR After Physics"  , VM=VMG, _RC)
    call FILLQ2ZERO( QSNOW   , DM, DT=DT, DQDT=  DQSDT_FILL, WARNING_LABEL="QS After Physics"  , VM=VMG, _RC)
    call FILLQ2ZERO( QGRAUPEL, DM, DT=DT, DQDT=  DQGDT_FILL, WARNING_LABEL="QG After Physics"  , VM=VMG, _RC)

!  Compute Total Water Mass Change due to Physics Sources and Sinks
!  ----------------------------------------------------------------
    allocate( DQ(IM,JM,LM) )
    DQ = QV+QLLS+QLCN+QILS+QICN+QRAIN+QSNOW+QGRAUPEL - QW

    if( DPEDT_PHYS ) then
       allocate( ple_new(IM,JM,0:LM),STAT=STATUS ) ; VERIFY_(STATUS)
       allocate(   sumdq(IM,JM)     ,STAT=STATUS ) ; VERIFY_(STATUS)
       allocate(     dpe(IM,JM)     ,STAT=STATUS ) ; VERIFY_(STATUS)

       call ESMF_StateGet (EXPORT, 'TRADV', BUNDLE, _RC)
       call ESMF_FieldBundleGet ( BUNDLE, fieldCount=NQ, _RC)

       allocate( NAMES(NQ),STAT=STATUS )
       VERIFY_(STATUS)
       call ESMF_FieldBundleGet ( BUNDLE, fieldNameList=NAMES, _RC)

       !Re-initialize water rescale increment bundle
       !----------------------------------------------
       call Initialize_IncBundle_run(EXPORT, EXPORT, H2Oinc, __RC__)

       ! Add diagnostic for scaling tendency of QI and QL -> fill diagnostic with "before" value
       ! ------------------------------------------------
       if( associated(DQVDTSCL) ) DQVDTSCL =  QV
       if( associated(DQLDTSCL) ) DQLDTSCL = (QLLS+QLCN)
       if( associated(DQIDTSCL) ) DQIDTSCL = (QILS+QICN)

   !  Modify P and Q such that Pdry is conserved
   !  ------------------------------------------
       ple_new = ple*1.0_8
       sumdq = 0.0
       DPDT(:,:,0) = 0.0
       do l=1,lm
                    sumdq = sumdq + dq(:,:,L) * ( ple(:,:,L)-ple(:,:,L-1) ) / DT
              dpdt(:,:,L) = sumdq
           ple_new(:,:,L) = ple_new(:,:,L) + dt*dpdt(:,:,L)
               dpe(:,:)   = (ple(:,:,L)-ple(:,:,L-1)) / (ple_new(:,:,L)-ple_new(:,:,L-1))
             do N=1,NQ
                call ESMFL_BundleGetPointertoData( BUNDLE, trim(NAMES(N)), PTR3D, _RC)
                if( trim(NAMES(N)) /= 'CLCN'       .and. & ! Exclude: Advected Convective and Large-Scale
                    trim(NAMES(N)) /= 'CLLS'     )  then   ! -------- Cloud Fractions
                PTR3D(:,:,L) = PTR3d(:,:,L) * dpe(:,:)
                endif
             end do
       end do

       ! Compute water rescale increments
       !----------------------------------
       call Compute_IncBundle(EXPORT, EXPORT, H2Oinc, STATE, __RC__)

       ! Add diagnostic for scaling tendency of QI and QL -> update diagnostic with "after" value
       ! ------------------------------------------------
       if( associated(DQVDTSCL) ) DQVDTSCL = (    QV     - DQVDTSCL )/DT
       if( associated(DQLDTSCL) ) DQLDTSCL = ( QLLS+QLCN - DQLDTSCL )/DT
       if( associated(DQIDTSCL) ) DQIDTSCL = ( QILS+QICN - DQIDTSCL )/DT

       deallocate( sumdq   )
       deallocate( dpe     )
       deallocate( names   )

    else
                                      DPDT = 0.0
       if( associated(DQVDTSCL) ) DQVDTSCL = 0.0
       if( associated(DQLDTSCL) ) DQLDTSCL = 0.0
       if( associated(DQIDTSCL) ) DQIDTSCL = 0.0
    endif

    deallocate( DQ )

    if(associated(DMDT)) DMDT(:,:) = DPDT(:,:,LM)*(1.0/MAPL_GRAV)

    if( associated(DPDTPHY) ) then
        do L=1,LM
           DPDTPHY(:,:,L) = dpdt(:,:,L)
        enddo
    endif

    if( DPEDT_PHYS ) then
      allocate( TDPNEW(IM,JM,LM),stat=STATUS )
      VERIFY_(STATUS)
      do L=1,LM
         TDPNEW(:,:,L) = ( T(:,:,L) + DT*DTDT(:,:,L)*DPI(:,:,L) ) * ( PLE(:,:,L)-PLE(:,:,L-1) + DT*(DPDT(:,:,L)-DPDT(:,:,L-1)) )
      enddo
      DTDT = ( TDPNEW - TDPOLD )/DT
      if (DEBUG_PHYINC) then
        call MAPL_MaxMin('PHYINC: NEW ', TDPNEW/(ple_new(:,:,1:LM)-ple_new(:,:,0:LM-1)))
      endif
      deallocate( ple_new )
      deallocate( TDPNEW )
      deallocate( TDPOLD )
    endif

    if(associated(FTU)) then
       FTU(:,:,0) = 0.0
       do L=1,LM
          FTU(:,:,L) = FTU(:,:,L-1) - UIT(:,:,L)*(ZLE(:,:,L)-ZLE(:,:,L-1))
       end do
    end if

    if(associated(FTV)) then
       FTV(:,:,0) = 0.0
       do L=1,LM
          FTV(:,:,L) = FTV(:,:,L-1) - VIT(:,:,L)*(ZLE(:,:,L)-ZLE(:,:,L-1))
       end do
    end if

! QV Tendencies
! -------------
    IF(DO_SPPT) THEN

        if ( .not.associated(DQVDTMST) .or. .not.associated(DQVDTTRB) .or. .not.associated(DQVDTCHM) ) then
           status=99
           if( MAPL_am_I_root() ) print*, "GEOS_PhysicsGridComp: missing Q-tend pointer, aborting ..."
            VERIFY_(STATUS)
        endif

        ! Create Proxy for Updated Pressure due to Moist Physics
        !-------------------------------------------------------
         allocate(  dp_mst(IM,JM,  LM),STAT=STATUS ) ; VERIFY_(STATUS)
         allocate( ple_mst(IM,JM,0:LM),STAT=STATUS ) ; VERIFY_(STATUS)
         ple_mst = ple + dt*dpdt
          dp_mst = ple_mst(:,:,1:LM)-ple_mst(:,:,0:LM-1)

        ! Create Water Mass before Stochastic Perturbation
        ! ------------------------------------------------
          allocate( qdp_b4( IM,JM,LM ),STAT=STATUS ) ; VERIFY_(STATUS)
          do L=1,lm
              qdp_b4(:,:,L) = (   qv(:,:,L)                + &
                                qlls(:,:,L) +  qlcn(:,:,L) + &
                                qils(:,:,L) +  qicn(:,:,L) + &
                               qrain(:,:,L) + qsnow(:,:,L) + qgraupel(:,:,L) )*dp_mst(:,:,L)
          enddo

        ! Compute Stochastic Perturbation
        ! -------------------------------
          if( associated(QVUNPERT)    ) QVUNPERT    = QV
          if( associated(DQVDTPERT)   ) DQVDTPERT   = QV
          if( associated(DQVDTSTOCH)  ) DQVDTSTOCH  = QV
          if( associated(DQVDTUNPERT) ) DQVDTUNPERT = DQVDTMST + DQVDTTRB + DQVDTCHM
          DO L=1,LM
            TMP(:,:,L) = (DQVDTMST(:,:,L)+DQVDTTRB(:,:,L))*RNDPERT(:,:,L)
            if( associated(DQVDTSTOCH) ) DQVDTSTOCH(:,:,L) = TMP(:,:,L)
            TMP(:,:,L) = QV(:,:,L) + max(DT*TMP(:,:,L),-QV(:,:,L))
          ENDDO
          allocate(qs(IM,JM))
          allocate(pmean(IM,JM))
          DO L=1,LM
             pmean = 0.5*(PLE(:,:,L-1)+PLE(:,:,L))
             qs = GEOS_Qsat(TFORQS(:,:,L),pmean,PASCALS=.TRUE.)
             where (TMP(:,:,L) < qs)
                QV(:,:,L) = TMP(:,:,L)
             endwhere
          ENDDO
!         if( associated(DQVDTSTOCH) ) DQVDTSTOCH = (QV - DQVDTSTOCH)/DT

        ! Create Water Mass after Stochastic Perturbation
        ! -----------------------------------------------
          allocate( qdp_af( IM,JM,LM ),STAT=STATUS ) ; VERIFY_(STATUS)
          do L=1,lm
              qdp_af(:,:,L) = (   qv(:,:,L)                + &
                                qlls(:,:,L) +  qlcn(:,:,L) + &
                                qils(:,:,L) +  qicn(:,:,L) + &
                               qrain(:,:,L) + qsnow(:,:,L) + qgraupel(:,:,L) )*dp_mst(:,:,L)
          enddo

        ! Vertically Integrate Water Mass where they Differ
        ! -------------------------------------------------
          allocate( sum_qdp_b4( IM,JM ),STAT=STATUS ) ; VERIFY_(STATUS)
          allocate( sum_qdp_af( IM,JM ),STAT=STATUS ) ; VERIFY_(STATUS)
          sum_qdp_b4 = 0.0_8
          sum_qdp_af = 0.0_8
          do L=1,lm
          where( qdp_b4(:,:,L).ne.qdp_af(:,:,L) )
                 sum_qdp_b4 = sum_qdp_b4 + qdp_b4(:,:,L)
                 sum_qdp_af = sum_qdp_af + qdp_af(:,:,L)
          end where
          enddo

        ! Compute Area-Mean Vertically Integrated B4 Water Mass
        ! -----------------------------------------------------
          allocate( qdp_b4_int( IM,JM ),STAT=STATUS ) ; VERIFY_(STATUS)
          where( sum_qdp_b4.ne.0.0_8 )
                 qdp_b4_int = sum_qdp_b4
          elsewhere
                 qdp_b4_int = MAPL_UNDEF
          end where
          call MAPL_AreaMean( qdp_b4_ave, qdp_b4_int, area, grid, _RC)

        ! Compute Area-Mean Vertically Integrated AF Water Mass
        ! -----------------------------------------------------
          allocate( qdp_af_int( IM,JM ),STAT=STATUS ) ; VERIFY_(STATUS)
          where( sum_qdp_af.ne.0.0_8 )
                 qdp_af_int = sum_qdp_af
          elsewhere
                 qdp_af_int = MAPL_UNDEF
          end where
          call MAPL_AreaMean( qdp_af_ave, qdp_af_int, area, grid, _RC)

        ! Compute Dry-Mass Scaling Parameter
        ! ----------------------------------
          if( real(qdp_b4_ave,kind=4).ne.MAPL_UNDEF .and. &
              real(qdp_af_ave,kind=4).ne.MAPL_UNDEF       ) then
              gamma = real( qdp_b4_ave / qdp_af_ave , kind=4 )
          else
              gamma = 1.0_8
          endif

        ! Scale Water Variables for Dry-Mass Conservation
        ! -----------------------------------------------
          do L=1,lm
              where(  qdp_af(:,:,L).ne. qdp_b4(:,:,L) )
                        qv  (:,:,L) =     qv  (:,:,L) * gamma
                        qlls(:,:,L) =     qlls(:,:,L) * gamma
                        qlcn(:,:,L) =     qlcn(:,:,L) * gamma
                        qils(:,:,L) =     qils(:,:,L) * gamma
                        qicn(:,:,L) =     qicn(:,:,L) * gamma
                       qrain(:,:,L) =    qrain(:,:,L) * gamma
                       qsnow(:,:,L) =    qsnow(:,:,L) * gamma
                    qgraupel(:,:,L) = qgraupel(:,:,L) * gamma
              end where
          enddo

          if( associated(QVPERT)    ) QVPERT = QV
          if( associated(DQVDTPERT) ) DQVDTPERT = (QV-DQVDTPERT)/DT

          deallocate(  dp_mst    )
          deallocate( ple_mst    )
          deallocate( qdp_b4     )
          deallocate( qdp_af     )
          deallocate( qdp_b4_int )
          deallocate( qdp_af_int )
          deallocate( sum_qdp_b4 )
          deallocate( sum_qdp_af )

          deallocate(pmean,qs,TFORQS)
    ENDIF

    if(associated(DQVDTPHYINT)) then
       DQVDTPHYINT = 0.0
       do L=1,LM
       DQVDTPHYINT = DQVDTPHYINT + ( DQVDTMST(:,:,L) &
                                   + DQVDTTRB(:,:,L) &
                                   + DQVDTCHM(:,:,L) ) * DM(:,:,L)
       end do
    end if

    if(associated(DQVDTTRBINT)) then
       DQVDTTRBINT = 0.0
       do L=1,LM
       DQVDTTRBINT = DQVDTTRBINT + DQVDTTRB(:,:,L)*DM(:,:,L)
       end do
    end if

    if(associated(DQVDTMSTINT)) then
       DQVDTMSTINT = 0.0
       do L=1,LM
       DQVDTMSTINT = DQVDTMSTINT + DQVDTMST(:,:,L)*DM(:,:,L)
       end do
    end if

    if(associated(DQVDTCHMINT)) then
       DQVDTCHMINT = 0.0
       do L=1,LM
       DQVDTCHMINT = DQVDTCHMINT + DQVDTCHM(:,:,L)*DM(:,:,L)
       end do
    end if

! QL Tendencies
! -------------
    if(associated(DQLDTPHYINT)) then
       DQLDTPHYINT = 0.0
       do L=1,LM
       DQLDTPHYINT = DQLDTPHYINT + DQLDTMST(:,:,L)*DM(:,:,L)
       end do
    end if

    if(associated(DQLDTMSTINT)) then
       DQLDTMSTINT = 0.0
       do L=1,LM
       DQLDTMSTINT = DQLDTMSTINT + DQLDTMST(:,:,L)*DM(:,:,L)
       end do
    end if

! QI Tendencies
! -------------
    if(associated(DQIDTPHYINT)) then
       DQIDTPHYINT = 0.0
       do L=1,LM
       DQIDTPHYINT = DQIDTPHYINT + DQIDTMST(:,:,L)*DM(:,:,L)
       end do
    end if

    if(associated(DQIDTMSTINT)) then
       DQIDTMSTINT = 0.0
       do L=1,LM
       DQIDTMSTINT = DQIDTMSTINT + DQIDTMST(:,:,L)*DM(:,:,L)
       end do
    end if

! QRAIN Tendencies
! -------------
    if(associated(DQRDTPHYINT)) then
       DQRDTPHYINT = 0.0
       do L=1,LM
       DQRDTPHYINT = DQRDTPHYINT + DQRDTMST(:,:,L)*DM(:,:,L)
       end do
    end if

    if(associated(DQRDTMSTINT)) then
       DQRDTMSTINT = 0.0
       do L=1,LM
       DQRDTMSTINT = DQRDTMSTINT + DQRDTMST(:,:,L)*DM(:,:,L)
       end do
    end if

! QSNOW Tendencies
! -------------
    if(associated(DQSDTPHYINT)) then
       DQSDTPHYINT = 0.0
       do L=1,LM
       DQSDTPHYINT = DQSDTPHYINT + DQSDTMST(:,:,L)*DM(:,:,L)
       end do
    end if

    if(associated(DQSDTMSTINT)) then
       DQSDTMSTINT = 0.0
       do L=1,LM
       DQSDTMSTINT = DQSDTMSTINT + DQSDTMST(:,:,L)*DM(:,:,L)
       end do
    end if

! QGRAUPEL Tendencies
! -------------
    if(associated(DQGDTPHYINT)) then
       DQGDTPHYINT = 0.0
       do L=1,LM
       DQGDTPHYINT = DQGDTPHYINT + DQGDTMST(:,:,L)*DM(:,:,L)
       end do
    end if

    if(associated(DQGDTMSTINT)) then
       DQGDTMSTINT = 0.0
       do L=1,LM
       DQGDTMSTINT = DQGDTMSTINT + DQGDTMST(:,:,L)*DM(:,:,L)
       end do
    end if

! OX Tendencies
! -------------
    if(associated(DOXDTPHYINT)) then
       DOXDTPHYINT = 0.0
       do L=1,LM
       DOXDTPHYINT = DOXDTPHYINT + DOXDTCHM(:,:,L)*DM(:,:,L)
       end do
       DOXDTPHYINT = DOXDTPHYINT * (MAPL_O3MW/MAPL_AIRMW)
    end if

    if(associated(DOXDTCHMINT)) then
       DOXDTCHMINT = 0.0
       do L=1,LM
       DOXDTCHMINT = DOXDTCHMINT + DOXDTCHM(:,:,L)*DM(:,:,L)
       end do
       DOXDTCHMINT = DOXDTCHMINT * (MAPL_O3MW/MAPL_AIRMW)
    end if

    if(SYNCTQ.eq.0. .and. SEQ_PHYS.lt.1.) then
      call MAPL_GetPointer(GIM(MOIST), DTDT_BL, 'DTDT_BL', alloc = .true. ,_RC)
      call MAPL_GetPointer(GIM(MOIST), DQDT_BL, 'DQDT_BL', alloc = .true. ,_RC)
      !- save 'boundary layer' tendencies of Q and T for the convection scheme
      DQDT_BL = DQVDTTRB
      DTDT_BL = 0.
      !- for SCM setup, TIT/TIF are not associated
      if( associated(TIF)) DTDT_BL = DTDT_BL + TIF/DPI
      if( associated(TIT)) DTDT_BL = DTDT_BL + TIT/DPI
    endif

    if(associated(DM )) deallocate(DM )
    if(associated(DPI)) deallocate(DPI)
    if(associated(FRI)) deallocate(FRI)
    if(associated(STN)) deallocate(STN)

!-stochastic-physics
    if(DO_SPPT) deallocate(TMP,RNDPERT)
    if(DO_SKEB) deallocate(SKEBU_WT,SKEBV_WT)
!-stochastic-physics

    deallocate( zero )

    call MAPL_TimerOff(STATE,"RUN")


    call MAPL_TimerOff(STATE,"TOTAL")

    RETURN_(ESMF_SUCCESS)

  end subroutine Run

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! SEQUENTIAL_PHYSICS=1 stage order (GWD has already run in Run):
!   SURF(1) -> TURBL(1: REFRESH + BL estimate) -> MOIST -> TURBL(2: DIFFUSE)
!   -> SURF(2) -> TURBL(3: UPDATE) -> CHEM(1,2) -> RAD
! The state is handed from child to child through the persistent arrays
! SEQ_U, SEQ_V, SEQ_T, SEQ_TH (TH = T/PK, T = (S - g z)/Cp, fixed PK and ZLE).
! Tendencies exported by the children are each relative to the state handed
! to that child, so Run's final sums (UIM+UIT+UIG, TIR+STN+TTN+FRI+TIG+TICU)
! need no change. FRI and TICU are heating terms that are not carried in the
! state chain (as in the legacy order).

  subroutine SequentialStages ( STATE, GCS, GIM, GEX, EXPORT, CLOCK, GCNames, VMG,  &
                                IM, JM, LM, DT, HGT_SURFACE, DEBUG_PHYINC,          &
                                HAVE_U, HAVE_V,                                     &
                                U, V, T, S, ZLE, PLE, DM, DPI,                      &
                                QV, QLLS, QLCN, QILS, QICN, QRAIN, QSNOW, QGRAUPEL, &
                                UIG, VIG, TIG, UIM, VIM, TTN, UIT, VIT, SIT, RC)

    type (MAPL_MetaComp),       pointer       :: STATE
    type (ESMF_GridComp),       pointer       :: GCS(:)
    type (ESMF_State),          pointer       :: GIM(:)
    type (ESMF_State),          pointer       :: GEX(:)
    type (ESMF_State),          intent(inout) :: EXPORT
    type (ESMF_Clock),          intent(inout) :: CLOCK
    character(len=ESMF_MAXSTR), pointer       :: GCNames(:)
    type (ESMF_VM),             intent(in   ) :: VMG
    integer,                    intent(in   ) :: IM, JM, LM
    real,                       intent(in   ) :: DT, HGT_SURFACE
    logical,                    intent(in   ) :: DEBUG_PHYINC, HAVE_U, HAVE_V
    real, pointer, dimension(:,:,:)           :: U, V, T, S, ZLE, PLE, DM, DPI
    real, pointer, dimension(:,:,:)           :: QV, QLLS, QLCN, QILS, QICN, QRAIN, QSNOW, QGRAUPEL
    real, pointer, dimension(:,:,:)           :: UIG, VIG, TIG, UIM, VIM, TTN, UIT, VIT, SIT
    integer, optional,          intent(out)   :: RC

    character(len=ESMF_MAXSTR)          :: IAm
    integer                             :: STATUS
    integer                             :: K

    type (MAPL_MetaComp),      pointer  :: CMETA
    real, pointer, dimension(:,:,:)     :: TRB_U, TRB_V, TRB_T, TRB_TH
    real, pointer, dimension(:,:,:)     :: MST_U, MST_V, MST_T, DQLMST, DQIMST
    real, pointer, dimension(:,:,:)     :: DTDT_BL, DQDT_BL, DTBLEST, DQBLEST
    real, pointer, dimension(:,:,:)     :: UAFMOIST, VAFMOIST, TAFMOIST, THAFMOIST
    real, pointer, dimension(:,:,:)     :: UAFDIFFUSE, VAFDIFFUSE, SAFDIFFUSE
    real, pointer, dimension(:,:,:)     :: UAFUPDATE, VAFUPDATE, SAFUPDATE
    real, pointer, dimension(:,:,:)     :: TFORCHEM, THFORCHEM, TFORRAD
    real, pointer, dimension(:,:,:)     :: INTDIS, TOPDIS, TICU

    real, allocatable, dimension(:,:,:) :: R1, R2

    real(ESMF_KIND_R8), dimension(IM,JM) :: WS, HS, W0, H0, W1, H1, SUMW, SUMH
    real(ESMF_KIND_R8)                   :: REL

    Iam = 'SequentialStages'

! Persistent work arrays
! ----------------------
    if (allocated(SEQ_U)) then
       if (size(SEQ_U,1)/=IM .or. size(SEQ_U,2)/=JM .or. size(SEQ_U,3)/=LM) then
          deallocate(SEQ_U,SEQ_V,SEQ_T,SEQ_TH,SEQ_PK,SEQ_GZ,SEQ_HGT)
          if (allocated(SEQ_TPRE)) deallocate(SEQ_TPRE,SEQ_QAFM)
       end if
    end if
    if (.not.allocated(SEQ_U)) then
       allocate(SEQ_U(IM,JM,LM),SEQ_V(IM,JM,LM),SEQ_T(IM,JM,LM),SEQ_TH(IM,JM,LM), &
                SEQ_PK(IM,JM,LM),SEQ_GZ(IM,JM,LM),SEQ_HGT(IM,JM,LM+1),stat=STATUS)
       VERIFY_(STATUS)
    end if
    if (DEBUG_PHYINC .and. .not.allocated(SEQ_TPRE)) then
       allocate(SEQ_TPRE(IM,JM,LM),SEQ_QAFM(IM,JM,LM),stat=STATUS)
       VERIFY_(STATUS)
    end if

    SEQ_PK = ((0.5*(PLE(:,:,0:LM-1)+PLE(:,:,1:LM))) / MAPL_P00)**MAPL_KAPPA
    SEQ_GZ = MAPL_GRAV*0.5*(ZLE(:,:,1:LM)+ZLE(:,:,0:LM-1))
    do K = 1,LM+1
       SEQ_HGT(:,:,K) = (ZLE(:,:,K-1) - ZLE(:,:,LM))
    enddo

! State after GWD
! ---------------
    SEQ_U = U
    SEQ_V = V
    if (HAVE_U) SEQ_U = U + DT*UIG
    if (HAVE_V) SEQ_V = V + DT*VIG
    SEQ_T  = T + DT*TIG*DPI
    SEQ_TH = SEQ_T/SEQ_PK

! Pointers to children's imports/exports
! --------------------------------------
    call MAPL_GetPointer(GIM(TURBL), TRB_U,  'U',  _RC)
    call MAPL_GetPointer(GIM(TURBL), TRB_V,  'V',  _RC)
    call MAPL_GetPointer(GIM(TURBL), TRB_T,  'T',  _RC)
    call MAPL_GetPointer(GIM(TURBL), TRB_TH, 'TH', _RC)
    call MAPL_GetPointer(GIM(MOIST), MST_U,  'U',  _RC)
    call MAPL_GetPointer(GIM(MOIST), MST_V,  'V',  _RC)
    call MAPL_GetPointer(GIM(MOIST), MST_T,  'T',  _RC)
    call MAPL_GetPointer(GIM(MOIST), DQLMST, 'DQLDTTRB', _RC)
    call MAPL_GetPointer(GIM(MOIST), DQIMST, 'DQIDTTRB', _RC)
    call MAPL_GetPointer(GIM(MOIST), DTDT_BL, 'DTDT_BL', alloc=.true., _RC)
    call MAPL_GetPointer(GIM(MOIST), DQDT_BL, 'DQDT_BL', alloc=.true., _RC)
    call MAPL_GetPointer(GEX(TURBL), DTBLEST, 'DTDT_BL_EST', alloc=.true., _RC)
    call MAPL_GetPointer(GEX(TURBL), DQBLEST, 'DQDT_BL_EST', alloc=.true., _RC)

    if (DEBUG_PHYINC) then
       SUMW = 0.0_ESMF_KIND_R8
       SUMH = 0.0_ESMF_KIND_R8
       W0 = SeqColW(QV,QLLS,QLCN,QILS,QICN,QRAIN,QSNOW,QGRAUPEL,DM)
       H0 = SeqColH(SEQ_T,QV,QILS,QICN,QSNOW,QGRAUPEL,DM)
    end if

! Surface Stage 1
!----------------
    call SeqSurfIn(GIM(SURF), SEQ_U, SEQ_V, SEQ_T, QV, HGT_SURFACE, LM, .true., .true., _RC)
    call SeqRun(STATE,GCS,GIM,GEX,EXPORT,CLOCK,GCNames,SURF,1,'TIME_IN_SFC',.false.,.false.,_RC)

! Turbulence Stage 1: REFRESH + boundary-layer tendency estimate
!----------------------------------------------------------------
    call SeqTurbIn()
    call SeqRun(STATE,GCS,GIM,GEX,EXPORT,CLOCK,GCNames,TURBL,1,'TIME_IN_TRB',.false.,.false.,_RC)

! BL tendencies for the convection scheme are forcing estimates only;
! they never modify the state
    DTDT_BL = DTBLEST
    DQDT_BL = DQBLEST
    DQLMST  = 0.0
    DQIMST  = 0.0

! Moist Processes
!----------------
    MST_U = SEQ_U
    MST_V = SEQ_V
    MST_T = SEQ_T
    if (DEBUG_PHYINC) then
       SEQ_TPRE = SEQ_T
       call StageBegin(SEQ_T)
    end if

    call Initialize_IncBundle_run( GIM(MOIST), EXPORT, MTRIinc, __RC__)  ! 3D non-weighted
    call Initialize_IncMBundle_run(GIM(MOIST), EXPORT, DM=DM,   __RC__)  ! 2D mass-weighted

    call SeqRun(STATE,GCS,GIM,GEX,EXPORT,CLOCK,GCNames,MOIST,1,'TIME_IN_MST',.false.,.true.,_RC)

    call SeqFill(EXPORT,'AFMST','Moist',DM,DT,VMG,QV,QLLS,QLCN,QILS,QICN,QRAIN,QSNOW,QGRAUPEL,DEBUG_PHYINC,_RC)

    call MAPL_GetObjectFromGC ( GCS(MOIST), CMETA, _RC)

    call Compute_IncBundle( GIM(MOIST), EXPORT, MTRIinc, STATE, __RC__)  ! 3D non-weighted
    call Compute_IncMBundle(GIM(MOIST), EXPORT, CMETA, DM=DM,   __RC__)  ! 2D mass-weighted

    call MAPL_GetPointer ( GEX(MOIST),  UAFMOIST,  'UAFMOIST', _RC)
    call MAPL_GetPointer ( GEX(MOIST),  VAFMOIST,  'VAFMOIST', _RC)
    call MAPL_GetPointer ( GEX(MOIST),  TAFMOIST,  'TAFMOIST', _RC)
    call MAPL_GetPointer ( GEX(MOIST), THAFMOIST, 'THAFMOIST', _RC)
    SEQ_U  =  UAFMOIST
    SEQ_V  =  VAFMOIST
    SEQ_T  =  TAFMOIST
    SEQ_TH = THAFMOIST
    if (DEBUG_PHYINC) then
       SEQ_QAFM = QV
       call StageEnd('MOIST',SEQ_T)
    end if

! Turbulence Stage 2: DIFFUSE
!----------------------------
    if (DEBUG_PHYINC) call StageBegin(SEQ_T)
    call SeqTurbIn()
    call SeqRun(STATE,GCS,GIM,GEX,EXPORT,CLOCK,GCNames,TURBL,2,'TIME_IN_TRB',.true.,.false.,_RC)

    call SeqFill(EXPORT,'AFSTG1','Stage1',DM,DT,VMG,QV,QLLS,QLCN,QILS,QICN,QRAIN,QSNOW,QGRAUPEL,DEBUG_PHYINC,_RC)

    call MAPL_GetPointer ( GEX(TURBL), UAFDIFFUSE, 'UAFDIFFUSE', _RC)
    call MAPL_GetPointer ( GEX(TURBL), VAFDIFFUSE, 'VAFDIFFUSE', _RC)
    call MAPL_GetPointer ( GEX(TURBL), SAFDIFFUSE, 'SAFDIFFUSE', _RC)
    SEQ_U  = UAFDIFFUSE
    SEQ_V  = VAFDIFFUSE
    SEQ_T  = (SAFDIFFUSE - SEQ_GZ)/MAPL_CP
    SEQ_TH = SEQ_T/SEQ_PK
    S      = SAFDIFFUSE
    if (DEBUG_PHYINC) call StageEnd('DIFFUSE',SEQ_T)

! Surface Stage 2
!----------------
    call SeqSurfIn(GIM(SURF), SEQ_U, SEQ_V, SEQ_T, QV, HGT_SURFACE, LM, .true., .true., _RC)
    call SeqRun(STATE,GCS,GIM,GEX,EXPORT,CLOCK,GCNames,SURF,2,'TIME_IN_SFC',.true.,.true.,_RC)

! Turbulence Stage 3: UPDATE
!---------------------------
    if (DEBUG_PHYINC) call StageBegin(SEQ_T)
    TRB_U  = SEQ_U
    TRB_V  = SEQ_V
    TRB_T  = SEQ_T
    TRB_TH = SEQ_TH
    S      = SAFDIFFUSE
    call SeqRun(STATE,GCS,GIM,GEX,EXPORT,CLOCK,GCNames,TURBL,3,'TIME_IN_TRB',.true.,.true.,_RC)

    call SeqFill(EXPORT,'AFSTG2','Stage2',DM,DT,VMG,QV,QLLS,QLCN,QILS,QICN,QRAIN,QSNOW,QGRAUPEL,DEBUG_PHYINC,_RC)

    call MAPL_GetPointer ( GEX(TURBL), UAFUPDATE, 'UAFUPDATE', _RC)
    call MAPL_GetPointer ( GEX(TURBL), VAFUPDATE, 'VAFUPDATE', _RC)
    call MAPL_GetPointer ( GEX(TURBL), SAFUPDATE, 'SAFUPDATE', _RC)
    SEQ_U  = UAFUPDATE
    SEQ_V  = VAFUPDATE
    SEQ_T  = (SAFUPDATE - SEQ_GZ)/MAPL_CP
    SEQ_TH = SEQ_T/SEQ_PK
    S      = SAFUPDATE
    if (DEBUG_PHYINC) call StageEnd('UPDATE',SEQ_T)

! Aerosol/Chemistry (T,TH from the sequential state)
!----------------------------------------------------
    call MAPL_GetPointer ( GIM(CHEM), TFORCHEM,   'T',  _RC)
    call MAPL_GetPointer ( GIM(CHEM), THFORCHEM,  'TH', _RC)
    TFORCHEM  = SEQ_T
    THFORCHEM = SEQ_TH

    call SeqRun(STATE,GCS,GIM,GEX,EXPORT,CLOCK,GCNames,CHEM,1,'TIME_IN_CHM',.false.,.true.,_RC)
    call SeqRun(STATE,GCS,GIM,GEX,EXPORT,CLOCK,GCNames,CHEM,2,'TIME_IN_CHM',.true.,.true.,_RC)

! Radiation
!----------
    call MAPL_GetPointer ( GIM(RAD), TFORRAD, 'T',  _RC)
    TFORRAD = SEQ_T
    call SeqRun(STATE,GCS,GIM,GEX,EXPORT,CLOCK,GCNames,RAD,1,'TIME_IN_RAD',.false.,.true.,_RC)

! Budget closure diagnostics
!---------------------------
    if (DEBUG_PHYINC) then
       W1 = SeqColW(QV,QLLS,QLCN,QILS,QICN,QRAIN,QSNOW,QGRAUPEL,DM)
       H1 = SeqColH(SEQ_T,QV,QILS,QICN,QSNOW,QGRAUPEL,DM)
       call MAPL_MaxMin('SEQPHYS: dW total      (kg/m2/s)', real( (W1-W0)/DT ))
       call MAPL_MaxMin('SEQPHYS: dW unaccounted(kg/m2/s)', real( (W1-W0-SUMW)/DT ))
       call MAPL_MaxMin('SEQPHYS: dH total      (W/m2)   ', real( (H1-H0)/DT ))
       call MAPL_MaxMin('SEQPHYS: dH unaccounted(W/m2)   ', real( (H1-H0-SUMH)/DT ))

       allocate(R1(IM,JM,LM),R2(IM,JM,LM),stat=STATUS); VERIFY_(STATUS)

       ! T: moist stage vs its exported tendency
       R1 = TAFMOIST - SEQ_TPRE - DT*TTN*DPI
       call SeqResidual(VMG,'T MOIST   vs TTN',R1,T,REL,_RC)
       ! T: turbulence (DIFFUSE+UPDATE) vs its exported tendency SIT/Cp
       R2 = SEQ_T - TAFMOIST - DT*(SIT/MAPL_CP)*DPI
       call SeqResidual(VMG,'T TURB    vs STN',R2,T,REL,_RC)
       ! T: sum of stage increments vs total increment (excluding RAD, FRI, TICU)
       R1 = (SEQ_T - T) - DT*DPI*(TIG + TTN + SIT/MAPL_CP)
       call SeqResidual(VMG,'T TOTAL   vs TIG+TTN+STN',R1,T,REL,_RC)
       ! T: what the state chain does not carry (heating added only in the final sum)
       call MAPL_GetPointer(GEX(TURBL), INTDIS, 'INTDIS', _RC)
       call MAPL_GetPointer(GEX(TURBL), TOPDIS, 'TOPDIS', _RC)
       call MAPL_GetPointer(GEX(MOIST), TICU, 'DTDTFRIC', _RC)
       R1 = DT*DPI*(INTDIS+TOPDIS)
       call MAPL_MaxMin('SEQPHYS: FRI heating not in chain (K)', R1)
       R1 = DT*DPI*TICU
       call MAPL_MaxMin('SEQPHYS: TICU not in chain (K)', R1)

       if (HAVE_U) then
          R1 = (SEQ_U - U) - DT*(UIG + UIM + UIT)
          call SeqResidual(VMG,'U TOTAL   vs UIG+UIM+UIT',R1,U,REL,_RC)
       end if
       if (HAVE_V) then
          R1 = (SEQ_V - V) - DT*(VIG + VIM + VIT)
          call SeqResidual(VMG,'V TOTAL   vs VIG+VIM+VIT',R1,V,REL,_RC)
       end if

       ! BL estimate (used by MOIST) vs what DIFFUSE+UPDATE actually did
       R1 = DTBLEST - (SEQ_T - TAFMOIST)/DT
       call MAPL_MaxMin('SEQPHYS: DTDT_BL_EST - actual', R1)
       R1 = DQBLEST - (QV - SEQ_QAFM)/DT
       call MAPL_MaxMin('SEQPHYS: DQDT_BL_EST - actual', R1)

       deallocate(R1,R2)
    end if

    RETURN_(ESMF_SUCCESS)

  contains

    subroutine SeqTurbIn()
      TRB_U  = SEQ_U
      TRB_V  = SEQ_V
      TRB_T  = SEQ_T
      TRB_TH = SEQ_TH
      S      = MAPL_CP*SEQ_T + SEQ_GZ
    end subroutine SeqTurbIn

    subroutine StageBegin(TT)
      real, intent(in) :: TT(:,:,:)
      WS = SeqColW(QV,QLLS,QLCN,QILS,QICN,QRAIN,QSNOW,QGRAUPEL,DM)
      HS = SeqColH(TT,QV,QILS,QICN,QSNOW,QGRAUPEL,DM)
    end subroutine StageBegin

    subroutine StageEnd(LABEL,TT)
      character(len=*), intent(in) :: LABEL
      real,             intent(in) :: TT(:,:,:)
      W1 = SeqColW(QV,QLLS,QLCN,QILS,QICN,QRAIN,QSNOW,QGRAUPEL,DM)
      H1 = SeqColH(TT,QV,QILS,QICN,QSNOW,QGRAUPEL,DM)
      SUMW = SUMW + (W1-WS)
      SUMH = SUMH + (H1-HS)
      call MAPL_MaxMin('SEQPHYS: dW '//LABEL//' (kg/m2/s)', real( (W1-WS)/DT ))
      call MAPL_MaxMin('SEQPHYS: dH '//LABEL//' (W/m2)   ', real( (H1-HS)/DT ))
    end subroutine StageEnd

  end subroutine SequentialStages

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Runs one child phase with the timer/TIME_IN_* bookkeeping of the legacy path

  subroutine SeqRun(STATE,GCS,GIM,GEX,EXPORT,CLOCK,GCNames,I,PHASE,TIMER,ACCUM,COUPLE,RC)
    type (MAPL_MetaComp),       pointer       :: STATE
    type (ESMF_GridComp),       pointer       :: GCS(:)
    type (ESMF_State),          pointer       :: GIM(:)
    type (ESMF_State),          pointer       :: GEX(:)
    type (ESMF_State),          intent(inout) :: EXPORT
    type (ESMF_Clock),          intent(inout) :: CLOCK
    character(len=ESMF_MAXSTR), pointer       :: GCNames(:)
    integer,                    intent(in   ) :: I, PHASE
    character(len=*),           intent(in   ) :: TIMER
    logical,                    intent(in   ) :: ACCUM, COUPLE
    integer, optional,          intent(out  ) :: RC

    character(len=ESMF_MAXSTR)          :: IAm
    integer                             :: STATUS
    real(kind=8)                        :: t1, t2
    real, pointer, dimension(:,:)       :: PTR2D

    Iam = 'SeqRun'
    STATUS = ESMF_SUCCESS

    call MAPL_TimerOn (STATE,GCNames(I))
     t1 = MPI_Wtime(status); VERIFY_(STATUS)
     call ESMF_GridCompRun (GCS(I), importState=GIM(I), exportState=GEX(I), clock=CLOCK, PHASE=PHASE, userRC=STATUS ); VERIFY_(STATUS)
     t2 = MPI_Wtime(status); VERIFY_(STATUS)
     call MAPL_GetPointer (EXPORT, PTR2D, TIMER, _RC)
     if (associated(PTR2D)) then
        if (ACCUM) then
           PTR2D = PTR2D + t2-t1
        else
           PTR2D = t2-t1
        end if
     end if
     if (COUPLE) call MAPL_GenericRunCouplers (STATE, I, CLOCK, _RC)
    call MAPL_TimerOff(STATE,GCNames(I))

    RETURN_(ESMF_SUCCESS)
  end subroutine SeqRun

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Interpolates the sequential state to the surface-layer height for SURF

  subroutine SeqSurfIn(GIMS, UU, VV, TT, QQ, HGT_SURFACE, LM, DOUV, DOTQ, RC)
    type (ESMF_State),  intent(inout) :: GIMS
    real,               intent(in   ) :: UU(:,:,:), VV(:,:,:), TT(:,:,:)
    real, pointer,      dimension(:,:,:) :: QQ
    real,               intent(in   ) :: HGT_SURFACE
    integer,            intent(in   ) :: LM
    logical,            intent(in   ) :: DOUV, DOTQ
    integer, optional,  intent(out  ) :: RC

    character(len=ESMF_MAXSTR)          :: IAm
    integer                             :: STATUS
    real, pointer, dimension(:,:)       :: UFORSURF, VFORSURF, SPD4SURF, TFORSURF, QFORSURF

    Iam = 'SeqSurfIn'

    if (DOUV) then
       call MAPL_GetPointer ( GIMS,  UFORSURF,  'UA',    _RC)
       call MAPL_GetPointer ( GIMS,  VFORSURF,  'VA',    _RC)
       call MAPL_GetPointer ( GIMS,  SPD4SURF,  'SPEED', _RC)
       if ( HGT_SURFACE .gt. 0.0 ) then
          call VertInterp(UFORSURF,UU,-SEQ_HGT,-HGT_SURFACE, _RC)
          call VertInterp(VFORSURF,VV,-SEQ_HGT,-HGT_SURFACE, _RC)
       else
          UFORSURF = UU(:,:,LM)
          VFORSURF = VV(:,:,LM)
       endif
       SPD4SURF = SQRT( UFORSURF*UFORSURF + VFORSURF*VFORSURF )
    end if

    if (DOTQ) then
       call MAPL_GetPointer ( GIMS,  TFORSURF,  'TA',    _RC)
       call MAPL_GetPointer ( GIMS,  QFORSURF,  'QA',    _RC)
       if ( HGT_SURFACE .gt. 0.0 ) then
          call VertInterp(TFORSURF,TT,-SEQ_HGT,-HGT_SURFACE, _RC)
          call VertInterp(QFORSURF,QQ,-SEQ_HGT,-HGT_SURFACE, positive_definite=.true., _RC)
       else
          TFORSURF = TT(:,:,LM)
          QFORSURF = QQ(:,:,LM)
       endif
    end if

    RETURN_(ESMF_SUCCESS)
  end subroutine SeqSurfIn

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Negative-water cleanup after a stage (same calls as the legacy path)

  subroutine SeqFill(EXPORT,SUF,LBL,DM,DT,VMG,QV,QLLS,QLCN,QILS,QICN,QRAIN,QSNOW,QGRAUPEL,DEBUG,RC)
    type (ESMF_State),  intent(inout) :: EXPORT
    character(len=*),   intent(in   ) :: SUF, LBL
    real, pointer,      dimension(:,:,:) :: DM, QV, QLLS, QLCN, QILS, QICN, QRAIN, QSNOW, QGRAUPEL
    real,               intent(in   ) :: DT
    type (ESMF_VM),     intent(in   ) :: VMG
    logical,            intent(in   ) :: DEBUG
    integer, optional,  intent(out  ) :: RC

    character(len=ESMF_MAXSTR)          :: IAm
    integer                             :: STATUS, L
    real, pointer, dimension(:,:,:)     :: PTR
    real(ESMF_KIND_R8), allocatable     :: NEGM(:,:)

    Iam = 'SeqFill'

    if (DEBUG) then
       allocate(NEGM(size(DM,1),size(DM,2)),stat=STATUS); VERIFY_(STATUS)
       NEGM = 0.0_ESMF_KIND_R8
       do L=1,size(DM,3)
          NEGM = NEGM - real( ( min(QV(:,:,L),0.) + min(QLLS(:,:,L),0.) + min(QLCN(:,:,L),0.)      &
                              + min(QILS(:,:,L),0.) + min(QICN(:,:,L),0.) + min(QRAIN(:,:,L),0.)   &
                              + min(QSNOW(:,:,L),0.) + min(QGRAUPEL(:,:,L),0.) )*DM(:,:,L), ESMF_KIND_R8 )
       end do
       call MAPL_MaxMin('SEQPHYS: fill mass '//LBL//' (kg/m2)', real(NEGM))
       deallocate(NEGM)
    end if

    call MAPL_GetPointer(EXPORT, PTR, 'DQVDT_FILL_'//SUF,   _RC)
    call FILLQ2ZERO( QV      , DM, DT=DT, DQDT=PTR, WARNING_LABEL="QV After "//LBL  , VM=VMG, _RC)
    call MAPL_GetPointer(EXPORT, PTR, 'DQLLSDT_FILL_'//SUF, _RC)
    call FILLQ2ZERO( QLLS    , DM, DT=DT, DQDT=PTR, WARNING_LABEL="QLLS After "//LBL, VM=VMG, _RC)
    call MAPL_GetPointer(EXPORT, PTR, 'DQLCNDT_FILL_'//SUF, _RC)
    call FILLQ2ZERO( QLCN    , DM, DT=DT, DQDT=PTR, WARNING_LABEL="QLCN After "//LBL, VM=VMG, _RC)
    call MAPL_GetPointer(EXPORT, PTR, 'DQILSDT_FILL_'//SUF, _RC)
    call FILLQ2ZERO( QILS    , DM, DT=DT, DQDT=PTR, WARNING_LABEL="QILS After "//LBL, VM=VMG, _RC)
    call MAPL_GetPointer(EXPORT, PTR, 'DQICNDT_FILL_'//SUF, _RC)
    call FILLQ2ZERO( QICN    , DM, DT=DT, DQDT=PTR, WARNING_LABEL="QICN After "//LBL, VM=VMG, _RC)
    call MAPL_GetPointer(EXPORT, PTR, 'DQRDT_FILL_'//SUF,   _RC)
    call FILLQ2ZERO( QRAIN   , DM, DT=DT, DQDT=PTR, WARNING_LABEL="QR After "//LBL  , VM=VMG, _RC)
    call MAPL_GetPointer(EXPORT, PTR, 'DQSDT_FILL_'//SUF,   _RC)
    call FILLQ2ZERO( QSNOW   , DM, DT=DT, DQDT=PTR, WARNING_LABEL="QS After "//LBL  , VM=VMG, _RC)
    call MAPL_GetPointer(EXPORT, PTR, 'DQGDT_FILL_'//SUF,   _RC)
    call FILLQ2ZERO( QGRAUPEL, DM, DT=DT, DQDT=PTR, WARNING_LABEL="QG After "//LBL  , VM=VMG, _RC)

    RETURN_(ESMF_SUCCESS)
  end subroutine SeqFill

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Column water (kg/m2) and column moist enthalpy (J/m2, ice referenced to liquid)

  function SeqColW(QV,QLLS,QLCN,QILS,QICN,QRAIN,QSNOW,QGRAUPEL,DM) result(W)
    real, dimension(:,:,:), intent(in) :: QV,QLLS,QLCN,QILS,QICN,QRAIN,QSNOW,QGRAUPEL,DM
    real(ESMF_KIND_R8)                 :: W(size(DM,1),size(DM,2))
    integer :: L
    W = 0.0_ESMF_KIND_R8
    do L=1,size(DM,3)
       W = W + real( (QV(:,:,L)+QLLS(:,:,L)+QLCN(:,:,L)+QILS(:,:,L)+QICN(:,:,L)  &
                     +QRAIN(:,:,L)+QSNOW(:,:,L)+QGRAUPEL(:,:,L))*DM(:,:,L), ESMF_KIND_R8 )
    end do
  end function SeqColW

  function SeqColH(TT,QV,QILS,QICN,QSNOW,QGRAUPEL,DM) result(H)
    real, dimension(:,:,:), intent(in) :: TT,QV,QILS,QICN,QSNOW,QGRAUPEL,DM
    real(ESMF_KIND_R8)                 :: H(size(DM,1),size(DM,2))
    integer :: L
    H = 0.0_ESMF_KIND_R8
    do L=1,size(DM,3)
       H = H + real( ( MAPL_CP*TT(:,:,L) + MAPL_ALHL*QV(:,:,L)                                   &
                     - MAPL_ALHF*(QILS(:,:,L)+QICN(:,:,L)+QSNOW(:,:,L)+QGRAUPEL(:,:,L)) )*DM(:,:,L), ESMF_KIND_R8 )
    end do
  end function SeqColH

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Prints global max-abs residual, residual relative to max-abs SCALE, and
! the unweighted global mean. Warns when the relative residual exceeds TOL.

  subroutine SeqResidual(VMG, LABEL, RES, SCALE, REL, RC)
    type (ESMF_VM),     intent(in ) :: VMG
    character(len=*),   intent(in ) :: LABEL
    real,               intent(in ) :: RES(:,:,:), SCALE(:,:,:)
    real(ESMF_KIND_R8), intent(out) :: REL
    integer, optional,  intent(out) :: RC

    character(len=ESMF_MAXSTR)  :: IAm
    integer                     :: STATUS
    real(ESMF_KIND_R8)          :: SMAX(2), GMAX(2), SSUM(2), GSUM(2)
    real(ESMF_KIND_R8), parameter :: TOL = 1.0e-6_ESMF_KIND_R8

    Iam = 'SeqResidual'

    SMAX(1) = real(maxval(abs(RES)),   ESMF_KIND_R8)
    SMAX(2) = real(maxval(abs(SCALE)), ESMF_KIND_R8)
    SSUM(1) = sum(real(RES,ESMF_KIND_R8))
    SSUM(2) = real(size(RES),ESMF_KIND_R8)
    call ESMF_VMAllReduce(VMG, sendData=SMAX, recvData=GMAX, count=2, reduceflag=ESMF_REDUCE_MAX, _RC)
    call ESMF_VMAllReduce(VMG, sendData=SSUM, recvData=GSUM, count=2, reduceflag=ESMF_REDUCE_SUM, _RC)
    REL = GMAX(1)/max(GMAX(2),tiny(1.0_ESMF_KIND_R8))

    if (MAPL_am_I_root()) then
       write(*,'(A,1X,A,3(1X,ES11.3))') 'SEQPHYS RESID', LABEL, GMAX(1), REL, GSUM(1)/GSUM(2)
       if (REL > TOL) write(*,'(A,1X,A,1X,ES11.3)') 'SEQPHYS WARNING: budget residual above tolerance:', LABEL, REL
    end if

    RETURN_(ESMF_SUCCESS)
  end subroutine SeqResidual

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  subroutine VertInterp(v2,v3,ple,pp,positive_definite,rc)

    real    , intent(OUT) :: v2(:,:)
    real    , intent(IN ) :: v3(:,:,:)
    real    , intent(IN ) :: ple(:,:,:)
    real    , intent(IN ) :: pp
    logical, optional, intent(IN ) :: positive_definite
    integer, optional, intent(OUT) :: rc

    real, dimension(size(v2,1),size(v2,2)) :: al,PT,PB
    integer k,km
    logical edge

    character*(10) :: Iam='VertInterp'

    km   = size(ple,3)-1
    edge = size(v3,3)==km+1

    _ASSERT(edge .or. size(v3,3)==km,'needs informative message')

    v2   = MAPL_UNDEF

    if(EDGE) then
       pb   = ple(:,:,km+1)
       do k=km,1,-1
          pt = ple(:,:,k)
          if(all(pb<pp)) exit
          where(pp>pt .and. pp<=pb)
             al = (pb-pp)/(pb-pt)
             v2 = v3(:,:,k)*al + v3(:,:,k+1)*(1.0-al)
          end where
          pb = pt
       end do
    else
       pb = 0.5*(ple(:,:,km)+ple(:,:,km+1))
       do k=km,2,-1
          pt = 0.5*(ple(:,:,k-1)+ple(:,:,k))
          if(all(pb<pp)) exit
          where( (pp>pt.and.pp<=pb) )
             al = (pb-pp)/(pb-pt)
             v2 = v3(:,:,k-1)*al + v3(:,:,k)*(1.0-al)
          end where
          pb = pt
       end do
       pt = 0.5*(ple(:,:,km)+ple(:,:,km-1))
       pb = 0.5*(ple(:,:,km)+ple(:,:,km+1))
          where( (pp>pb.and.pp<=ple(:,:,km+1)) )
             v2 = v3(:,:,km)
          end where
    end if

    if (present(positive_definite)) then
       if (positive_definite) then
          where (v2 < tiny(0.0))
             v2 = 0.0
          endwhere
       endif
    endif

    RETURN_(ESMF_SUCCESS)
  end subroutine VertInterp

  subroutine FILLQ2ZERO(Q, MASS, DT, DQDT, WARNING_LABEL, VM, RC)

    real, dimension(:,:,:),   intent(inout)  :: Q
    real, dimension(:,:,:),   intent(in)     :: MASS
    real, optional,           intent(in)     :: DT
    real, optional, pointer,  intent(out)    :: DQDT(:,:,:)
    character(*), optional,   intent(in)     :: WARNING_LABEL
    type(ESMF_VM), optional,  intent(in)     :: VM
    integer,                  intent(out)    :: RC

    integer :: IM, JM, LM
    integer :: i, j, l
    integer :: neg_count_local, total_count_local
    integer :: I1D(2), RANK, STATUS
    real    :: tpw_before, tpw_after, d_tpw
    real    :: positive_mass
    real    :: q_old

    character(len=ESMF_MAXSTR) :: IAm="FILLQ2ZERO"

    RC = 0

    IM = size(Q,1)
    JM = size(Q,2)
    LM = size(Q,3)

    !===============================================================
    ! 1. Count negative values BEFORE fixing
    !===============================================================
    if (present(WARNING_LABEL) .and. present(VM)) then
      neg_count_local   = count(Q < 0.0)
      total_count_local = size(Q)

      call ESMF_VMGet(VM, localPet=RANK, _RC)

      call ESMF_VMAllReduce(VM, sendData=[neg_count_local,total_count_local], &
                            recvData=I1D, count=2, &
                            reduceflag=ESMF_REDUCE_SUM, _RC)

      if ((RANK == 0) .and. (I1D(1) > 0)) then
        write(*,'(A,A,A,2X,"Count: ",I0,"/",I0," (",F5.1,"%)")')  &
             'WARNING: Negative values filled in ', trim(WARNING_LABEL), ':', &
             I1D(1), I1D(2), real(I1D(1))/real(I1D(2))*100.0
      endif
    endif

    !===============================================================
    ! 2. Save original Q if tendency is requested
    !===============================================================
    if (present(DQDT) .and. present(DT)) then
      if (associated(DQDT)) DQDT = Q
    endif

    !===============================================================
    ! 3. Moisture limiter: per-column mass-conserving Q fix
    !===============================================================
    do j = 1, JM
      do i = 1, IM

        !--- TPW_before: using the *original* Q
        tpw_before = 0.0
        do l = 1, LM
          tpw_before = tpw_before + Q(i,j,l) * MASS(i,j,l)
        end do

        !--- Clip negative Q locally
        do l = 1, LM
          if (Q(i,j,l) < 0.0) Q(i,j,l) = 0.0
        end do

        !--- TPW_after: using clipped Q
        tpw_after = 0.0
        do l = 1, LM
          tpw_after = tpw_after + Q(i,j,l) * MASS(i,j,l)
        end do

        d_tpw = tpw_before - tpw_after   ! >0 means mass was removed

        !--- Redistribute delta TPW to positive layers only
        if (abs(d_tpw) > 1.0e-15) then

          positive_mass = 0.0
          do l = 1, LM
            if (Q(i,j,l) > 0.0) positive_mass = positive_mass + MASS(i,j,l)
          end do

          if (positive_mass > 0.0) then
            do l = 1, LM
              if (Q(i,j,l) > 0.0) then
                Q(i,j,l) = Q(i,j,l) + d_tpw * ( MASS(i,j,l) / positive_mass )
                if (Q(i,j,l) < 0.0) Q(i,j,l) = 0.0  ! safety
              end if
            end do
          end if

        end if

      end do
    end do

    !===============================================================
    ! 4. Final DQDT tendencies if requested
    !===============================================================
    if (present(DQDT) .and. present(DT)) then
      if (associated(DQDT) .and. DT > 0.0) then
        DQDT = (Q - DQDT) / DT
      endif
    endif

  end subroutine FILLQ2ZERO

end module GEOS_PhysicsGridCompMod
