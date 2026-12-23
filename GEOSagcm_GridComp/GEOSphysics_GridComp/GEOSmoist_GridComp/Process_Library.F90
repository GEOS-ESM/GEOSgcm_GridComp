! $Id$

#include "MAPL_Generic.h"

!=============================================================================
!BOP

module GEOSmoist_Process_Library

  use ESMF
  use MAPL
  use GEOS_UtilsMod
  use GEOS_RadarMod     
  use module_mp_radar

  implicit none
  private

  character(len=ESMF_MAXSTR)              :: IAm="GEOSmoist_Process_Library"
  integer                                 :: STATUS

  logical :: DEBUG_TQ_ERRORS

  interface MELTFRZ
    module procedure MELTFRZ_3D
    module procedure MELTFRZ_2D
    module procedure MELTFRZ_1D
    module procedure MELTFRZ_SC
  end interface MELTFRZ
  interface ICE_FRACTION
    module procedure ICE_FRACTION_3D
    module procedure ICE_FRACTION_2D
    module procedure ICE_FRACTION_1D
    module procedure ICE_FRACTION_SC
  end interface ICE_FRACTION

  ! SRF_TYPE constants
  integer, parameter :: SRF_TYPE_OCEAN   = 0
  integer, parameter :: SRF_TYPE_LAND    = 1
  integer, parameter :: SRF_TYPE_SNOW    = 2
  integer, parameter :: SRF_TYPE_ICE     = 3
  integer, parameter :: SRF_TYPE_LANDICE = 4

  integer, parameter :: RAW_MODIS_POLYNOMIAL = 1
  integer, parameter :: LEGACY_ICE_POLYNOMIAL = 2
  integer, parameter :: V12_ICE_POLYNOMIAL   = 3
  integer :: ICE_FRACTION_POLYNOMIAL = 3

  logical :: JASON_PL = .false.
  logical :: KROK_PL = .false.
  logical :: LUGH_PL = .false.

  ! Shift parameters targeted for MODIS polynomial
  real :: GLAC_SHIFT_LANDICE =  0.0
  real :: GLAC_SHIFT_SEAICE  =  0.0
  real :: GLAC_SHIFT_SNOW    =  0.0
  real :: GLAC_SHIFT_OCEAN   =  0.0
  real :: GLAC_SHIFT_LAND    =  0.0
  real :: GLAC_SHIFT_CONV    =  5.0
  ! Slope parameters
  real :: GLAC_SLOPE_LANDICE =  1.0
  real :: GLAC_SLOPE_SEAICE  =  1.0
  real :: GLAC_SLOPE_SNOW    =  1.0
  real :: GLAC_SLOPE_OCEAN   =  1.0
  real :: GLAC_SLOPE_LAND    =  1.0
  real :: GLAC_SLOPE_CONV    =  0.8

  ! Jason ICE_FRACTION constants
   ! In anvil/convective clouds
   real, parameter :: LgT_ICE_ALL = 245.16
   real, parameter :: LgT_ICE_MAX = 261.16
   real, parameter :: LgT_ICE_PWR = 2.0
   ! Over Land Ice SRF_TYPE == 4
   real, parameter :: JliT_ICE_ALL = 236.16
   real, parameter :: JliT_ICE_MAX = 261.16
   real, parameter :: JliT_ICE_PWR = 5.0
   ! Over Ice SRF_TYPE == 3
   real, parameter :: JiT_ICE_ALL = 236.16
   real, parameter :: JiT_ICE_MAX = 261.16
   real, parameter :: JiT_ICE_PWR = 5.0
   ! Over Snow SRF_TYPE = 2
   real, parameter :: JsT_ICE_ALL = 236.16
   real, parameter :: JsT_ICE_MAX = 261.16 
   real, parameter :: JsT_ICE_PWR = 5.0
   ! Over Land     SRF_TYPE = 1
   real, parameter :: JlT_ICE_ALL = 239.16
   real, parameter :: JlT_ICE_MAX = 261.16
   real, parameter :: JlT_ICE_PWR = 2.0
   ! Over Oceans   SRF_TYPE = 0
   real, parameter :: JoT_ICE_ALL = 238.16
   real, parameter :: JoT_ICE_MAX = 263.16
   real, parameter :: JoT_ICE_PWR = 4.0

   logical :: USE_BERGERON = .FALSE.
   logical :: USE_AEROSOL_NN = .TRUE.
   logical :: USE_NCLOUD_CLIM = .FALSE.

   ! Size distribution dispersion scaling factors for [ICE|LIQ]_RADII_PARAM == 3.
   ! Increasing this value increases effective radius
   ! -----------------------------------------------------------------------------------------
   REAL :: LIQ_RAD3_DISP = 1.30
   REAL :: ICE_RAD3_DISP = 0.50

   !- Morrison-Gettelman (2008) Liquid Gamma Closure
   REAL :: MG_LIQ_DD_FLOOR = 5.e7 ! Droplet density floor
   REAL :: MG_LIQ_MU = 3.0        ! Shape parameter for droplet gamma dist
   !- Morrison-Gettelman (2008) ice mass-dimension power law:  m = a * D^b, b = 2
   REAL :: MG_ICE_A  = 0.069      ! prefactor a [kg m^-2] for b=2  (VERIFY against MG08)
   REAL :: MG_ICE_MU = 2.0        ! gamma-distribution shape parameter (tune; MG08 ice)

   integer :: WSUB_OPTION = -1
   integer :: PDFSHAPE = 1

 ! parameters
  real, parameter :: EPSILON =  MAPL_H2OMW/MAPL_AIRMW
  real, parameter :: K_COND  =  2.4e-2    ! J m**-1 s**-1 K**-1
  real, parameter :: DIFFU   =  2.2e-5    ! m**2 s**-1
  real, parameter :: taufrz  =  600.0     ! timescale for freezing
  real, parameter :: taumlt  =  300.0     ! timescale for melting
  real, parameter :: CFMIN   =  1.e-5     ! minimum cloud fraction
  real, parameter :: QAMIN   =  1.e-8     ! minimum cloud fraction
  real, parameter :: QCMIN   =  1.e-12    ! minimum condensate (ql & qi) values
  real, parameter :: QPMIN   =  1.e-15    ! minimum precipitate (qr, qs, qg) values
  real, parameter :: dQCmax  =  1.e-4
  real, parameter :: T_HOM   = -38.0      ! Homogeneous freezing at -38 C
  real, parameter :: T_WIDTH =  10.0      ! Homogeneous freezing with -38 : -28 C (LUGH 8.0: -38 : -30 C)
  real, parameter :: R_AIR     =  3.47e-3 !m3 Pa kg-1K-1

  ! LDRADIUS4
  ! Jason
  real, parameter :: abeta = 0.07
  real, parameter :: r13bbeta = 1./3. - 0.14
  real, parameter :: bx = 100.* (3./(4.*MAPL_PI))**(1./3.)
  ! Liquid  based on DOI 10.1088/1748-9326/3/4/045021
  real, parameter :: RHO_W   = 1000.0  ! Density of liquid water in kg/m^3
  real, parameter :: rho_s   = 100.0
  real, parameter :: rho_g   = 400.0
  real, parameter :: rho_i   = 890.0
  real, parameter :: Ldiss   = 0.07    ! tunable dispersion effect
  real, parameter :: Lk      = 0.75    ! tunable shape effect (0.5:1)
  real, parameter :: Lbe     = 1./3. - 0.14
  real, parameter :: Lbx   = Ldiss*1.e3*(3./(4.*MAPL_PI*Lk*RHO_W))**(1./3.) ! N31 form (no 1.e-3 factor)
                             ! LDRADIUS eqs are in cgs units

  ! combined constants
  real, parameter :: cpbgrav = MAPL_CP/MAPL_GRAV
  real, parameter :: gravbcp = MAPL_GRAV/MAPL_CP
  real, parameter :: alhlbcp = MAPL_ALHL/MAPL_CP
  real, parameter :: alhfbcp = MAPL_ALHF/MAPL_CP
  real, parameter :: alhsbcp = MAPL_ALHS/MAPL_CP

  ! options of the double Gaussian (ADG) PDF used with SHOC (default: unchanged)
  logical :: PDF_WQC_FULL = .false.  ! .true.: full cloud water flux including the correlation terms
  logical :: PDF_CQ_QSAT  = .false.  ! .true.: cq from the unperturbed qsat (default: qsat of the perturbed first plume)

  ! control for order of plumes
  logical :: SH_MD_DP = .FALSE.

  ! Radar parameters
  integer :: DBZ_VAR_INTERCP=2 ! use variable intercept parameters: 1 - on, 2 - snow boost, 3 - hail instead of graupel
  integer :: DBZ_LIQUID_SKIN=1 ! use liquid skin on snow(1) and graupel/hail(2) in warm environments
  logical :: refl10cm_allow_wet_graupel = .false.
  logical :: refl10cm_allow_wet_snow = .true.
  logical :: LIQUID_SKIN_SNOW = .false.
  logical :: LIQUID_SKIN_GRAUPEL = .false.
  logical :: LIQUID_SKIN_HAIL = .true.
  real, PARAMETER :: W_START = 6.0
  real, PARAMETER :: W_FULL  = 12.0

  ! Thompson radar constants
  LOGICAL, PARAMETER:: iiwarm = .false.
!..Rho_not used in fallspeed relations (rho_not/rho)**.5 adjustment.
  REAL, PARAMETER:: rho_not = 101325.0/(287.05*298.0)
!..Mass power law relations:  mass = am*D**bm
!.. Snow from Field et al. (2005), others assume spherical form.
  REAL, PARAMETER:: am_r = MAPL_PI*RHO_W/6.0
  REAL, PARAMETER:: bm_r = 3.0
  REAL, PARAMETER:: am_s = 0.069
  REAL, PARAMETER:: bm_s = 2.0
  REAL, PARAMETER:: bm_s_2 = 2.0**2
  REAL, PARAMETER:: bm_s_3 = 2.0**3
  REAL, PARAMETER:: am_g = MAPL_PI*rho_g/6.0
  REAL, PARAMETER:: bm_g = 3.0
  REAL, PARAMETER:: am_i = MAPL_PI*rho_i/6.0
  REAL, PARAMETER:: bm_i = 3.0
  REAL, PARAMETER:: am_s_r001 = (0.176/0.93) * (6.0/MAPL_PI) * (6.0/MAPL_PI) * (am_s/900.0)**2
  REAL           :: am_g_r001 = (0.176/0.93) * (6.0/MAPL_PI) * (6.0/MAPL_PI) * ((MAPL_PI*rho_g/6.0)/900.0)**2
!..Fallspeed power laws relations:  v = (av*D**bv)*exp(-fv*D)
!.. Rain from Ferrier (1994), ice, snow, and graupel from
!.. Thompson et al (2008). Coefficient fv is zero for graupel/ice.
  REAL, PARAMETER:: av_r = 4854.0
  REAL, PARAMETER:: bv_r = 1.0
  REAL, PARAMETER:: fv_r = 195.0
  REAL, PARAMETER:: av_s = 40.0
  REAL, PARAMETER:: bv_s = 0.55
  REAL, PARAMETER:: fv_s = 100.0
  REAL, PARAMETER:: av_g = 442.0
  REAL, PARAMETER:: bv_g = 0.89
  REAL, PARAMETER:: bv_i = 1.0
  REAL, PARAMETER:: av_c = 0.316946E8
  REAL, PARAMETER:: bv_c = 2.0
!..Variables holding a bunch of exponents and gamma values (cloud water,
!.. cloud ice, rain, snow, then graupel).
  REAL, DIMENSION(5,15), PRIVATE:: cce, ccg
  REAL, DIMENSION(15), PRIVATE::  ocg1, ocg2
  REAL, DIMENSION(7), PRIVATE:: cie, cig
  REAL, PRIVATE:: oig1, oig2, obmi
  REAL, DIMENSION(13), PRIVATE:: cre, crg
  REAL, PRIVATE:: ore1, org1, org2, org3, obmr
  REAL, DIMENSION(18), PRIVATE:: cse, csg
  REAL, PRIVATE:: oams, obms, ocms
  REAL, DIMENSION(12), PRIVATE:: cge, cgg
  REAL, PRIVATE:: oge1, ogg1, ogg2, ogg3, oamg, obmg, ocmg
!..Generalized gamma distributions for rain, graupel and cloud ice.
!.. N(D) = N_0 * D**mu * exp(-lamda*D);  mu=0 is exponential.
  REAL, PARAMETER:: mu_r = 0.0
  REAL, PARAMETER:: mu_g = 0.0
  REAL, PARAMETER:: mu_i = 0.0
!..Sum of two gamma distrib for snow (Field et al. 2005).
!.. N(D) = M2**4/M3**3 * [Kap0*exp(-M2*Lam0*D/M3)
!..    + Kap1*(M2/M3)**mu_s * D**mu_s * exp(-M2*Lam1*D/M3)]
!.. M2 and M3 are the (bm_s)th and (bm_s+1)th moments respectively
!.. calculated as function of ice water content and temperature.
  REAL, PARAMETER:: mu_s = 0.6357
  REAL, PARAMETER:: Kap0 = 490.6
  REAL, PARAMETER:: Kap1 = 17.46
  REAL, PARAMETER:: Lam0 = 20.78
  REAL, PARAMETER:: Lam1 = 3.29
!..Y-intercept parameter for graupel is not constant and depends on
!.. mixing ratio.  Also, when mu_g is non-zero, these become equiv
!.. y-intercept for an exponential distrib and proper values are
!.. computed based on same mixing ratio and total number concentration.
  REAL, PARAMETER:: gonv_min = 1.E2
  REAL, PARAMETER:: gonv_max = 1.E6
!> For snow moments conversions (from Field et al. 2005)
  REAL, DIMENSION(10), PARAMETER, PRIVATE:: &
  sa = (/ 5.065339, -0.062659, -3.032362, 0.029469, -0.000285, &
          0.31255,   0.000204,  0.003199, 0.0,      -0.015952/)
  REAL, DIMENSION(10), PARAMETER, PRIVATE:: &
  sb = (/ 0.476221, -0.015896,  0.165977, 0.007468, -0.000141, &
          0.060366,  0.000079,  0.000594, 0.0,      -0.003577/)

  REAL, PARAMETER:: sa3_bm_s = sa(3)*bm_s
  REAL, PARAMETER:: sa4_bm_s = sa(4)*bm_s
  REAL, PARAMETER:: sa6_bm_s = sa(6)*bm_s*bm_s
  REAL, PARAMETER:: sa7_bm_s = sa(7)*bm_s
  REAL, PARAMETER:: sa8_bm_s = sa(8)*bm_s*bm_s
  REAL, PARAMETER:: sa10_bm_s = sa(10)*bm_s*bm_s*bm_s

  REAL, PARAMETER:: sb3_bm_s = sb(3)*bm_s
  REAL, PARAMETER:: sb4_bm_s = sb(4)*bm_s
  REAL, PARAMETER:: sb6_bm_s = sb(6)*bm_s*bm_s
  REAL, PARAMETER:: sb7_bm_s = sb(7)*bm_s
  REAL, PARAMETER:: sb8_bm_s = sb(8)*bm_s*bm_s
  REAL, PARAMETER:: sb10_bm_s = sb(10)*bm_s*bm_s*bm_s

  REAL :: sa3_cse1, sa4_cse1, sa6_cse1, sa7_cse1, sa8_cse1, sa10_cse1
  REAL :: sb3_cse1, sb4_cse1, sb6_cse1, sb7_cse1, sb8_cse1, sb10_cse1
  REAL :: sa3_cse3, sa4_cse3, sa6_cse3, sa7_cse3, sa8_cse3, sa10_cse3
  REAL :: sb3_cse3, sb4_cse3, sb6_cse3, sb7_cse3, sb8_cse3, sb10_cse3

  REAL :: r2o7, lam_r000, lam_r001

  ! option for cloud liq/ice radii
  integer :: LIQ_RADII_PARAM = 1
  integer :: ICE_RADII_PARAM = 1

  ! defined to determine CNV_FRACTION
  real    :: CNV_FRACTION_MIN =  500.0
  real    :: CNV_FRACTION_MAX = 1500.0
  real    :: CNV_FRACTION_EXP =    1.0
   
  real    :: THOM =  MAPL_TICE - 38.0
  
  real    :: ICE_AUTO_TSC_CNV, DCS_CNV,  FDROPDUST, FDROPSOOT, FHETSOOT, FHETDUST
  real    :: ACC_ENH_ICE, ACC_ENH_CNV, AUT_SCALE_CNV, BKG_INP_SC_CNV
  
  logical :: DEBUG_GF2M = .FALSE.

    
  LOGICAL :: USE_CUP_2M_MOISTURE = .FALSE. ! use explicit 2M micropgysics in each plume DONIF
 
  logical :: GF2M_USE_CORRECTOR = .true.

  integer :: GF2M_W_OPTION        = 2
  integer :: GF2M_PLIQ_EFF_OPTION = 1

  real :: GF2M_DET_SCALE     = 1.0
  real :: GF2M_C1D_SCALE     = 1.0
  real :: GF2M_TOP_DET_SCALE = 1.0
  logical :: GF2M_DET_LEVEL_AVERAGE = .TRUE.
  
  real    :: GF2M_HOM_NEW_ICE_DIAM = 40.0e-6
  logical :: GF2M_ACTIVATE_ABOVE_CLOUD_BASE = .false.
   
  real :: GF2M_MIXED_PHASE_ICE_ONSET_T = 258.15
 
  ! Storage of aerosol properties for activation
  !type(AerPropsNew) :: AeroPropsNew(nsmx_par)
  !type(AerProps), allocatable, dimension (:,:,:) :: AeroProps

  ! Tracer Bundle things for convection
  type CNV_Tracer_Type
      real, pointer              :: Q(:,:,:) => null()
      real                       :: fscav = 0.0
      real                       :: Vect_Hcts(4)
      real                       :: KcScal(3)
      real                       :: convfaci2g
      real                       :: retfactor
      real                       :: liq_and_gas
      real                       :: online_cldliq
      real                       :: online_vud
      real                       :: ftemp_threshold
      logical                    :: use_gcc_washout
      logical                    :: use_gocart
      logical                    :: is_wetdep
      character(len=ESMF_MAXSTR) :: QNAME ! Tracer Name
      character(len=ESMF_MAXSTR) :: CNAME ! Component Name
  end type CNV_Tracer_Type
  type(CNV_Tracer_Type), allocatable :: CNV_Tracers(:)

  public :: DEBUG_TQ_ERRORS
  public :: WSUB_OPTION, PDFSHAPE, ANVIL_EVAP_SUBL3
  public :: CNV_Tracer_Type, CNV_Tracers, CNV_Tracers_Init
  public :: USE_BERGERON, USE_AEROSOL_NN, USE_NCLOUD_CLIM
  public :: LIQ_RAD3_DISP, ICE_RAD3_DISP
  public :: JASON_PL, KROK_PL, LUGH_PL
  public :: MG_ICE_MU, MG_ICE_A, MG_LIQ_DD_FLOOR, MG_LIQ_MU
  public :: RAW_MODIS_POLYNOMIAL, LEGACY_ICE_POLYNOMIAL, V12_ICE_POLYNOMIAL
  public :: ICE_FRACTION_POLYNOMIAL
  public :: SRF_TYPE_OCEAN, SRF_TYPE_LAND, SRF_TYPE_SNOW, SRF_TYPE_ICE, SRF_TYPE_LANDICE
  public :: GLAC_SHIFT_LANDICE, GLAC_SHIFT_SEAICE, GLAC_SHIFT_SNOW, GLAC_SHIFT_LAND, GLAC_SHIFT_OCEAN, GLAC_SHIFT_CONV
  public :: ICE_FRACTION, EVAP3, SUBL3, LDRADIUS4, BUOYANCY, BUOYANCY2
  public :: REDISTRIBUTE_CLOUDS_SCALAR, REDISTRIBUTE_CLOUDS, RADCOUPLE_SCALE_AWARE, RADCOUPLE, FIX_UP_CLOUDS
  public :: hystpdf_wbf, Bergeron_Partition_WBF
  public :: hystpdf, fix_up_clouds_2M, hystpdf_2M
  public :: FILLQ2ZERO
  public :: MELTFRZ
  public :: DIAGNOSE_PRECIP_TYPE
  public :: VertInterp, cs_interpolator
  public :: find_l, FIND_EIS, FIND_KLCL, GET_LCL_AGL
  public :: find_cldtop, find_cldbase, gw_prof
  public :: make_IceNumber, make_DropletNumber, make_RainNumber
  public :: dissipative_ke_heating
  public :: pdffrac, pdfcondensate, precalc_dblgss, partition_dblgss, partition_dblgss2
  public :: PDF_WQC_FULL, PDF_CQ_QSAT
  public :: CNV_FRACTION_MIN, CNV_FRACTION_MAX, CNV_FRACTION_EXP
  public :: SH_MD_DP, LIQ_RADII_PARAM, ICE_RADII_PARAM
  public :: update_cld, meltfrz_inst2M
  public :: FIX_NEGATIVE_PRECIP
  public :: FIND_KLID
  public :: smooth_cloud_binary
  public :: pdf_alpha
  public :: pfreezing
  public :: get_fac_eis
  public :: neg_adj_external
  public :: compute_sgs_vvel
  public :: cf_geom_correction
  public :: erfapp
  public :: compute_radar_diagnostics
  public :: init_refl10cm, calc_refl10cm
  public :: refl10cm_allow_wet_graupel, refl10cm_allow_wet_snow
  public :: DBZ_VAR_INTERCP, DBZ_LIQUID_SKIN
  public :: LIQUID_SKIN_SNOW, LIQUID_SKIN_GRAUPEL, LIQUID_SKIN_HAIL
  
  contains

  subroutine CNV_Tracers_Init(TR, RC)
    type (ESMF_FieldBundle), intent(inout) :: TR
    integer,       optional, intent(inout) :: RC
   ! Local
    type (ESMF_Field) :: FIELD
    integer :: TotalTracers, FriendlyTracers
    logical :: isPresent, isFriendly
    integer :: ind, N, F
    real    :: rtmp
    character(len=ESMF_MAXSTR), pointer, dimension(:) :: QNAMES
    character(len=ESMF_MAXSTR) :: QNAME, STR_CNV_TRACER

    call ESMF_FieldBundleGet(TR, FieldCount=TotalTracers, RC=STATUS); VERIFY_(STATUS)
    allocate(QNAMES(TotalTracers), stat=STATUS); VERIFY_(STATUS)
    call ESMF_FieldBundleGet(TR, fieldNameList=QNAMES, RC=STATUS); VERIFY_(STATUS)
    FriendlyTracers = 0
    do N=1,TotalTracers
       QNAME = trim(QNAMES(N))
       call ESMF_FieldBundleGet(TR, fieldName=trim(QNAME), Field=FIELD, RC=STATUS); VERIFY_(STATUS)
       call ESMF_AttributeGet  (FIELD, "FriendlyToMOIST",isPresent=isPresent, RC=STATUS); VERIFY_(STATUS)
       if(isPresent) then
          call ESMF_AttributeGet(FIELD, "FriendlyToMOIST", isFriendly, RC=STATUS); VERIFY_(STATUS)
          if (isFriendly) FriendlyTracers = FriendlyTracers + 1
       end if
    enddo

    ! see if we need to allocate
    if (allocated(CNV_Tracers)) then
      ASSERT_( size(CNV_Tracers) == FriendlyTracers )
    else
      call WRITE_PARALLEL ("List of species friendly to MoistGridComp:")
      ! fill CNV_Tracers
      allocate( CNV_Tracers(FriendlyTracers), stat=STATUS); VERIFY_(STATUS)
      F = 0
      do N=1,TotalTracers
         QNAME = trim(QNAMES(N))
         call ESMF_FieldBundleGet(TR, fieldName=trim(QNAME), Field=FIELD, RC=STATUS); VERIFY_(STATUS)
         call ESMF_AttributeGet  (FIELD, "FriendlyToMOIST",isPresent=isPresent, RC=STATUS); VERIFY_(STATUS)
         if(isPresent) then
            call ESMF_AttributeGet(FIELD, "FriendlyToMOIST", isFriendly, RC=STATUS); VERIFY_(STATUS)
            if (isFriendly) then
               ! Iterate the friendly index
               !-------------------------------
               F = F + 1
               ! Get items scavenging fraction
               !-------------------------------
               CNV_Tracers(F)%fscav = 0.0
               call ESMF_AttributeGet(FIELD, "ScavengingFractionPerKm", isPresent=isPresent, RC=STATUS); VERIFY_(STATUS)
               if(isPresent) then
                  call ESMF_AttributeGet(FIELD, "ScavengingFractionPerKm", CNV_Tracers(F)%fscav, RC=STATUS); VERIFY_(STATUS)
               end if
               ! Get component and tracer names
               !-------------------------------------------------------------------------------------
               ind= index(QNAME, '::')
               if (ind > 0) then
                  CNV_Tracers(F)%CNAME = trim(QNAME(1:ind-1))  ! Component name (e.g., GOCART, CARMA)
                  CNV_Tracers(F)%QNAME = trim(QNAME(ind+2:))
               end if
               ! Get items for the wet removal parameterization for gases based on the Henry's Law
               !-------------------------------------------------------------------------------------
               CNV_Tracers(F)%Vect_Hcts(:)=-99.
               call ESMF_AttributeGet(FIELD, "SetofHenryLawCts", isPresent=isPresent,  RC=STATUS); VERIFY_(STATUS)
               if (isPresent) then
                  call ESMF_AttributeGet(FIELD, "SetofHenryLawCts", CNV_Tracers(F)%Vect_Hcts,  RC=STATUS); VERIFY_(STATUS)
               end if
               ! Additional items, needed for GEOS-Chem washout parameterization
               !-------------------------------------------------------------------------------------
               ! Defaults
               CNV_Tracers(F)%is_wetdep       = .FALSE.
               CNV_Tracers(F)%use_gcc_washout = .FALSE.
               CNV_Tracers(F)%KcScal(:)       = 1.0
               CNV_Tracers(F)%retfactor       = 1.0
               CNV_Tracers(F)%liq_and_gas     = 0.0
               CNV_Tracers(F)%convfaci2g      = 0.0
               CNV_Tracers(F)%online_cldliq   = 0.0
               CNV_Tracers(F)%online_vud      = 1.0
               CNV_Tracers(F)%use_gocart      = .FALSE.
               CNV_Tracers(F)%ftemp_threshold = -999.0
               ! Check if GEOS-Chem washout should be used. Assume this is the case if Kc scale factors are
               ! present
               call ESMF_AttributeGet(FIELD, "SetofKcScalFactors", isPresent=isPresent, RC=STATUS); VERIFY_(STATUS)
               CNV_Tracers(F)%use_gcc_washout = isPresent
               ! If using GEOS-Chem parameterization, retrieve all necessary parameter
               if ( CNV_Tracers(F)%use_gcc_washout ) then
                  ! KC scale factors
                  call ESMF_AttributeGet(FIELD, "SetofKcScalFactors", isPresent=isPresent, RC=STATUS); VERIFY_(STATUS)
                  if (isPresent) then
                     call ESMF_AttributeGet(FIELD, "SetofKcScalFactors", CNV_Tracers(F)%KcScal, RC=STATUS); VERIFY_(STATUS)
                  end if
                  ! is this a wetdep species?
                  call ESMF_AttributeGet(FIELD, "IsWetDep", isPresent=isPresent, RC=STATUS); VERIFY_(STATUS)
                  if (isPresent) then
                     call ESMF_AttributeGet(FIELD, "IsWetDep", rtmp, RC=STATUS); VERIFY_(STATUS)
                     CNV_Tracers(F)%is_wetdep = ( rtmp == 1.0 )
                  end if
                  ! Gas-phase washout parameter for GEOS-Chem
                  call ESMF_AttributeGet (FIELD, "RetentionFactor",isPresent=isPresent, RC=STATUS); VERIFY_(STATUS)
                  if (isPresent) then
                     call ESMF_AttributeGet (FIELD, "RetentionFactor", CNV_Tracers(F)%retfactor, RC=STATUS); VERIFY_(STATUS)
                  endif
                  call ESMF_AttributeGet (FIELD, "LiqAndGas",isPresent=isPresent, RC=STATUS); VERIFY_(STATUS)
                  if (isPresent) then
                     call ESMF_AttributeGet (FIELD, "LiqAndGas", CNV_Tracers(F)%liq_and_gas, RC=STATUS); VERIFY_(STATUS)
                  endif
                  call ESMF_AttributeGet (FIELD, "ConvFacI2G",isPresent=isPresent, RC=STATUS); VERIFY_(STATUS)
                  if (isPresent) then
                     call ESMF_AttributeGet (FIELD, "ConvFacI2G", CNV_Tracers(F)%convfaci2g, RC=STATUS); VERIFY_(STATUS)
                  endif
                  call ESMF_AttributeGet (FIELD, "OnlineCLDLIQ",isPresent=isPresent, RC=STATUS); VERIFY_(STATUS)
                  if (isPresent) then
                     call ESMF_AttributeGet (FIELD, "OnlineCLDLIQ", CNV_Tracers(F)%online_cldliq, RC=STATUS); VERIFY_(STATUS)
                  endif
                  call ESMF_AttributeGet (FIELD,"OnlineVUD",isPresent=isPresent, RC=STATUS); VERIFY_(STATUS)
                  if (isPresent) then
                     call ESMF_AttributeGet (FIELD,"OnlineVUD", CNV_Tracers(F)%online_vud, RC=STATUS); VERIFY_(STATUS)
                  endif
                  call ESMF_AttributeGet (FIELD,"UseGOCART",isPresent=isPresent, RC=STATUS); VERIFY_(STATUS)
                  if (isPresent) then
                     call ESMF_AttributeGet (FIELD,"UseGOCART", rtmp, RC=STATUS); VERIFY_(STATUS)
                     CNV_Tracers(F)%use_gocart = ( rtmp == 1.0 )
                  endif
                  call ESMF_AttributeGet (FIELD,"GOCARTfTempThreshold",isPresent=isPresent, RC=STATUS); VERIFY_(STATUS)
                  if (isPresent) then
                     call ESMF_AttributeGet (FIELD,"GOCARTfTempThreshold", CNV_Tracers(F)%ftemp_threshold, RC=STATUS); VERIFY_(STATUS)
                  endif
               end if ! use_gcc_washout
               ! Get pointer to friendly tracers
               !-----------------------------------------
               call ESMFL_BundleGetPointerToData(TR, trim(QNAME), CNV_Tracers(F)%Q, RC=STATUS); VERIFY_(STATUS)
               ! Report tracer status
               !-----------------------------------------
               if (CNV_Tracers(F)%fscav > 1.e-6) then
                   WRITE(STR_CNV_TRACER,101) TRIM(QNAME), CNV_Tracers(F)%fscav
                   call WRITE_PARALLEL (trim(STR_CNV_TRACER))
               elseif (CNV_Tracers(F)%Vect_Hcts(1)>1.e-6) then
                   WRITE(STR_CNV_TRACER,102) TRIM(QNAME), CNV_Tracers(F)%Vect_Hcts
                   call WRITE_PARALLEL (trim(STR_CNV_TRACER))
               else
                   WRITE(STR_CNV_TRACER,103) TRIM(QNAME)
                   call WRITE_PARALLEL (trim(STR_CNV_TRACER))
               endif
101            FORMAT(a,' ScavengingFractionPerKm:',1(1x,f3.1))
102            FORMAT(a,' SetofHenryLawCts:',4(1x,es9.2))
103            FORMAT(a,' is transported by Moist')
               ! Additional information for GEOS-Chem washout species
               !-----------------------------------------------------
               if (CNV_Tracers(F)%use_gcc_washout .and. CNV_Tracers(F)%is_wetdep) then
                   STR_CNV_TRACER = TRIM(QNAME)//": will use GEOS-Chem washout formulation"
                   call WRITE_PARALLEL (trim(STR_CNV_TRACER))
                   WRITE(STR_CNV_TRACER,104) TRIM(QNAME), CNV_Tracers(F)%KcScal
                   call WRITE_PARALLEL (trim(STR_CNV_TRACER))
                   WRITE(STR_CNV_TRACER,105) TRIM(QNAME), CNV_Tracers(F)%retfactor
                   call WRITE_PARALLEL (trim(STR_CNV_TRACER))
                   WRITE(STR_CNV_TRACER,106) TRIM(QNAME), CNV_Tracers(F)%liq_and_gas
                   call WRITE_PARALLEL (trim(STR_CNV_TRACER))
                   WRITE(STR_CNV_TRACER,107) TRIM(QNAME), CNV_Tracers(F)%convfaci2g
                   call WRITE_PARALLEL (trim(STR_CNV_TRACER))
                   WRITE(STR_CNV_TRACER,108) TRIM(QNAME), CNV_Tracers(F)%online_cldliq
                   call WRITE_PARALLEL (trim(STR_CNV_TRACER))
                   WRITE(STR_CNV_TRACER,109) TRIM(QNAME), CNV_Tracers(F)%online_vud
                   call WRITE_PARALLEL (trim(STR_CNV_TRACER))
                   if (CNV_Tracers(F)%use_gocart)then
                       STR_CNV_TRACER = TRIM(QNAME)//": will treat like GOCART aerosol"
                       call WRITE_PARALLEL (trim(STR_CNV_TRACER))
                       WRITE(STR_CNV_TRACER,110) TRIM(QNAME), CNV_Tracers(F)%ftemp_threshold
                       call WRITE_PARALLEL (trim(STR_CNV_TRACER))
                   endif
               endif
104            FORMAT(a,' KcScaleFactors:',3(1x,es9.2))
105            FORMAT(a,' RetentionFactor:',1(1x,es9.2))
106            FORMAT(a,' Liq_and_gas:',1(1x,es9.2))
107            FORMAT(a,' ConvFacI2G:',1(1x,es9.2))
108            FORMAT(a,' online_cldliq:',1(1x,es9.2))
109            FORMAT(a,' online_vud:',1(1x,es9.2))
110            FORMAT(a,' ftemp_threshold:',1(1x,es9.2))
            end if
         end if
      enddo
    end if

    deallocate(QNAMES)

  end subroutine CNV_Tracers_Init

  subroutine smooth_cloud_binary(one_minus_sigma, &
                                 cf_in, ql_in, qi_in, qr_in, qs_in, qg_in, &
                                 cf_out, ql_out, qi_out, qr_out, qs_out, qg_out, &
                                 is_inverse)

    implicit none
    ! Inputs
    real, intent(in)  :: one_minus_sigma ! 0.0 (coarse) to 1.0 (fine)
    real, intent(in)  :: cf_in           ! Input cloud fraction
    real, intent(in)  :: ql_in, qi_in, qr_in, qs_in, qg_in ! Input mixing ratios
    logical, intent(in) :: is_inverse  ! .FALSE. for in-cloud smooth-to-binary
                                       ! .TRUE. for reverse in-cloud to mixing ratios 
    ! Outputs
    real, intent(out) :: cf_out
    real, intent(out) :: ql_out, qi_out, qr_out, qs_out, qg_out

    ! Internal Parameters
    real, parameter :: CF_BASE  = 0.01   ! 1% robust floor
    real, parameter :: EPS_BASE = 0.01   ! Damping factor
    real, parameter :: Q_THRESHOLD = 1.e-12 
    real :: binary_cf, eps_damp, scale_cfmin, denom

    ! 1. Calculate Adaptive Thresholds
    scale_cfmin = CF_BASE * (1.0 - 0.9 * one_minus_sigma)
    eps_damp    = EPS_BASE * (1.0 - one_minus_sigma)

    if (.not. is_inverse) then
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        ! FORWARD: GRID-MEAN -> SMOOTH BINARY
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        
        ! Determine Binary State
        if (cf_in >= 0.5) then
            binary_cf = 1.0
        else
            binary_cf = 0.0
        end if

        ! Blend CF toward Binary
        cf_out = (1.0 - one_minus_sigma) * cf_in + (one_minus_sigma * binary_cf)
        
        if (cf_out >= scale_cfmin) then
            denom = cf_out + eps_damp
            ql_out = ql_in / denom
            qi_out = qi_in / denom
            qr_out = qr_in / denom
            qs_out = qs_in / denom
            qg_out = qg_in / denom
        else
            cf_out = 0.0
            ql_out = 0.0; qi_out = 0.0; qr_out = 0.0; qs_out = 0.0; qg_out = 0.0
        end if

    else
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        ! INVERSE: IN-CLOUD -> GRID-MEAN
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        ! Note: Use this if you need to recover the mass-balanced 
        ! grid-mean after the radiation/microphysics step.
        
        cf_out = cf_in ! Typically you keep the modified CF
        
        denom = cf_in + eps_damp
        ql_out = ql_in * denom
        qi_out = qi_in * denom
        qr_out = qr_in * denom
        qs_out = qs_in * denom
        qg_out = qg_in * denom
    end if

  end subroutine smooth_cloud_binary

  function ICE_FRACTION_3D (TEMP,CNV_FRACTION,SRF_TYPE) RESULT(ICEFRCT)
      real, intent(in) :: TEMP(:,:,:),CNV_FRACTION(:,:),SRF_TYPE(:,:)
      real :: ICEFRCT(size(TEMP,1),size(TEMP,2),size(TEMP,3))
      real :: loc_glac
      integer :: i,j,l
      
      do l=1,size(TEMP,3)
      do j=1,size(TEMP,2)
      do i=1,size(TEMP,1)
        ICEFRCT(i,j,l) = ICE_FRACTION_SC(TEMP(i,j,l),CNV_FRACTION(i,j),SRF_TYPE(i,j))
      enddo
      enddo
      enddo
  end function ICE_FRACTION_3D

  function ICE_FRACTION_2D (TEMP,CNV_FRACTION,SRF_TYPE) RESULT(ICEFRCT)
      real, intent(in) :: TEMP(:,:),CNV_FRACTION(:,:),SRF_TYPE(:,:)
      real :: ICEFRCT(size(TEMP,1),size(TEMP,2))
      real :: loc_glac
      integer :: i,j
      
      do j=1,size(TEMP,2)
      do i=1,size(TEMP,1)
        ICEFRCT(i,j) = ICE_FRACTION_SC(TEMP(i,j),CNV_FRACTION(i,j),SRF_TYPE(i,j))
      enddo
      enddo
  end function ICE_FRACTION_2D

  function ICE_FRACTION_1D (TEMP,CNV_FRACTION,SRF_TYPE) RESULT(ICEFRCT)
      real, intent(in) :: TEMP(:),CNV_FRACTION(:),SRF_TYPE(:)
      real :: ICEFRCT(size(TEMP))
      real :: loc_glac
      integer :: i
           
      do i=1,size(TEMP)
        ICEFRCT(i) = ICE_FRACTION_SC(TEMP(i),CNV_FRACTION(i),SRF_TYPE(i))
      enddo
  end function ICE_FRACTION_1D

  function ICE_FRACTION_SC (TEMP,CNV_FRACTION,SRF_TYPE) RESULT(ICEFRCT)
      real, intent(in) :: TEMP,CNV_FRACTION,SRF_TYPE
      real             :: ICEFRCT
      real             :: t_cels, liq_frac_raw, taper, u
      real             :: tc_shifted, tc, ptc
      real             :: glac_shift_local, glac_slope_local
      real             :: ICEFRCT_C, ICEFRCT_M

      ! Use module-level active polynomial setting
      select case (ICE_FRACTION_POLYNOMIAL)
      case (RAW_MODIS_POLYNOMIAL)

          tc = MAX(-46.0,MIN(TEMP-MAPL_TICE,46.0)) 
          ptc = 7.6725 + 1.0118*(tc) + 0.1422*(tc)**2 + 0.0106*(tc)**3 + 0.000339*(tc)**4 + 0.00000395*(tc)**5
          ICEFRCT = 1.0 - (1.0/(1.0 + exp(-1.0*ptc)))

      case (LEGACY_ICE_POLYNOMIAL)
      
         ! ... [legacy code remains unchanged] ...
         ICEFRCT_C  = 0.00
         if ( TEMP <= LgT_ICE_ALL ) then
            ICEFRCT_C = 1.000
         else if ( (TEMP > LgT_ICE_ALL) .AND. (TEMP <= LgT_ICE_MAX) ) then
            ICEFRCT_C = SIN( 0.5*MAPL_PI*( 1.00 - ( TEMP - LgT_ICE_ALL ) / ( LgT_ICE_MAX - LgT_ICE_ALL ) ) )
         end if
         ICEFRCT_C = MIN(ICEFRCT_C,1.00)
         ICEFRCT_C = MAX(ICEFRCT_C,0.00)
         ICEFRCT_C = ICEFRCT_C**LgT_ICE_PWR

         select case (NINT(SRF_TYPE))
         case (SRF_TYPE_SNOW, SRF_TYPE_ICE, SRF_TYPE_LANDICE)
           ICEFRCT_M  = 0.00
           if ( TEMP <= JiT_ICE_ALL ) then
              ICEFRCT_M = 1.000 
           else if ( (TEMP > JiT_ICE_ALL) .AND. (TEMP <= JiT_ICE_MAX) ) then
              ICEFRCT_M = SIN( 0.5*MAPL_PI*( 1.00 - ( TEMP - JiT_ICE_ALL ) / ( JiT_ICE_MAX - JiT_ICE_ALL ) ) )
           end if
           ICEFRCT_M = MIN(ICEFRCT_M,1.00)
           ICEFRCT_M = MAX(ICEFRCT_M,0.00) 
           ICEFRCT_M = ICEFRCT_M**JiT_ICE_PWR
         case (SRF_TYPE_LAND)
           ICEFRCT_M  = 0.00
           if ( TEMP <= JlT_ICE_ALL ) then
              ICEFRCT_M = 1.000
           else if ( (TEMP > JlT_ICE_ALL) .AND. (TEMP <= JlT_ICE_MAX) ) then
              ICEFRCT_M = SIN( 0.5*MAPL_PI*( 1.00 - ( TEMP - JlT_ICE_ALL ) / ( JlT_ICE_MAX - JlT_ICE_ALL ) ) )
           end if
           ICEFRCT_M = MIN(ICEFRCT_M,1.00)
           ICEFRCT_M = MAX(ICEFRCT_M,0.00)
           ICEFRCT_M = ICEFRCT_M**JlT_ICE_PWR
         case (SRF_TYPE_OCEAN)
           ICEFRCT_M  = 0.00
           if ( TEMP <= JoT_ICE_ALL ) then
              ICEFRCT_M = 1.000
           else if ( (TEMP > JoT_ICE_ALL) .AND. (TEMP <= JoT_ICE_MAX) ) then
              ICEFRCT_M = SIN( 0.5*MAPL_PI*( 1.00 - ( TEMP - JoT_ICE_ALL ) / ( JoT_ICE_MAX - JoT_ICE_ALL ) ) )
           end if
           ICEFRCT_M = MIN(ICEFRCT_M,1.00)
           ICEFRCT_M = MAX(ICEFRCT_M,0.00)
           ICEFRCT_M = ICEFRCT_M**JoT_ICE_PWR
         case default
           print *, 'ICE_FRACTION_SC: Unknown SRF_TYPE = ',SRF_TYPE
           error stop
         end select

         ICEFRCT  = ICEFRCT_M*(1.0-CNV_FRACTION) + ICEFRCT_C*(CNV_FRACTION)
 
      case (V12_ICE_POLYNOMIAL)

         ! ---------------------------------------------------------
         ! GLAC_SHIFT and GLAC_SLOPE, blended to the convective values
         ! ---------------------------------------------------------
         select case (NINT(SRF_TYPE))
            case (SRF_TYPE_LANDICE)
               glac_shift_local = GLAC_SHIFT_LANDICE
               glac_slope_local = GLAC_SLOPE_LANDICE
            case (SRF_TYPE_ICE)
               glac_shift_local = GLAC_SHIFT_SEAICE
               glac_slope_local = GLAC_SLOPE_SEAICE
            case (SRF_TYPE_SNOW)
               glac_shift_local = GLAC_SHIFT_SNOW
               glac_slope_local = GLAC_SLOPE_SNOW
            case (SRF_TYPE_OCEAN)
               glac_shift_local = GLAC_SHIFT_OCEAN
               glac_slope_local = GLAC_SLOPE_OCEAN
            case (SRF_TYPE_LAND)
               glac_shift_local = GLAC_SHIFT_LAND
               glac_slope_local = GLAC_SLOPE_LAND
            case default
               glac_shift_local = GLAC_SHIFT_CONV
               glac_slope_local = GLAC_SLOPE_CONV
         end select
         glac_shift_local = glac_shift_local + (GLAC_SHIFT_CONV - glac_shift_local) * CNV_FRACTION
         glac_slope_local = glac_slope_local + (GLAC_SLOPE_CONV - glac_slope_local) * CNV_FRACTION

         ! Calculate the actual unclipped Celsius temperature
         t_cels = TEMP - MAPL_TICE

         tc = MAX(-46.0,MIN(t_cels,46.0)) 
         tc_shifted = tc + glac_shift_local

         ! Calculate new polynomial
         ptc = 7.6725 + 1.0118*(tc_shifted) + 0.1422*(tc_shifted)**2 + 0.0106*(tc_shifted)**3 + 0.000339*(tc_shifted)**4 + 0.00000395*(tc_shifted)**5
         ! slope scaling inside the exponential
         liq_frac_raw = 1.0/(1.0 + exp(-1.0*ptc*glac_slope_local))

         ! Calculate the smooth taper to force liquid to 0.0 at and below T_HOM
         ! u scales from 0.0 (at T_HOM = -40 C) to 1.0 (at T_HOM + T_WIDTH = -30 C)
         u = (t_cels - T_HOM) / T_WIDTH
         u = MAX(0.0, MIN(u, 1.0))

         ! C2-continuous Smootherstep: 6u^5 - 15u^4 + 10u^3
         ! Evaluated using Horner's method to avoid slow power (**) operators
         taper = (u**3) * (10.0 + u * (-15.0 + u * 6.0))

         ! 4. Apply the taper to the liquid fraction and compute the final ice fraction
         ! At and below -40 C: taper = 0.0 -> ICEFRCT = 1.0 (100% Ice)
         ! At and above -30 C: taper = 1.0 -> ICEFRCT = 1.0 - liq_frac_raw (Original Hu)
         ICEFRCT = 1.0 - (liq_frac_raw * taper)

     case default
       print *, 'ICE_FRACTION_SC: Unknown ICE_FRACTION_POLYNOMIAL = ', ICE_FRACTION_POLYNOMIAL
       error stop
     end select

     ! Final bounds check
     ICEFRCT = MIN(1.0, MAX(0.0, ICEFRCT))

  end function ICE_FRACTION_SC

   subroutine EVAP3(&
         DT      , &
         A_EFF   , &
         RHCR    , &
         PL      , &
         TE      , &
         QV      , &
         QL      , &
         QI      , &
         F       , &
         NL      , &
         NI      , &
         QS      , &
         CNV_FRC  )

      real, intent(in   ) :: DT
      real, intent(in   ) :: A_EFF
      real, intent(in   ) :: RHCR
      real, intent(in   ) :: PL
      real, intent(inout) :: TE
      real, intent(inout) :: QV
      real, intent(inout) :: QL,QI
      real, intent(inout) :: F
      real, intent(in   ) :: NL,NI
      real, intent(in   ) :: QS
      real, intent(in   ) :: CNV_FRC

      real :: ES,RADIUS,K1,K2,QCm,EVAP,RHx,QC

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!         EVAPORATION OF CLOUD WATER.             !!
      !!                                                 !!
      !!  DelGenio et al (1996, J. Clim., 9, 270-303)    !!
      !!  formulation  (Eq.s 15-17)                      !!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! 1. Saturation Vapor Pressure calculation (Pa)
      ES = 100.0 * PL * QS / ( (EPSILON) + (1.0-(EPSILON))*QS )

      ! 2. Relative Humidity ceiling
      RHx = MIN( QV/QS , 1.00 )  

      ! 3. Thermodynamic and Psychrometric microphysical diffusion factors
      K1 = (MAPL_ALHL**2) * RHO_W / ( K_COND*MAPL_RVAP*(TE**2))
      K2 = MAPL_RVAP * TE * RHO_W / ( DIFFU * (1000.0/PL) * ES )

      ! 4. LIQUID RADII EVALUATION
      if (KROK_PL .or. LUGH_PL) then
         ! LUGH: In-cloud QL (convective F=CLCN)
         if ( ( F > 0. ) .and. ( QL > 0. ) ) then
            QCm = QL/F
            RADIUS = LDRADIUS4(PL,TE,QCm,NL,NI,1,CNV_FRC)
         else
            RADIUS = 0.0
         end if
      else
         ! Pass grid-mean QL to perfectly balance the grid-mean drop concentration NL
         if (QL > 0.0) then
            RADIUS = LDRADIUS4(PL,TE,QL,NL,NI,1,CNV_FRC)
         else
            RADIUS = 0.0
         end if
      end if
  
      ! 5. Calculate Evaporation rate with explicit squared radius dependencies
      if ( (RHx < RHCR ) .and. (RADIUS > 0.0) ) then
         EVAP = A_EFF*QL*DT*(RHCR - RHx) / ((K1+K2)*RADIUS**2)
         EVAP = MAX(0.0, MIN( EVAP , QL ))
      else
         EVAP = 0.0
      end if
  
      ! 6. Macrophysical Cloud Fraction Adjustment
      QC = QL + QI
      if (QC > 0.0) then
         ! Linear relaxation of cloud fraction based on evaporated mass fraction
         F = MAX(0.0, MIN(1.0, F * ( QC - EVAP ) / QC ))
      end if
  
      ! 7. State Variable Updates
      QV = QV + EVAP
      QL = QL - EVAP
      TE = TE - alhlbcp*EVAP

   end subroutine EVAP3

   subroutine SUBL3( &
         DT        , &
         A_EFF     , &
         RHCR      , &
         PL        , &
         TE        , &
         QV        , &
         QL        , &
         QI        , &
         F         , &
         NL        , &
         NI        , &
         QS        , &
         CNV_FRC  )

      real, intent(in   ) :: DT
      real, intent(in   ) :: A_EFF
      real, intent(in   ) :: RHCR
      real, intent(in   ) :: PL
      real, intent(inout) :: TE
      real, intent(inout) :: QV
      real, intent(inout) :: QL,QI
      real, intent(inout) :: F
      real, intent(in   ) :: NL,NI
      real, intent(in   ) :: QS
      real, intent(in   ) :: CNV_FRC

      real :: ES,RADIUS,K1,K2,TEFF,QCm,SUBL,RHx,QC

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!         SUBLORATION OF CLOUD WATER.             !!
      !!                                                 !!
      !!  DelGenio et al (1996, J. Clim., 9, 270-303)    !!
      !!  formulation  (Eq.s 15-17)                      !!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! 1. Saturation Vapor Pressure calculation (Pa)
      ES = 100.0 * PL * QS / ( (EPSILON) + (1.0-(EPSILON))*QS )
      
      ! 2. Relative Humidity ceiling
      RHx = MIN( QV/QS , 1.00 )
      
      ! 3. Thermodynamic and Psychrometric microphysical diffusion factors
      ! Standardized to use your explicit project parameter: rho_i (890.0 kg/m^3)
      if (KROK_PL .or. LUGH_PL) then
         ! LUGH (N31): latent heat of vaporization in K1
         K1 = (MAPL_ALHL**2) * rho_i / ( K_COND*MAPL_RVAP*(TE**2))
      else
         K1 = (MAPL_ALHS**2) * rho_i / ( K_COND*MAPL_RVAP*(TE**2))
      end if
      K2 = MAPL_RVAP * TE * rho_i / ( DIFFU * (1000.0/PL) * ES )
      
      ! 4. ICE RADII EVALUATION
      if (KROK_PL .or. LUGH_PL) then
         ! LUGH: In-cloud QI (convective F=CLCN)
         if ( ( F > 0. ) .and. ( QI > 0. ) ) then
            QCm = QI/F
            RADIUS = LDRADIUS4(PL,TE,QCm,NL,NI,2,CNV_FRC)
         else
            RADIUS = 0.0
         end if
      else
         ! Pass grid-mean QI to perfectly balance the grid-mean crystal concentration NI
         if (QI > 0.0) then
            RADIUS = LDRADIUS4(PL,TE,QI,NL,NI,2,CNV_FRC)
         else
            RADIUS = 0.0
         end if
      end if
      
      ! 5. Calculate Sublimation rate with explicit squared radius dependencies
      if ( (RHx < RHCR) .and. (RADIUS > 0.0) ) then
         SUBL = A_EFF*QI*DT*(RHCR - RHx) / ((K1+K2)*RADIUS**2)
         SUBL = MAX(0.0, MIN( SUBL , QI ))
      else
         SUBL = 0.0
      end if 
         
      ! 6. Macrophysical Cloud Fraction Adjustment
      QC = QL + QI
      if (QC > 0.0) then
         ! Linear relaxation of cloud fraction based on sublimated mass fraction
         F = MAX(0.0, MIN(1.0, F * ( QC - SUBL ) / QC ))
      end if
      
      ! 7. State Variable Updates
      QV = QV + SUBL
      QI = QI - SUBL
      TE = TE - alhsbcp*SUBL

   end subroutine SUBL3

   function LDRADIUS4(PL,TE,QC,NNL,NNI,ITYPE,CNV_FRC) RESULT(RADIUS)

       REAL   , INTENT(IN) :: TE,PL,QC
       REAL   , INTENT(IN) :: NNL,NNI       ! number concentration [m-3]
       INTEGER, INTENT(IN) :: ITYPE
       REAL   , INTENT(IN) :: CNV_FRC
       REAL  :: RADIUS

       INTEGER, PARAMETER :: LIQUID=1, ICE=2

       REAL :: NNX
       REAL :: RHO
       REAL :: BB
       REAL :: LWC, IWC, IWC_SUN, IWC_2M
       REAL :: TC
       REAL :: AA
       REAL :: DROP_DENS
       REAL :: ICE_DENS
       REAL :: MEAN_MASS
       REAL :: inv_lambda
       REAL :: frac
       REAL :: R_VOLUME
       REAL :: poly, ICEFRCT
       REAL :: LWC_SAFE, NNL_SAFE
       REAL :: IWC_SAFE, NNI_SAFE_L

       ! LUGH (N31) inverse constants for radius calculations
       REAL, PARAMETER :: INV_4PI_RHO_I = 2.60417e-4  ! 3/(4*pi*917)
       REAL, PARAMETER :: INV_4PI_RHO_W = 2.38732e-4  ! 3/(4*pi*1000)

       ! Diameter-to-radius factor used by the Sun ice formulation.
       ! 3*sqrt(3)/8 for the assumed hexagonal-column geometry.
       REAL, PARAMETER :: geom_hex = 0.64952

       ! NNI is supplied in m^-3:
       REAL, PARAMETER :: NNI_SAFE  = 1.e0

       !-----------------------------------------------------------------------
       ! Air density
       !
       ! PL is assumed to be supplied in hPa.
       ! Convert to Pa for the ideal-gas equation.
       !-----------------------------------------------------------------------
       RHO = (100.0 * PL) / (MAPL_RGAS * TE)

       IF (ITYPE == LIQUID) THEN

          !====================================================================
          ! LIQUID CLOUD EFFECTIVE RADIUS
          !====================================================================

          !--------------------------------------------------------------------
          ! Liquid cloud-drop number concentration from aerosol activation.
          !
          ! NNL is supplied in m-3.
          ! Legacy parameterizations below require number concentration
          ! in cm-3, hence the factor 1.e-6.
          !--------------------------------------------------------------------
          NNX = MAX(NNL * 1.e-6, 10.0)
          IF (LIQ_RADII_PARAM == 1) THEN
             !-----------------------------------------------------------------
             ! Jason version
             !-----------------------------------------------------------------
             LWC = 1.e3 * RHO * QC
             RADIUS = MIN(60.e-6, MAX(5.0e-6, &
                       1.e-6 * bx * (LWC/NNX)**r13bbeta * abeta * 6.92))
          ELSE IF (LIQ_RADII_PARAM == 2) THEN
             !-----------------------------------------------------------------
             ! Liu and Daum (2000, 2005); Liu et al. (2008)
             !-----------------------------------------------------------------
             LWC = 1.e3 * RHO * QC
             RADIUS = MIN(60.e-6, MAX(5.0e-6, &
                       1.e-6 * Lbx * (LWC/NNX)**Lbe))
          ELSE IF (LIQ_RADII_PARAM == 3) THEN
              !====================================================================
              ! LIQUID DROPLET EFFECTIVE RADIUS
              !====================================================================
              ! Convert mixing ratio [kg/kg] to liquid water content [kg/m3]
              LWC = QC * RHO ! air density [kg/m3] * ice cloud mixing ratio [kg/kg]
              ! LUGH (N31): floors on LWC and NNL, linear CNV_FRC, Liu and Daum fallback
              IF (LWC > 0.0 .and. NNL > 0.0) THEN
                 ! Apply floors to prevent unrealistic radii from very low values
                 LWC_SAFE = MAX(LWC, 1.e-5)   ! 0.01 g/m^3 = 10 mg/m^3
                 NNL_SAFE = MAX(NNL, 1.e7)    ! 10 cm^-3 = 10^7 m^-3
                 R_VOLUME = (INV_4PI_RHO_W * LWC_SAFE / NNL_SAFE)**(1.0/3.0)
                 RADIUS = (LIQ_RAD3_DISP + 1.05 * CNV_FRC) * R_VOLUME
                 RADIUS = MIN(60.e-6, MAX(5.0e-6 + 7.5e-6 * CNV_FRC, RADIUS))
              ELSE
                 ! Liu and Daum (2000, 2005); Liu et al. (2008) Temperature Based
                 LWC = 1.e3 * LWC ! convert to [g/m3]
                 RADIUS = MIN(60.e-6, MAX(5.0e-6, &
                           1.e-6 * Lbx * (LWC/NNX)**Lbe))
              END IF
          ELSE
             !-----------------------------------------------------------------
             ! Morrison-Gettelman gamma closure.
             !
             ! NNL is the aerosol-activation-derived liquid number
             ! concentration [m-3].
             ! For a gamma distribution, the effective radius is
             !   re = M3 / M2
             ! and, using liquid water content and number concentration,
             !   re^3 =
             !       [3/(4*pi*rho_w)] *
             !       [(mu+1)(mu+2)/(mu+3)^2] *
             !       [LWC/N].
             !-----------------------------------------------------------------
             DROP_DENS = MAX(NNL, MG_LIQ_DD_FLOOR)
             LWC       = RHO * QC ! air density [kg/m3] * ice cloud mixing ratio [kg/kg]
             IF (LWC > 0.0 .AND. DROP_DENS > 0.0) THEN
                AA = ((3.0 * (MG_LIQ_MU + 2.0) * (MG_LIQ_MU + 1.0)) / &
                      (4.0 * MAPL_PI * RHO_W * (MG_LIQ_MU + 3.0)**2))**(1.0/3.0)
                RADIUS = AA * (LWC / DROP_DENS)**(1.0/3.0)
             ELSE
                RADIUS = 5.0e-6
             END IF
             RADIUS = MIN(60.e-6, MAX(5.0e-6, RADIUS))
          END IF

       ELSE IF (ITYPE == ICE) THEN

          !====================================================================
          ! ICE CLOUD EFFECTIVE RADIUS
          !====================================================================
          IF (ICE_RADII_PARAM == 1) THEN
             !-----------------------------------------------------------------
             ! Klaus/Wyser (1998)
             !-----------------------------------------------------------------
             IWC = 1.e3*RHO*QC ! air density [g/m3] * ice cloud mixing ratio [kg/kg]
             if(TE>MAPL_TICE .or. QC < 1.e-9) then
               BB = -2.
             else
               !- Added a safe numerical floor to prevent log10(0) or unphysical values
               BB = -2. + log10(MAX(IWC, 1.e-5)/50.)*(1.e-3*(MAPL_TICE-TE)**1.5)
             endif
             BB     = MIN((MAX(BB,-6.)),-2.)
             RADIUS = 377.4 + 203.3 * BB+ 37.91 * BB **2 + 2.3696 * BB **3
             RADIUS = MIN(150.e-6, MAX(5.e-6, 1.e-6*RADIUS)) ! Preserve legacy micron scaling
          ELSE IF (ICE_RADII_PARAM == 2) THEN
             !-----------------------------------------------------------------
             ! Sun (2001)
             !
             ! Modified temperature dependence: flatline at -40 C.
             !-----------------------------------------------------------------
             IWC = 1.e3*RHO*QC ! air density [g/m3] * ice cloud mixing ratio [kg/kg]
             TC = MAX(MIN(0.0, TE-MAPL_TICE),T_HOM)
             AA = 45.8966 * MAX(IWC,1.e-10)**0.2214
             BB = 0.79570 * MAX(IWC,1.e-10)**0.2535 * TC
             RADIUS = geom_hex * (1.2351 + 0.0105*TC) * (AA + BB)
             RADIUS = MIN(150.e-6, MAX(5.e-6, 1.e-6*RADIUS)) ! Preserve legacy micron scaling
          ELSE IF (ICE_RADII_PARAM == 3) THEN
             !====================================================================
             ! ICE EFFECTIVE RADIUS
             ! 
             ! Problem: DeMott activation severely underpredicts NNI in deep tropics
             ! (0.01-0.1 L^-1 vs observed 50-100 L^-1 from homogeneous freezing).
             ! This produces unrealistically large ice crystals (r_eff > 150 μm)
             ! that make tropical anvils too transparent to radiation.
             !
             ! Tighter limits on the radius here prevents unrealistically large ice crystals
             ! while preserving aerosol-cloud interactions in heterogeneous regimes.
             !====================================================================
             IWC = QC * RHO
             IF (LUGH_PL) THEN
                ! LUGH (N31): floors on IWC and NNI, linear CNV_FRC, Sun (2001) fallback
                IF (IWC > 0.0 .AND. NNI > 0.0) THEN
                   IWC_SAFE = MAX(IWC, 1.e-7)  ! 0.1 mg/m^3
                   NNI_SAFE_L = MAX(NNI, 0.1)  ! 0.1 L^-1 = 100 m^-3
                   R_VOLUME = (INV_4PI_RHO_I * IWC_SAFE / NNI_SAFE_L)**(1.0/3.0)
                   RADIUS = (ICE_RAD3_DISP + 1.3 * CNV_FRC) * R_VOLUME
                   RADIUS = MIN( 140.e-6 - (70.e-6 * (1.0 - CNV_FRC)), &
                                 MAX(30.e-6, RADIUS) )
                ELSE
                   ! Sun (2001) temperature-based fallback, flatline at -40 C (T_HOM)
                   IWC = 1.e3*IWC ! convert to [g/m3] for Sun (2001) formulation
                   TC = MAX(MIN(0.0, TE-MAPL_TICE),T_HOM)
                   AA = 45.8966 * MAX(IWC,1.e-10)**0.2214
                   BB = 0.79570 * MAX(IWC,1.e-10)**0.2535 * TC
                   RADIUS = geom_hex * (1.2351 + 0.0105*TC) * (AA + BB)
                   RADIUS = MIN(150.e-6, MAX(5.e-6, 1.e-6*RADIUS)) ! Preserve legacy micron scaling
                END IF
             ELSE
             IF (IWC > 1.e-12 .AND. NNI > NNI_SAFE) THEN
                ! Calculate the physical NNI-based radius. The condition above
                ! protects the calculation from division by very small NNI.
                R_VOLUME = ((3.0 * IWC) / &
                            (4.0 * MAPL_PI * 917.0 * NNI))**(1.0/3.0)
                RADIUS = (ICE_RAD3_DISP + 1.10 * SQRT(CNV_FRC)) * R_VOLUME
                ! ================================================================
                ! Decrease RICE maximum outside of deep CNV_FRC regions and anvils
                ! ================================================================
                RADIUS = MIN( 150.e-6 - (75.e-6 * (1.0 - SQRT(CNV_FRC))), &
                              MAX(25.e-6, RADIUS) )
             ELSE
                ! Fall back to a physically realistic baseline radius for pristine, 
                ! non-convective upper-trop cirrus instead of using the anvil scheme.
                RADIUS = 50.e-6 
             END IF
             END IF
          ELSE
             !-----------------------------------------------------------------
             ! Morrison-Gettelman ice power-law closure.
             ! This closure uses:
             !   QI  -> ice mass concentration
             !   NNI -> characteristic ice-particle number concentration
             ! NNI is the activation-derived INP concentration from the
             ! aerosol activation calculation.  In this radiation closure
             ! it is being used as the particle-number constraint that
             ! determines the characteristic ice size.
             !
             ! Mass-dimension relationship:
             !       m = MG_ICE_A * D^2
             ! for the MG ice b=2 assumption.
             !-----------------------------------------------------------------
             ICE_DENS = MAX(NNI, 1.0e-2)
             IWC      = RHO * QC ! air density [kg/m3] * ice cloud mixing ratio [kg/kg]
             IF (IWC > 1.0e-12 .AND. ICE_DENS > 0.0) THEN
                !--------------------------------------------------------------
                ! Mean mass per ice particle [kg]
                !--------------------------------------------------------------
                MEAN_MASS = IWC / ICE_DENS
                !--------------------------------------------------------------
                ! Characteristic inverse size.
                ! For a gamma distribution in particle diameter D:
                !   <D^2> = (mu+1)(mu+2) / lambda^2
                ! and therefore
                !   <m> = A (mu+1)(mu+2) / lambda^2.
                !--------------------------------------------------------------
                frac = MG_ICE_A * &
                       (MG_ICE_MU + 2.0) * &
                       (MG_ICE_MU + 1.0)
                IF (frac > 0.0 .AND. MEAN_MASS > 0.0) THEN
                   inv_lambda = SQRT(MEAN_MASS / frac)
                   !-----------------------------------------------------------
                   ! Effective radius.
                   ! For spherical-equivalent volume and projected area:
                   !       re = (2/3) M3/M2
                   ! For the gamma distribution:
                   !       M3/M2 = (mu+3)/lambda
                   ! Therefore:
                   !       re = (2/3)(mu+3)/lambda
                   !-----------------------------------------------------------
                   RADIUS = (2.0/3.0) * &
                            (MG_ICE_MU + 3.0) * &
                            inv_lambda
                ELSE
                   RADIUS = 15.e-6
                END IF
             ELSE
                ! Negligible ice water content.
                RADIUS = 15.e-6
             END IF
             !-----------------------------------------------------------------
             ! Radiation-scheme bounds.
             !-----------------------------------------------------------------
             RADIUS = MIN(150.e-6, MAX(5.e-6, RADIUS))
          END IF
       ELSE
          STOP "WRONG HYDROMETEOR type: CLOUD = 1 OR ICE = 2"
       END IF

   END FUNCTION LDRADIUS4

  subroutine RETURN_CAPE_CIN( L_max, ZLO, PLO, DZ, MSEp, Qp, Tve, Qsate, DQS, CAPE, CIN, BYNCY, LFC, LNB )

    integer,            intent(in)  :: L_max
    real,               intent(in)  :: MSEp, Qp
    real, dimension(:), intent(in)  :: ZLO, PLO, DZ, Tve, Qsate, DQS
    real,               intent(out) :: CAPE, CIN, LFC, LNB
    real, dimension(:), intent(out) :: BYNCY

    integer :: I, L, KLNB, KLFC
    real    :: Qpnew, Tp, Tvp, Tlcl, dq, b_dz
    logical :: aboveLNB, aboveLFC, aboveLCL

    aboveLNB = .false.
    aboveLFC = .false.
    Qpnew    = Qp

    CAPE  = 0.0
    CIN   = 0.0
    BYNCY(1:L_max) = 0.0
    LFC   = MAPL_UNDEF
    LNB   = MAPL_UNDEF

    ! Initial parcel temp at source level L_max
    Tp = MSEp - gravbcp * ZLO(L_max) - alhlbcp * Qp  
    Tlcl = find_tlcl( Tp, 100.0 * Qp / QSATE(L_max) )
    aboveLCL = (Tp < Tlcl)

    ! --- 1. Thermodynamic Loop (Calculate Buoyancy Profile) ---
    do L = L_max-1, 1, -1   

      ! Determine parcel Qp, Tp
      if (.not. aboveLCL) then
         Tp = Tp - gravbcp * (ZLO(L) - ZLO(L+1))                
         if (Tp < Tlcl) then
            Tp = Tp + gravbcp * (ZLO(L) - ZLO(L+1))             
            aboveLCL = .true.
         end if
      end if
      
      if (aboveLCL .and. Qpnew * alhlbcp > 0.01) then
         Tp = Tp - gravbcp * (ZLO(L) - ZLO(L+1)) / (1.0 + alhlbcp * DQS(L))     
         DO I = 1, 10                                                       
            dq = Qpnew - GEOS_QSAT(Tp, PLO(L))
            if (abs(dq * alhlbcp) < 0.01) exit
            Tp = Tp + dq * alhlbcp / (1.0 + alhlbcp * DQS(L))
            Qpnew = Qpnew - dq / (1.0 + alhlbcp * DQS(L))
         END DO
      end if
      
      Tp = MSEp - gravbcp * ZLO(L) - alhlbcp * Qpnew
      Tvp = Tp * (1.0 + MAPL_VIREPS * Qpnew)              

      BYNCY(L) = MAPL_GRAV * (Tvp - Tve(L)) / Tve(L)         

    end do

    ! --- 2. LFC/LNB Scanning Loop ---
    KLFC = L_max
    KLNB = L_max
    aboveLFC = .false.
    
    if (BYNCY(L_max-1) > 0.0) then
       do L = L_max-2, 1, -1   
          if (BYNCY(L) > 0.0 .and. BYNCY(L+1) <= 0.0) then
             KLFC = L
             aboveLFC = .true.
          end if
          if (aboveLFC .and. BYNCY(L) < 0.0) then
             KLNB = L
             exit
          end if
       end do
    else   
       do L = L_max-1, 1, -1
          if (BYNCY(L) > 0.0 .and. .not. aboveLFC) then
             KLFC = L
             aboveLFC = .true.
          end if
          if (aboveLFC .and. BYNCY(L) < 0.0) then
             KLNB = L
             exit
          end if
       end do
    end if
    
    LFC = ZLO(KLFC)
    LNB = ZLO(KLNB)

    ! --- 3. Explicit CIN & CAPE Summation ---
    ! CIN is defined as negative from KLFC to the surface (L_max)
    CIN = 0.0
    do L = KLFC, L_max
       b_dz = BYNCY(L) * DZ(L)
       if (b_dz < 0.0) CIN = CIN + b_dz
    end do
    
    ! CAPE is summed over the entire column wherever buoyancy is positive
    CAPE = 0.0
    do L = 1, L_max
       b_dz = BYNCY(L) * DZ(L)
       if (b_dz > 0.0) CAPE = CAPE + b_dz
    end do

  end subroutine RETURN_CAPE_CIN

  subroutine BUOYANCY2( IM, JM, LM, T, Q, QS, DQS, DZ, ZLO, PLO, PS, SBCAPE, MLCAPE, MUCAPE, &
                        SBCIN, MLCIN, MUCIN, BYNCY, LFC, LNB, LCL )

    ! Computes surface-based (SB), mixed-layer (ML) and most unstable (MU) versions
    ! of CAPE and CIN.

    integer,                intent(in)  :: IM, JM, LM
    real, dimension(:,:,:), intent(in)  :: T, Q, QS, DQS, DZ, ZLO, PLO
    real, dimension(:,:,:), intent(out) :: BYNCY
    real, pointer, dimension(:,:)       :: MLCAPE, MUCAPE, MLCIN, MUCIN
    real, dimension(:,:)                :: SBCAPE, SBCIN, LFC, LNB, LCL
    real, dimension(:,:),   intent(in)  :: PS

    integer :: I, J, L, Lev0
    real    :: MSEp, Qp, tmp1, tmp2, tmp_cape, tmp_cin
    real, dimension(LM) :: col_Tve

    ! Whether specific pointers are associated
    logical :: calc_ML, calc_MU
    calc_ML = associated(MLCAPE) .and. associated(MLCIN)
    calc_MU = associated(MUCAPE) .and. associated(MUCIN)

    !$OMP PARALLEL DO DEFAULT(NONE) &
    !$OMP SHARED(IM, JM, LM, T, Q, QS, DQS, DZ, ZLO, PLO, PS, SBCAPE, MLCAPE, MUCAPE, &
    !$OMP        SBCIN, MLCIN, MUCIN, BYNCY, LFC, LNB, LCL, calc_ML, calc_MU) &
    !$OMP PRIVATE(I, J, L, Lev0, MSEp, Qp, tmp1, tmp2, tmp_cape, tmp_cin, col_Tve)
    do J = 1, JM
       !DIR$ IVDEP
       do I = 1, IM

          ! 1. Precalculate Virtual Temperature for the entire column
          do L = 1, LM
             col_Tve(L) = T(I,J,L) * (1.0 + MAPL_VIREPS * Q(I,J,L))
             BYNCY(I,J,L) = MAPL_UNDEF
          end do

          ! -------------------------------------------------------------
          ! A. Mixed-Layer (ML) Calculation (lowest 90 hPa)
          ! -------------------------------------------------------------
          if (calc_ML) then
             MSEp = 0.0
             Qp   = 0.0
             tmp1 = 0.0
             Lev0 = LM
             
             do L = LM, 1, -1
                if (PS(I,J) - PLO(I,J,L) < 90.0) then
                   MSEp = MSEp + (T(I,J,L) + gravbcp * ZLO(I,J,L) + alhlbcp * Q(I,J,L)) * DZ(I,J,L)
                   Qp   = Qp   + Q(I,J,L) * DZ(I,J,L)
                   tmp1 = tmp1 + DZ(I,J,L)
                   Lev0 = L
                else
                   exit
                end if
             end do
             
             if (tmp1 > 0.0) then
                MSEp = MSEp / tmp1
                Qp   = Qp / tmp1
                
                call RETURN_CAPE_CIN( Lev0, ZLO(I,J,:), PLO(I,J,:), DZ(I,J,:), &
                                      MSEp, Qp, col_Tve(:), QS(I,J,:), DQS(I,J,:), &
                                      tmp_cape, tmp_cin, BYNCY(I,J,:), LFC(I,J), LNB(I,J) )
                                      
                if (tmp_cape > 0.0) then
                   MLCAPE(I,J) = tmp_cape
                   MLCIN(I,J)  = tmp_cin
                else
                   MLCAPE(I,J) = MAPL_UNDEF
                   MLCIN(I,J)  = MAPL_UNDEF
                end if
             else
                MLCAPE(I,J) = MAPL_UNDEF
                MLCIN(I,J)  = MAPL_UNDEF
             end if
          end if

          ! -------------------------------------------------------------
          ! B. Most Unstable (MU) Calculation (lowest 255 hPa)
          ! -------------------------------------------------------------
          if (calc_MU) then
             MUCAPE(I,J) = 0.0
             MUCIN(I,J)  = 0.0
             BYNCY(I,J,:) = MAPL_UNDEF
             LFC(I,J) = MAPL_UNDEF
             LNB(I,J) = MAPL_UNDEF
             
             do L = LM, 1, -1
                if (PS(I,J) - PLO(I,J,L) > 255.0) exit
                
                MSEp = T(I,J,L) + gravbcp * ZLO(I,J,L) + alhlbcp * Q(I,J,L)
                Qp   = Q(I,J,L)
                
                call RETURN_CAPE_CIN( L, ZLO(I,J,:), PLO(I,J,:), DZ(I,J,:), &
                                      MSEp, Qp, col_Tve(:), QS(I,J,:), DQS(I,J,:), &
                                      tmp1, tmp2, BYNCY(I,J,:), LFC(I,J), LNB(I,J) )
                                      
                if (tmp1 > MUCAPE(I,J)) then
                   MUCAPE(I,J) = tmp1
                   MUCIN(I,J)  = tmp2
                end if
             end do
             
             if (MUCAPE(I,J) <= 0.0) then
                MUCAPE(I,J) = MAPL_UNDEF
                MUCIN(I,J)  = MAPL_UNDEF
             end if
          end if

          ! -------------------------------------------------------------
          ! C. Surface-Based (SB) Calculation
          ! -------------------------------------------------------------
          MSEp = T(I,J,LM) + gravbcp * ZLO(I,J,LM) + alhlbcp * Q(I,J,LM)
          Qp   = Q(I,J,LM)
          
          call RETURN_CAPE_CIN( LM, ZLO(I,J,:), PLO(I,J,:), DZ(I,J,:), &
                                MSEp, Qp, col_Tve(:), QS(I,J,:), DQS(I,J,:), &
                                tmp_cape, tmp_cin, BYNCY(I,J,:), LFC(I,J), LNB(I,J) )
                                
          if (tmp_cape > 0.0) then  
             SBCAPE(I,J) = tmp_cape 
             SBCIN(I,J)  = tmp_cin  
             ! =========================================================
             ! CALLING-LEVEL PATCH: If LNB fell back to the surface layer (0m) 
             ! but CAPE is strongly active, it's a diagnostic breakthrough error.
             ! Flag it as undefined so it breaks cleanly in NetCDF.
             ! =========================================================
             if (LNB(I,J) == ZLO(I,J,LM)) then
                LNB(I,J) = MAPL_UNDEF
             endif
          else          
             SBCAPE(I,J) = MAPL_UNDEF
             SBCIN(I,J)  = MAPL_UNDEF
             LFC(I,J)    = MAPL_UNDEF  ! Standard cleanup for stable air
             LNB(I,J)    = MAPL_UNDEF
          end if

       end do
    end do
    !$OMP END PARALLEL DO

  end subroutine BUOYANCY2

  subroutine BUOYANCY( T, Q, QS, DQS, DZ, ZLO, BUOY, CAPE, INHB)


    ! !DESCRIPTION: Computes the buoyancy $ g \frac{T_c-T_e}{T_e} $ at each level
    !  for a parcel raised from the surface. $T_c$ is the virtual temperature of
    !  the parcel and $T_e$ is the virtual temperature of the environment.

    real, dimension(:,:,:),   intent(in)  :: T, Q, QS, DQS, DZ, ZLO
    real, dimension(:,:,:),   intent(out) :: BUOY
    real, dimension(:,:),     intent(out) :: CAPE, INHB

    integer :: L, LM

    LM = size(T,3)

    BUOY(:,:,LM) =  T(:,:,LM) + gravbcp*ZLO(:,:,LM) + alhlbcp*Q(:,:,LM)

    do L=LM-1,1,-1
       BUOY(:,:,L) = BUOY(:,:,LM) - (T(:,:,L) + gravbcp*ZLO(:,:,L) + alhlbcp*QS(:,:,L))
       BUOY(:,:,L) = MAPL_GRAV*BUOY(:,:,L) / ( (1.+ alhlbcp*DQS(:,:,L))*T(:,:,L) )
    enddo

    BUOY(:,:,LM) = 0.0

    CAPE = 0.
    INHB = 0.

    do L=1,LM-1
       where(BUOY(:,:,L)>0.)
          CAPE = CAPE + BUOY(:,:,L)*DZ(:,:,L)
       end where
       where(BUOY(:,:,L)<0.)
          INHB = INHB - BUOY(:,:,L)*DZ(:,:,L)
       end where
    end do

    where(CAPE <= 0.0)
       CAPE=MAPL_UNDEF
       INHB=MAPL_UNDEF
    end where

  end subroutine BUOYANCY

  subroutine RADCOUPLE_SCALE_AWARE(  &
         TE, PL, CF, AF, QV,         &
         QClLS, QCiLS, QClAN, QCiAN, &
         QRN_ALL, QSN_ALL, QGR_ALL,  &
         NL, NI, CNV_FRC,            &
         RAD_QV, RAD_QL, RAD_QI,     &
         RAD_QR, RAD_QS, RAD_QG,     &
         RAD_CF, RAD_RL, RAD_RI,     &
         FAC_RL, MIN_RL, MAX_RL,     &
         FAC_RI, MIN_RI, MAX_RI)

      implicit none

      real, intent(in ) :: TE, PL, AF, CF, QV
      real, intent(in ) :: QClAN, QCiAN, QClLS, QCiLS
      real, intent(in ) :: QRN_ALL, QSN_ALL, QGR_ALL
      real, intent(in ) :: NL, NI, CNV_FRC
      real, intent(out) :: RAD_QV, RAD_QL, RAD_QI, RAD_QR, RAD_QS, RAD_QG
      real, intent(out) :: RAD_CF, RAD_RL, RAD_RI
      real, intent(in ) :: FAC_RL, MIN_RL, MAX_RL, FAC_RI, MIN_RI, MAX_RI

      ! Local variables
      real :: tot_QL, tot_QI, w, eff_floor
      real :: div_cf

      ! 1. Pass through water vapor
      RAD_QV = QV

      ! 2. Combine inputs for Total Cloud Fraction and Cloud Condensates
      tot_QL = QClLS + QClAN
      tot_QI = QCiLS + QCiAN
      
      ! Use Maximum-Random Overlap for Radiation footprint
      RAD_CF = CF + AF - (CF * AF)
      RAD_CF = MAX(MIN(RAD_CF, 1.0), 0.0) ! Safegaurd to [0,1]

      ! 3. Process clouds if there is fraction OR resolved condensate
      if (RAD_CF >= CFMIN .or. (tot_QL + tot_QI) >= QCMIN) then
        
        ! Secure a strict safe lower floor for branchless division protection
        div_cf = MAX(RAD_CF, CFMIN)

        ! In-cloud specific humidities scaled up safely and capped at 0.01 max
        RAD_QL = MIN(tot_QL  / div_cf, 0.01)
        RAD_QI = MIN(tot_QI  / div_cf, 0.01)
        RAD_QR = MIN(QRN_ALL / div_cf, 0.01)
        RAD_QS = MIN(QSN_ALL / div_cf, 0.01)
        RAD_QG = MIN(QGR_ALL / div_cf, 0.01)
        
        ! Enforce the conditional lower bounds cleanly
        if (tot_QL  < QCMIN) RAD_QL = 0.0
        if (tot_QI  < QCMIN) RAD_QI = 0.0
        if (QRN_ALL < QPMIN) RAD_QR = 0.0
        if (QSN_ALL < QPMIN) RAD_QS = 0.0
        if (QGR_ALL < QPMIN) RAD_QG = 0.0
        
      else 
        ! Clear sky              
        RAD_CF = 0.0
        RAD_QL = 0.0; RAD_QI = 0.0; RAD_QR = 0.0; RAD_QS = 0.0; RAD_QG = 0.0
      end if
          
      ! 4. LIQUID RADII (Pass GRID-MEAN mixing ratio tot_QL to maintain LDRADIUS4 assumptions)
      if (tot_QL > 0.0 .and. RAD_CF > 0.0) then 
        RAD_RL = MAX( MIN_RL, MIN(LDRADIUS4(PL,TE,tot_QL,NL,NI,1,CNV_FRC) * FAC_RL, MAX_RL) )
      else
        RAD_RL = MAPL_UNDEF
      end if
    
      ! 5. ICE RADII (Pass GRID-MEAN mixing ratio tot_QI to maintain LDRADIUS4 assumptions)
      if (tot_QI > 0.0 .and. RAD_CF > 0.0) then
        RAD_RI = MAX( MIN_RI, MIN(LDRADIUS4(PL,TE,tot_QI,NL,NI,2,CNV_FRC) * FAC_RI, MAX_RI) )
      else
        RAD_RI = MAPL_UNDEF
      end if

      ! 6. PRECIPITATION RADII DIAGNOSTICS (Placeholder for your radiation driver interface)
      ! Note: Ensure RAD_QS and RAD_QG scale correctly with your rho_s and rho_g constants.

   end subroutine RADCOUPLE_SCALE_AWARE

   subroutine RADCOUPLE(  &
         TE,              &
         PL,              &
         CF,              &
         AF,              &
         QV,              &
         QClLS,           &
         QCiLS,           &
         QClAN,           &
         QCiAN,           &
         QRN_ALL,         &
         QSN_ALL,         &
         QGR_ALL,         &
         NL,              &
         NI,              &
         CNV_FRC,         &
         RAD_QV,          &
         RAD_QL,          &
         RAD_QI,          &
         RAD_QR,          &
         RAD_QS,          &
         RAD_QG,          &
         RAD_CF,          &
         RAD_RL,          &
         RAD_RI,          &
         FAC_RL, MIN_RL, MAX_RL, &
         FAC_RI, MIN_RI, MAX_RI)

      real, intent(in ) :: TE
      real, intent(in ) :: PL
      real, intent(in ) :: AF,CF, QV, QClAN, QCiAN, QClLS, QCiLS
      real, intent(in ) :: QRN_ALL, QSN_ALL, QGR_ALL
      real, intent(in ) :: NL,NI, CNV_FRC
      real, intent(out) :: RAD_QV,RAD_QL,RAD_QI,RAD_QR,RAD_QS,RAD_QG,RAD_CF,RAD_RL,RAD_RI
      real, intent(in ) :: FAC_RL, MIN_RL, MAX_RL, FAC_RI, MIN_RI, MAX_RI

      ! Limits on Radii needed to ensure
      ! correct behavior of cloud optical
      ! properties currently calculated in
      ! sorad and irrad (1e-6 m = micron)

      ! water vapor
      RAD_QV = QV

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Total cloud fraction
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      RAD_CF = MAX(MIN(CF+AF,1.0),0.0)
      if ( RAD_CF >= CFMIN ) then
        ! Total In-cloud liquid
        if ( (QClLS + QClAN) >= QCMIN ) then
           RAD_QL = ( QClLS + QClAN ) / RAD_CF
        else
           RAD_QL = 0.0
        end if
        ! Total In-cloud ice
        if ( (QCiLS + QCiAN) >= QCMIN ) then
           RAD_QI = ( QCiLS + QCiAN ) / RAD_CF
        else
           RAD_QI = 0.0
        end if
        ! Total In-cloud precipitation
        if (QRN_ALL >= QPMIN ) then
           RAD_QR = ( QRN_ALL ) / RAD_CF
        else
           RAD_QR = 0.0
        end if
        if (QSN_ALL >= QPMIN ) then
           RAD_QS = ( QSN_ALL ) / RAD_CF
        else
           RAD_QS = 0.0
        end if
        if (QGR_ALL >= QPMIN ) then
           RAD_QG = ( QGR_ALL ) / RAD_CF
        else
           RAD_QG = 0.0
        end if
      else
        RAD_CF = 0.0
        RAD_QL = 0.0
        RAD_QI = 0.0
        RAD_QR = 0.0
        RAD_QS = 0.0
        RAD_QG = 0.0
      end if
     ! cap the high end of condensates
      RAD_QL = MIN( RAD_QL, 0.01 )
      RAD_QI = MIN( RAD_QI, 0.01 )
      RAD_QR = MIN( RAD_QR, 0.01 )
      RAD_QS = MIN( RAD_QS, 0.01 )
      RAD_QG = MIN( RAD_QG, 0.01 )

     ! LIQUID RADII
      if (RAD_QL > 0.0) then
        !-BRAMS formulation
        RAD_RL = LDRADIUS4(PL,TE,RAD_QL,NL,NI,1,CNV_FRC)
        ! apply limits
        RAD_RL = MAX( MIN_RL, MIN(RAD_RL*FAC_RL, MAX_RL) )
      else
        RAD_RL = MAPL_UNDEF
      end if

    ! ICE RADII
      if (RAD_QI > 0.0) then
        !-BRAMS formulation
        RAD_RI = LDRADIUS4(PL,TE,RAD_QI,NL,NI,2,CNV_FRC)
        ! apply limits
        RAD_RI = MAX( MIN_RI, MIN(RAD_RI*FAC_RI, MAX_RI) )
      else
        RAD_RI = MAPL_UNDEF
      end if

   end subroutine RADCOUPLE

   subroutine  FIX_UP_CLOUDS( &
         QV, &
         TE, &
         QLC,&
         QIC,&
         CF, &
         QLA,&
         QIA,&
         AF ,&
         REMOVE_CLOUDS )

      real, intent(inout) :: TE,QV,QLC,CF,QLA,AF,QIC,QIA
      logical, optional, intent(IN) :: REMOVE_CLOUDS
      logical :: RM_CLDS

                                  RM_CLDS = .false.
      if (present(REMOVE_CLOUDS)) RM_CLDS = REMOVE_CLOUDS

      if (RM_CLDS) then

          ! Remove ALL cloud quants above the klid
          QV = QV + QLA + QIA + QLC + QIC
          TE = TE - (alhlbcp)*(QLA+QLC) - (alhsbcp)*(QIA+QIC)
          AF  = 0.
          QLA = 0.
          QIA = 0.
          CF  = 0.
          QLC = 0.
          QIC = 0.

      else

          ! Ensure individual cloud fractions do not exceed 1.0 due to advection noise
          CF = MIN(CF, 1.0)
          AF = MIN(AF, 1.0)

          ! Fix if Anvil cloud fraction too small
          if ( AF < QAMIN ) then
             QV  = QV + QLA + QIA
             TE  = TE - (alhlbcp)*QLA - (alhsbcp)*QIA
             AF  = 0.
             QLA = 0.
             QIA = 0.
          end if

          ! Fix if LS cloud fraction too small
          if ( CF < QAMIN ) then
             QV = QV + QLC + QIC
             TE = TE - (alhlbcp)*QLC - (alhsbcp)*QIC
             CF  = 0.
             QLC = 0.
             QIC = 0.
          end if

          ! LS LIQUID too small
          if ( QLC  < QCMIN ) then
             QV = QV + QLC
             TE = TE - (alhlbcp)*QLC
             QLC = 0.
          end if
          ! LS ICE too small
          if ( QIC  < QCMIN ) then
             QV = QV + QIC
             TE = TE - (alhsbcp)*QIC
             QIC = 0.
          end if

          ! Anvil LIQUID too small
          if ( QLA  < QCMIN ) then
             QV = QV + QLA
             TE = TE - (alhlbcp)*QLA
             QLA = 0.
          end if
          ! Anvil ICE too small
          if ( QIA  < QCMIN ) then
             QV = QV + QIA
             TE = TE - (alhsbcp)*QIA
             QIA = 0.
          end if

          ! Fix ALL cloud quants if Anvil cloud LIQUID+ICE too small
          if ( ( QLA + QIA ) < QCMIN ) then
             QV = QV + QLA + QIA
             TE = TE - (alhlbcp)*QLA - (alhsbcp)*QIA
             AF  = 0.
             QLA = 0.
             QIA = 0.
          end if
          ! Ditto if LS cloud LIQUID+ICE too small
          if ( ( QLC + QIC ) < QCMIN ) then
             QV = QV + QLC + QIC
             TE = TE - (alhlbcp)*QLC - (alhsbcp)*QIC
             CF  = 0.
             QLC = 0.
             QIC = 0.
          end if

      end if

   end subroutine FIX_UP_CLOUDS

   subroutine fix_up_clouds_2M( &
         QV, &
         TE, &
         QLC,&
         QIC,&
         CF, &
         QLA,&
         QIA,&
         AF, &
         NL, &
         NI, &
         QR, &
         QS, &
         QG, &
         NR, &
         NS, &
         NG, &
         MASS)

      real, intent(inout), dimension(:,:,:) :: TE,QV,QLC,CF,QLA,AF,QIC,QIA, QR, QS, QG
      real, intent(inout), dimension(:,:,:) :: NI, NL, NS, NR, NG
      real, dimension(:,:,:),   intent(in)     :: MASS
      integer :: IM, JM, LM
      integer :: STATUS

      real, parameter  :: qmin  = 1.0e-12
      real, parameter :: cfmin  = 1.0e-4
      real, parameter :: nmin  = 100.0




      ! Fix if Anvil cloud fraction too small
      where (AF < cfmin)
         QV  = QV + QLA + QIA
         TE  = TE - (MAPL_ALHL/MAPL_CP)*QLA - (MAPL_ALHS/MAPL_CP)*QIA
         AF  = 0.
         QLA = 0.
         QIA = 0.
      end where

      ! Fix if LS cloud fraction too small
      where ( CF < cfmin)
         QV = QV + QLC + QIC
         TE = TE - (MAPL_ALHL/MAPL_CP)*QLC - (MAPL_ALHS/MAPL_CP)*QIC
         CF  = 0.
         QLC = 0.
         QIC = 0.
      end where

      ! LS LIQUID too small
      where ( QLC  < qmin )
         QV = QV + QLC
         TE = TE - (MAPL_ALHL/MAPL_CP)*QLC
         QLC = 0.
      end where
      ! LS ICE too small
      where ( QIC  < qmin)
         QV = QV + QIC
         TE = TE - (MAPL_ALHS/MAPL_CP)*QIC
         QIC = 0.
      end where

      ! Anvil LIQUID too small
      where ( QLA  < qmin )
         QV = QV + QLA
         TE = TE - (MAPL_ALHL/MAPL_CP)*QLA
         QLA = 0.
      end where
      ! Anvil ICE too small
      where ( QIA  < qmin)
         QV = QV + QIA
         TE = TE - (MAPL_ALHS/MAPL_CP)*QIA
         QIA = 0.
      end where

      ! Fix ALL cloud quants if Anvil cloud LIQUID+ICE too small
      where ( ( QLA + QIA ) < qmin)
         QV = QV + QLA + QIA
         TE = TE - (MAPL_ALHL/MAPL_CP)*QLA - (MAPL_ALHS/MAPL_CP)*QIA
         AF  = 0.
         QLA = 0.
         QIA = 0.
      end where
      ! Ditto if LS cloud LIQUID+ICE too small
      where ( ( QLC + QIC ) < qmin )
         QV = QV + QLC + QIC
         TE = TE - (MAPL_ALHL/MAPL_CP)*QLC - (MAPL_ALHS/MAPL_CP)*QIC
         CF  = 0.
         QLC = 0.
         QIC = 0.
      end where

        IM = SIZE( QV, 1 )
    	JM = SIZE( QV, 2 )
    	LM = SIZE( QV, 3 )


      !make sure QI , NI stay within T limits
         call meltfrz_inst2M  ( IM, JM, LM,    &
              TE              , &
              QLC          , &
              QLA         , &
              QIC           , &
              QIA          , &
              NL         , &
              NI          )

      !make sure no negative number concentrations are passed
      !and that N goes to minimum defaults in the microphysics when mass is too small

      NL =  max(NL, 0.)
      NI =  max(NI, 0.)
      NR =  max(NR, 0.)
      NS =  max(NS, 0.)
      NG =  max(NG, 0.)

      where ((QLA+QLC) .le. qmin) NL = 0.0

      where ((QIA+QIC) .le. qmin) NI = 0.0

      where (QR .le. qmin) NR = 0.

      where (QS .le. qmin) NS = 0.

      where (QG .le. qmin) NG = 0.

      ! need to clean up small negative values. MG does can't handle them
          call FILLQ2ZERO( QV, MASS, RC=STATUS)
          call FILLQ2ZERO( QG, MASS, RC=STATUS)
          call FILLQ2ZERO( QR, MASS, RC=STATUS)
          call FILLQ2ZERO( QS, MASS, RC=STATUS)
          call FILLQ2ZERO( QLC, MASS, RC=STATUS)
          call FILLQ2ZERO( QLA, MASS, RC=STATUS)
          call FILLQ2ZERO( QIC, MASS, RC=STATUS)
          call FILLQ2ZERO( QIA, MASS, RC=STATUS)
          call FILLQ2ZERO( CF, MASS, RC=STATUS)
          call FILLQ2ZERO( AF, MASS, RC=STATUS)

   end subroutine fix_up_clouds_2M

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#ifdef _CUDA
   attributes(device) &
#endif
      subroutine pdffrac (flag,qtmean,sigmaqt1,sigmaqt2,qstar,clfrac)
      implicit none

      integer flag            ! flag to indicate shape of pdf
                              ! 1 for tophat, 2 for triangular, 3 for Gaussian
      real qtmean             ! Grid box value of q total
      real sigmaqt1           ! width of distribution (sigma)
      real sigmaqt2           ! width of distribution (sigma)
      real qstar              ! saturation q at grid box avg T
      real clfrac             ! cloud fraction (area under pdf from qs)

      real :: qtmode, qtmin, qtmax

      if(flag.eq.1) then
       if((qtmean+sigmaqt1).lt.qstar) then
        clfrac = 0.
       else
        if(sigmaqt1.gt.0.) then
        clfrac = min((qtmean + sigmaqt1 - qstar),2.*sigmaqt1)/(2.*sigmaqt1)
        else
        clfrac = 1.
        endif
       endif
      elseif(flag.eq.2) then
       qtmode =  qtmean + (sigmaqt1-sigmaqt2)/3.
       qtmin = max(qtmode-sigmaqt1,0.)
       qtmax = qtmode + sigmaqt2
       if(qtmax.le.qstar) then
        clfrac = 0.
       elseif ( (qtmode.le.qstar).and.(qstar.lt.qtmax) ) then
        clfrac = (qtmax-qstar)*(qtmax-qstar) / ( (qtmax-qtmin)*(qtmax-qtmode) )
       elseif ( (qtmin.le.qstar).and.(qstar.lt.qtmode) ) then
        clfrac = 1. - ( (qstar-qtmin)*(qstar-qtmin) / ( (qtmax-qtmin)*(qtmode-qtmin) ) )
       elseif ( qstar.le.qtmin ) then
        clfrac = 1.
       endif
      endif

      return
      end subroutine pdffrac

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

#ifdef _CUDA
   attributes(device) &
#endif

      subroutine pdfcondensate (flag,qtmean4,sigmaqt14,sigmaqt24,qstar4,condensate4)
      implicit none

      integer flag            ! flag to indicate shape of pdf
                              ! 1 for tophat, 2 for triangular
      real qtmean4            ! Grid box value of q total
      real sigmaqt14          ! width of distribution (to left)
      real sigmaqt24          ! width of distribution (to right)
      real qstar4             ! saturation q at grid box avg T
      real condensate4        ! condensate (area under (q*-qt)*pdf from qs)

      real *8 :: qtmode, qtmin, qtmax, constA, constB, cloudf
      real *8 :: term1, term2, term3
      real *8 :: qtmean, sigmaqt1, sigmaqt2, qstar, condensate

      qtmean = dble(qtmean4)
      sigmaqt1 = dble(sigmaqt14)
      sigmaqt2 = dble(sigmaqt24)
      qstar = dble(qstar4)

      if(flag.eq.1) then
       if(qtmean+sigmaqt1.lt.qstar) then
        condensate = 0.d0
       elseif(qstar.gt.qtmean-sigmaqt1)then
        if(sigmaqt1.gt.0.d0) then
         condensate = (min(qtmean + sigmaqt1 - qstar,2.d0*sigmaqt1)**2)/ (4.d0*sigmaqt1)
        else
         condensate = qtmean-qstar
        endif
       else
        condensate = qtmean-qstar
       endif
      elseif(flag.eq.2) then
       qtmode =  qtmean + (sigmaqt1-sigmaqt2)/3.d0
       qtmin = max(qtmode-sigmaqt1,0.d0)
       qtmax = qtmode + sigmaqt2
       if ( qtmax.le.qstar ) then
        condensate = 0.d0
       elseif ( (qtmode.le.qstar).and.(qstar.lt.qtmax) ) then
        constB = 2.d0 / ( (qtmax - qtmin)*(qtmax-qtmode) )
        cloudf = (qtmax-qstar)*(qtmax-qstar) / ( (qtmax-qtmin)*(qtmax-qtmode) )
        term1 = (qstar*qstar*qstar)/3.d0
        term2 = (qtmax*qstar*qstar)/2.d0
        term3 = (qtmax*qtmax*qtmax)/6.d0
        condensate = constB * (term1-term2+term3) - qstar*cloudf
       elseif ( (qtmin.le.qstar).and.(qstar.lt.qtmode) ) then
        constA = 2.d0 / ( (qtmax - qtmin)*(qtmode-qtmin) )
        cloudf = 1.d0 - ( (qstar-qtmin)*(qstar-qtmin) / ( (qtmax-qtmin)*(qtmode-qtmin) ) )
        term1 = (qstar*qstar*qstar)/3.d0
        term2 = (qtmin*qstar*qstar)/2.d0
        term3 = (qtmin*qtmin*qtmin)/6.d0
        condensate = qtmean - ( constA * (term1-term2+term3) ) - qstar*cloudf
       elseif ( qstar.le.qtmin ) then
        condensate = qtmean-qstar
       endif
      endif
      condensate4 = real(condensate)

      return
      end subroutine pdfcondensate

!------------------------------------------------------------------------!
!                   Subroutine partition_dblgss                          !
!------------------------------------------------------------------------!
! Compute SGS cloud fraction and SGS condensation                        !
! using assumed analytic DOUBLE-GAUSSIAN PDF for SGS vertical velocity,  !
! moisture, and  liquid/ice water static energy, based on the            !
! general approach of  Larson et al 2002, JAS, 59, 3519-3539,            !
! and Golaz et al 2002, JAS, 59, 3540-3551                               !
! References in the comments in this code are given to                   !
! the Appendix A of Pete Bogenschutz's dissertation.                     !
!------------------------------------------------------------------------!
 subroutine partition_dblgss( fQi,          &  ! IN
                              tabs,         &
                              qwv,          &
                              qc,           &  ! OUT
                              qsat,         &
!                              qi,           &
                              omega,        &  ! IN
                              zl,           &
                              pval,         &
                              total_water,  &
                              thl_first,    &
                              wthlsec,      &
                              wqwsec,       &
!                              wqtfac,       & ! inter-gaussian qt flux
!                              whlfac,       & ! inter-gaussian hl flux
                              thlsec,       &
                              qwsec,        &
                              qwthlsec,     &
                              w3var,        &
                              w_sec,        &
                              qt3,          &
                              hl3,          &
!                              mffrc,        &
                              PDF_A,        &  ! INOUT
#ifdef PDFDIAG
                              PDF_SIGW1,    &  ! OUT - diagnostic only
                              PDF_SIGW2,    &
                              PDF_W1,       &
                              PDF_W2,       &
                              PDF_SIGTH1,   &
                              PDF_SIGTH2,   &
                              PDF_TH1,      &
                              PDF_TH2,      &
                              PDF_SIGQT1,   &
                              PDF_SIGQT2,   &
                              PDF_QT1,      &
                              PDF_QT2,      &
                              PDF_RQTTH,    &
                              PDF_RWTH,     &
                              PDF_RWQT,     &
#endif
                              wthv_sec,     &  ! OUT - needed elsewhere
                              wqls,         &
                              cld_sgs)

 use MAPL_Constants, only: ggr    => MAPL_GRAV,   &
                              cp     => MAPL_CP,     &
                              rgas   => MAPL_RGAS,   &
                              rv     => MAPL_RVAP,   &
                              lcond  => MAPL_ALHL,   &
                              lfus   => MAPL_ALHS,   &
                              pi     => MAPL_PI,     &
                              MAPL_H2OMW, MAPL_AIRMW
 use MAPL_SatVaporMod,  only: MAPL_EQsat

   real, intent(in   )  :: fQi         ! ice fraction
!   real, intent(in   )  :: DT          ! timestep [s]
   real, intent(in   )  :: tabs        ! absolute temperature [K]
   real, intent(in   )  :: qwv         ! specific humidity [kg kg-1]
   real, intent(in   )  :: qsat
   real, intent(  out)  :: qc          ! liquid+ice condensate [kg kg-1]
   real, intent(in   )  :: omega       ! resolved pressure velocity
   real, intent(in   )  :: zl          ! layer heights [m]
   real, intent(in   )  :: pval        ! layer pressure [Pa]
   real, intent(in   )  :: total_water ! total water [kg kg-1]
   real, intent(in   )  :: thl_first   ! liquid water potential temperature [K]
   real, intent(in   )  :: wthlsec     ! thl flux [K m s-1]
   real, intent(in   )  :: wqwsec      ! total water flux [kg kg-1 m s-1]
!   real, intent(in   )  :: wqtfac      !
!   real, intent(in   )  :: whlfac      !
   real, intent(in   )  :: thlsec
   real, intent(in   )  :: qwsec
   real, intent(in   )  :: qwthlsec
   real, intent(in   )  :: w3var       ! 3rd moment vertical velocity [m3 s-3]
   real, intent(in   )  :: qt3         ! 3rd moment qt from mass flux
   real, intent(in   )  :: hl3         ! 3rd moment hl from mass flux
   real, intent(in   )  :: w_sec       ! 2nd moment vertical velocity [m2 s-2]
!   real, intent(in   )  :: mffrc       ! total EDMF updraft fraction
!   real, intent(inout)  :: qi         ! ice condensate [kg kg-1]
   real, intent(  out)  :: cld_sgs     ! cloud fraction
   real, intent(in   )  ::    PDF_A           ! fractional area of 1st gaussian
#ifdef PDFDIAG
   real, intent(  out)  ::    PDF_SIGW1,    & ! std dev w of 1st gaussian [m s-1]
                              PDF_SIGW2,    & ! std dev w of 2nd gaussian
                              PDF_W1,       & ! mean vertical velocity of 1st gaussian [m s-1]
                              PDF_W2,       & ! mean vertical velocity of 2nd gaussian [m s-1]
                              PDF_SIGTH1,   & ! std dev pot temp of 1st gaussian [K]
                              PDF_SIGTH2,   & ! std dev pot temp of 2nd gaussian [K]
                              PDF_TH1,      & ! mean pot temp of 1st gaussian [K]
                              PDF_TH2,      & ! mean pot temp of 2nd gaussian [K]
                              PDF_SIGQT1,   & ! std dev total water of 1st gaussian [kg kg-1]
                              PDF_SIGQT2,   & ! std dev total water of 2nd gaussian [kg kg-1]
                              PDF_QT1,      & ! mean total water of 1st gaussian [kg kg-1]
                              PDF_QT2,      & ! mean total water of 2nd gaussian [kg kg-1]
                              PDF_RQTTH,    & ! QT-TH correlation coeff
                              PDF_RWTH,     & ! W-TH correlation
                              PDF_RWQT        ! W-QT correlation
#endif
   real, intent(  out)  :: wthv_sec
   real, intent(  out)  :: wqls


! Local variables

   integer i,j,k,ku,kd
   real wrk, wrk1, wrk2, wrk3, wrk4, bastoeps
   real gamaz, thv, rwqt, rwthl, wql1, wql2
   real pkap, diag_qn, diag_frac, diag_ql, diag_qi,w_first,                     &
        sqrtw2, sqrtthl, sqrtqt, w1_1, w1_2, w2_1, w2_2, thl1_1, thl1_2,        &
        thl2_1, thl2_2, qw1_1, qw1_2, qw2_1, qw2_2, aterm, onema, sm,           &
        km1, skew_w, skew_qw, skew_thl, cond_w, sqrtw2t,                                 &
        sqrtthl2_1, sqrtthl2_2, sqrtqw2_1, sqrtqw2_2, corrtest1, corrtest2,     &
        tsign, testvar, r_qwthl_1, Tl1_1, Tl1_2, esval1_1, esval1_2, esval2_1,  &
        esval2_2, om1, om2, lstarn1, lstarn2, qs1, qs2, beta1, beta2, cqt1,     &
        cqt2, s1, s2, cthl1, cthl2, std_s1, std_s2, qn1, qn2, C1, C2, ql1, ql2, &
        qi1, qi2, wqis, wqtntrgs, whlntrgs


! Set constants and parameters
   real, parameter :: sqrt2 = sqrt(2.0)
   real, parameter :: sqrtpii = 1.0/sqrt(pi+pi)
   real, parameter :: tbgmin = 233.16
   real, parameter :: tbgmax = MAPL_TICE
   real, parameter :: a_bg   = 1.0/(tbgmax-tbgmin)
   real, parameter :: thl_tol = 1.e-2
   real, parameter :: w_thresh = 0.001
   real, parameter :: rt_tol = 1.e-4
   real, parameter :: w_tol_sqd = 4.0e-04   ! Min vlaue of second moment of w
   real, parameter :: onebrvcp = 1.0/(rv*cp)
   real, parameter :: skew_facw = 1.2
   real, parameter :: skew_fact = 0.5
   real, parameter :: lsub = lcond+lfus
   real, parameter :: fac_cond = lcond/cp
   real, parameter :: fac_sub = lsub/cp
   real, parameter :: fac_fus = lfus/cp
   real, parameter :: gocp = ggr/cp
   real, parameter :: rog = rgas / ggr
   real, parameter :: kapa = rgas / cp
   real, parameter :: epsv=MAPL_H2OMW/MAPL_AIRMW

   real, parameter :: use_aterm_memory = 1.
   real, parameter :: tauskew = 2400.

! define conserved variables
   gamaz = gocp * zl
   thv   = tabs * (1.0+epsv*qwv)
   thv   = thv*(100000.0/pval) ** kapa

   w_first = - rog * omega * thv / pval

! Initialize cloud variables to zero
!   diag_qn   = 0.0
!   diag_frac = 0.0
!   diag_ql   = 0.0
!   diag_qi   = 0.0

   pkap = (pval/100000.0) ** kapa


! Compute square roots of some variables so we don't have to do it again
          if (w_sec > w_thresh*w_thresh) then
            sqrtw2   = sqrt(w_sec)
            Skew_w   = w3var / (sqrtw2*sqrtw2*sqrtw2)
          else
            sqrtw2   = w_thresh
            Skew_w   = 0.
          endif
          if (thlsec > 1e-6) then
            sqrtthl  = sqrt(thlsec)
            skew_thl = hl3 / sqrtthl**3
          else
            sqrtthl  = 1e-3
            skew_thl = 0.
          endif
          if (qwsec > 1e-8*total_water*total_water) then
            sqrtqt   = sqrt(qwsec)
            skew_qw =  qt3/sqrtqt**3
          else
            sqrtqt   = 1e-4*total_water
            skew_qw  = 0.
          endif

!          qsat = GEOS_QSAT( tabs, pval )
!          if (skew_qw.lt.1e-3 .and. total_water+3.*sqrtqt.lt.qsat) then
          if (qt3.lt.1e-12 .and. total_water+4.*sqrtqt.lt.(1.-0.14*sqrtthl)*qsat) then
              wqls = 0.
              wqis = 0.
              cld_sgs = 0.
              qc = 0.
          else

          ! Find parameters of the double Gaussian PDF of vertical velocity

!          aterm = pdf_a

!         if (use_aterm_memory/=0) then   ! use memory in aterm and qt skewness
!          aterm = pdf_a

!           pdf_a = min(0.5,max(0.,(pdf_a+mffrc)/(1.+DT/tauskew)))
!          if (mffrc>=1e-3) then                ! if active updraft this timestep
!            if (pdf_a>1e-3) then                ! if distribution is skewed (recent updrafts)
!              pdf_a = (pdf_a+mffrc)/(1.+DT/tauskew) !max(mffrc,aterm*max(1.-DT/tauskew,0.0))
!            else                               ! if distribution unskewed
!              pdf_a = mffrc
!            end if
!          else                                 ! if no active updraft
!            if (pdf_a.gt.1e-3) then            ! but there is residual skewness
!              pdf_a = pdf_a*max(1.-DT/tauskew,0.0)
!            else
!              pdf_a = 0.0
!            end if
!          end if
!         else  ! don't use memory in aterm and qt skewness
!           pdf_a = max(0.,min(0.5,mffrc))
!         end if

         if (pdf_a>1e-3 .and. pdf_a<0.5) then
           aterm = pdf_a
         else
           aterm = 0.5
         end if
         onema = 1.0 - aterm


! If variance of w is too small or no skewness then
!          IF (w_sec <= w_tol_sqd .or. mffrc.lt.0.01) THEN ! If variance of w is too small then
          IF (w_sec <= w_tol_sqd) THEN ! If variance of w is too small then
            Skew_w = 0.
            w1_1   = 0.
            w1_2   = 0.
            w2_1   = w_sec
            w2_2   = w_sec
!            aterm  = 0.5
!            onema  = 0.5
          ELSE

! Proportionality coefficients between widths of each vertical velocity
! gaussian and the sqrt of the second moment of w
 !           w2_1 = 0.4
 !           w2_2 = 0.4

! analytic double gaussian 2, variable sigma_w

            wrk2 = 0.667*abs(Skew_w)**0.333    ! m below A.24
! not used     wrk = (1+wrk2*wrk2)**3/((3.+wrk2*wrk2)*wrk2)**2  ! M in A.24

            w2_1 = (onema/(aterm*(1.+wrk2**2)))**0.5
            w2_2 = (aterm/(onema*(1.+wrk2**2)))**0.5

            w1_1 = wrk2*w2_1             ! w1_tilde in A.23
            w1_2 = -wrk2*w2_2

! Compute realtive weight of the first PDF "plume"
! See Eq A4 in Pete's dissertaion -  Ensure 0.01 < a < 0.99

!            wrk = 1.0 - w2_1    ! 1-sigw2tilde = 1-0.4
!            aterm = max(0.01,min(0.5*(1.-Skew_w*sqrt(1./(4.*wrk*wrk*wrk+Skew_w*Skew_w))),0.99))

!            sqrtw2t = sqrt(wrk)

! Eq. A.5-A.6
!            wrk  =   sqrt(onema/aterm)
!            w1_1 =   sqrtw2t * wrk  ! w1tilde (A.5)
!            w1_2 = - sqrtw2t / wrk  ! w2tilde (A.6)

!            w2_1 = w2_1 * w_sec  ! sigma_w1 **2
!            w2_2 = w2_2 * w_sec  ! sigma_w2 **2

          ENDIF


!  Find parameters of the PDF of liquid/ice static energy

          ! inter-gaussian flux limited to 2x total flux
!          whlntrgs = max(min(whlfac,2.*abs(wthlsec)),-2.*abs(wthlsec))

          IF (thlsec <= thl_tol*thl_tol .or. abs(w1_2-w1_1) <= w_thresh) THEN
            thl1_1     = thl_first
            thl1_2     = thl_first
            thl2_1     = thlsec
            thl2_2     = thlsec
            sqrtthl2_1 = sqrt(thlsec)
            sqrtthl2_2 = sqrtthl2_1

          ELSE

!            corrtest1 = max(-1.0,min(1.0,whlntrgs/(sqrtw2*sqrtthl)))
            corrtest1 = max(-1.0,min(1.0,wthlsec/(sqrtw2*sqrtthl)))

            thl1_1 = -corrtest1 / w1_2       ! A.7
            thl1_2 = -corrtest1 / w1_1       ! A.8

!            thl1_1 = -whlntrgs / (w1_2*sqrtthl)   !   normalized
!            thl1_2 = -whlntrgs / (w1_1*sqrtthl)

            wrk1   = thl1_1 * thl1_1
            wrk2   = thl1_2 * thl1_2
            wrk3   = 1.0 - aterm*wrk1 - onema*wrk2
            wrk4   = skew_thl - aterm*wrk1*thl1_1 - onema*wrk2*thl1_2
            wrk    = 3. * (thl1_2-thl1_1)
            if (wrk /= 0.0) then
              thl2_1 = thlsec * min(100.,max(0.,( 3.*thl1_2*wrk3-wrk4)/(aterm*wrk))) ! A.9
              thl2_2 = thlsec * min(100.,max(0.,(-3.*thl1_1*wrk3+wrk4)/(onema*wrk))) ! A.10
            else
!              thl2_1 = 0.0
!              thl2_2 = 0.0
              thl2_1 = thlsec
              thl2_2 = thlsec
            endif

            thl1_1 = thl1_1*sqrtthl + thl_first    ! convert to physical units
            thl1_2 = thl1_2*sqrtthl + thl_first

            sqrtthl2_1 = sqrt(thl2_1)
            sqrtthl2_2 = sqrt(thl2_2)

          ENDIF

          ! implied correlation coefficient
#ifdef PDFDIAG
          PDF_RWTH = max(-1.,min(1.,( wthlsec/sqrtw2-aterm*(thl1_1-thl_first)*(w1_1-w_first) &
                     -onema*(thl1_2-thl_first)*(w1_2-w_first) )               &
                     / (aterm*sqrt(thl2_1*w2_1)+onema*sqrt(thl2_2*w2_2)) ))
#endif

!  FIND PARAMETERS FOR TOTAL WATER MIXING RATIO

          ! inter-gaussian flux, limited to 2x total flux
!          wqtntrgs = max(min(wqtfac,2.*abs(wqwsec)),-2.*abs(wqwsec))

          IF (qwsec <= rt_tol*rt_tol .or. abs(w1_2-w1_1) <= w_thresh) THEN ! if no active updrafts

            if (aterm .lt. 1e-3 .or. aterm.gt.0.499 .or. abs(Skew_qw).lt.1e-8) then ! if no residual skewness
              qw1_1     = total_water
              qw1_2     = total_water
              qw2_1     = qwsec
              qw2_2     = qwsec
              sqrtqw2_1 = sqrt(qw2_1)
              sqrtqw2_2 = sqrt(qw2_2)

            else
!              qw1_1     = total_water
!              qw1_2     = total_water
!              qw2_1     = qwsec
!              qw2_2     = qwsec
!              wrk1 = max(min(10.,skew_qw*sqrtqt**3)   ! third moment qt
              wrk1 = qt3
              qw1_1 = total_water + (wrk1/(2.*aterm-aterm**3/onema**2))**(1./3.)
              qw1_2 = (total_water -aterm*qw1_1)/onema

              qw2_1 = qwsec - min(0.5*qwsec,max(0.,(aterm/onema)*(qw1_1-total_water)**2))
              qw2_2 = qw2_1
              sqrtqw2_1 = sqrt(qw2_1)
              sqrtqw2_2 = sqrt(qw2_2)
            end if

          ELSE  ! active updrafts

!            corrtest2 = max(-1.0,min(1.0,wqtntrgs/(sqrtw2*sqrtqt)))
            corrtest2 = max(-1.0,min(1.0,0.5*wqwsec/(sqrtw2*sqrtqt)))

            qw1_1 = - corrtest2 / w1_2            ! A.7
            qw1_2 = - corrtest2 / w1_1            ! A.8

            tsign = abs(qw1_2-qw1_1)

            wrk1  = qw1_1 * qw1_1
            wrk2  = qw1_2 * qw1_2
            wrk3  = 1.      - aterm*wrk1       - onema*wrk2
            wrk4  = Skew_qw - aterm*wrk1*qw1_1 - onema*wrk2*qw1_2
            wrk   = 3. * (qw1_2-qw1_1)

            if (wrk /= 0.0) then
              qw2_1 = qwsec * min(100.,max(0.,( 3.*qw1_2*wrk3-wrk4)/(aterm*wrk))) ! A.10
              qw2_2 = qwsec * min(100.,max(0.,(-3.*qw1_1*wrk3+wrk4)/(onema*wrk))) ! A.11
            else
!              qw2_1 = 0.0
!              qw2_2 = 0.0
              qw2_1 = qwsec
              qw2_2 = qwsec
            endif

            qw1_1 = qw1_1*sqrtqt + total_water
            qw1_2 = qw1_2*sqrtqt + total_water

            sqrtqw2_1 = sqrt(qw2_1)
            sqrtqw2_2 = sqrt(qw2_2)

          ENDIF   ! if qwsec small

          ! implied correlation coefficient
#ifdef PDFDIAG
          PDF_RWQT = max(-1.,min(1.,( wqwsec/sqrtw2-aterm*(qw1_1-total_water)*(w1_1-w_first) &
                     -onema*(qw1_2-total_water)*(w1_2-w_first) )              &
                     / (aterm*sqrt(qw2_1*w2_1)+onema*sqrt(qw2_2*w2_2)) ))
#endif

!  CONVERT FROM TILDA VARIABLES TO "REAL" VARIABLES

          w1_1 = w1_1*sqrtw2 + w_first    ! using A.5 and A.6
          w1_2 = w1_2*sqrtw2 + w_first    ! note: this is already done for w2_x


!=== Assign PDF diagnostics ===!

!          pdf_a = aterm

#ifdef PDFDIAG
          pdf_th1 = thl1_1
          pdf_th2 = thl1_2
          pdf_sigth1 = sqrtthl2_1
          pdf_sigth2 = sqrtthl2_2

          pdf_qt1 = qw1_1
          pdf_qt2 = qw1_2
          pdf_sigqt1 = sqrtqw2_1
          pdf_sigqt2 = sqrtqw2_2

          pdf_w1 = w1_1
          pdf_w2 = w1_2
          if (w2_1.ne.0.) then
            pdf_sigw1 = w2_1*sqrtw2
            pdf_sigw2 = w2_2*sqrtw2
          else
            pdf_sigw1 = 0.0
            pdf_sigw2 = 0.0
          end if
#endif

!==============================!


!  FIND WITHIN-PLUME CORRELATIONS

          testvar = aterm*sqrtqw2_1*sqrtthl2_1 + onema*sqrtqw2_2*sqrtthl2_2

          IF (testvar == 0) THEN
            r_qwthl_1 = 0.
          ELSE
            r_qwthl_1 = max(-1.0,min(1.0,(qwthlsec-aterm*(qw1_1-total_water)*(thl1_1-thl_first)-onema*(qw1_2-total_water)*(thl1_2-thl_first))/testvar)) ! A.12
          ENDIF

#ifdef PDFDIAG
          pdf_rqtth = r_qwthl_1
#endif


!  BEGIN TO COMPUTE CLOUD PROPERTY STATISTICS
! This section follows Bogenschutz thesis Appendix A, based on
! Sommeria and Deardorff (1977) and Lewellen and Yoh (1993).

          Tl1_1 = thl1_1 - gamaz
          Tl1_2 = thl1_2 - gamaz

! Now compute qs

! I assume that temperature difference is small between plumes, and
! om1=om2=ice_fraction() from hystpdf
          esval1_1 = 0.
          esval1_2 = 0.
          esval2_1 = 0.
          esval2_2 = 0.
          om1      = 1.
          om2      = 1.

! Partition based on temperature for the first plume

!          IF (Tl1_1 >= tbgmax) THEN
!            esval1_1 = MAPL_EQsat(Tl1_1)
!            lstarn1  = lcond
!          ELSE IF (Tl1_1 < tbgmin) THEN
!            esval1_1 = MAPL_EQsat(Tl1_1,OverIce=.TRUE.)
!            lstarn1  = lsub
!          ELSE
            esval1_1 = MAPL_EQsat(Tl1_1)
            esval2_1 = MAPL_EQsat(Tl1_1,OverIce=.TRUE.)
            om1      = max(0.,min(1.,1.-fQi)) !max(0.,min(1.,a_bg*(Tl1_1-tbgmin)))  ! may be inconsistent with hystpdf ice fraction
            lstarn1  = lcond + (1.-om1)*lfus
!          ENDIF

          ! this is qs evaluated at Tl
          qs1   =     om1  * (0.622*esval1_1/max(esval1_1,pval-0.378*esval1_1))      &
                + (1.-om1) * (0.622*esval2_1/max(esval2_1,pval-0.378*esval2_1))

          beta1 = (lstarn1*lstarn1*onebrvcp) / (Tl1_1*Tl1_1)

! Are the two plumes equal?  If so then set qs and beta
! in each column to each other to save computation
          IF (Tl1_1 == Tl1_2) THEN
            qs2   = qs1
            beta2 = beta1
          ELSE

              esval1_2 = MAPL_EQsat(Tl1_2)
              esval2_2 = MAPL_EQsat(Tl1_2,OverIce=.TRUE.)
              om2      = max(0.,min(1.,1.-fQi)) !max(0.,min(1.,a_bg*(Tl1_2-tbgmin)))
              lstarn2  = lcond + (1.-om2)*lfus

            qs2   =     om2  * (0.622*esval1_2/max(esval1_2,pval-0.378*esval1_2))    &
                  + (1.-om2) * (0.622*esval2_2/max(esval2_2,pval-0.378*esval2_2))
!            qs2 = GEOS_QSAT( Tl1_2, pval*0.01 )

            beta2 = (lstarn2*lstarn2*onebrvcp) / (Tl1_2*Tl1_2)              ! A.18

          ENDIF


!  Now compute cloud stuff -  compute s term

          cqt1  = 1.0 / (1.0+beta1*qs1)                                     ! A.19
          wrk   = (1.0+beta1*qw1_1) * cqt1

          s1    = qw1_1 - qs1* wrk                                          ! A.17
          cthl1 = cqt1*wrk*(cp/lcond)*beta1*qs1*pkap                        ! A.20

          wrk1   = cthl1 * cthl1
          wrk2   = cqt1  * cqt1
          std_s1 = sqrt(max(0.,wrk1*thl2_1+wrk2*qw2_1-2.*cthl1*sqrtthl2_1*cqt1*sqrtqw2_1*r_qwthl_1))

          qn1 = 0.
          C1  = 0.

          IF (std_s1 /= 0) THEN
            wrk = s1 / (std_s1*sqrt2)
            C1 = 0.5*(1.+erf(wrk))                                         ! A.15
            IF (C1 /= 0) qn1 = s1*C1 + (std_s1*sqrtpii)*exp(-wrk*wrk)      ! A.16
          ELSEIF (s1 > 0) THEN
            C1  = 1.0
            qn1 = s1
          ENDIF

! now compute non-precipitating cloud condensate

! If two plumes exactly equal, then just set many of these
! variables to themselves to save on computation.
          IF (qw1_1 == qw1_2 .and. thl2_1 == thl2_2 .and. qs1 == qs2) THEN
            s2     = s1
            cthl2  = cthl1
            cqt2   = cqt1
            std_s2 = std_s1
            C2     = C1
            qn2    = qn1
          ELSE

            cqt2   = 1.0 / (1.0+beta2*qs2)
            wrk    = (1.0+beta2*qw1_2) * cqt2
            s2     = qw1_2 - qs2*wrk
            cthl2  = wrk*cqt2*(cp/lcond)*beta2*qs2*pkap
            wrk1   = cthl2 * cthl2
            wrk2   = cqt2  * cqt2
            std_s2 = sqrt(max(0.,wrk1*thl2_2+wrk2*qw2_2-2.*cthl2*sqrtthl2_2*cqt2*sqrtqw2_2*r_qwthl_1))

            qn2 = 0.
            C2  = 0.

            IF (std_s2 /= 0) THEN
              wrk = s2 / (std_s2*sqrt2)
              C2  = 0.5*(1.+erf(wrk))
              IF (C2 /= 0) qn2 = s2*C2 + (std_s2*sqrtpii)*exp(-wrk*wrk)
            ELSEIF (s2 > 0) THEN
              C2  = 1.0
              qn2 = s2
            ENDIF

          ENDIF


! finally, compute the SGS cloud fraction
          cld_sgs = aterm*C1 + onema*C2

!          om1 = max(0.,min(1.,(Tl1_1-tbgmin)*a_bg))
!          om2 = max(0.,min(1.,(Tl1_2-tbgmin)*a_bg))

          qn1 = min(qn1,qw1_1)
          qn2 = min(qn2,qw1_2)

          ql1 = qn1*om1
          ql2 = qn2*om2

          qi1 = qn1 - ql1
          qi2 = qn2 - ql2

          qc = min(max(0.0, aterm*qn1 + onema*qn2), total_water)


! Update temperature variable based on diagnosed cloud properties
!          om1         = 1.-fQi !max(0.,min(1.,(tabs-tbgmin)*a_bg))
!          lstarn1     = lcond + (1.-om1)*lfus
!          tabs = thl_first - gamaz + fac_cond*(diag_ql) &
!                            + fac_sub *(diag_qi) !&
                    !  + tkesbdiss(i,j,k) * (dtn/cp)      ! tke dissipative heating
! Update moisture fields

         if (sqrtqt>1e-4*total_water .AND. sqrtw2>w_thresh) then
            rwqt = 0.5*wqwsec/(sqrtqt*sqrtw2)
!            rwqt = max(-1.,min(1.,pdf_rwqt))
         else
            rwqt = 0.0
         end if
         if (sqrtthl>1e-3 .AND. sqrtw2>w_thresh) then
            rwthl = wthlsec/(sqrtthl*sqrtw2)
!            rwthl = max(-1.,min(1.,pdf_rwth))
         else
            rwthl = 0.0
         end if

         wql1 = C1*(cqt1*sqrt(w2_1)*sqrt(qw2_1)*rwqt-cthl1*sqrt(w2_1)*sqrt(thl2_1)*rwthl)
         wql2 = C2*(cqt2*sqrt(w2_2)*sqrt(qw2_2)*rwqt-cthl2*sqrt(w2_2)*sqrt(thl2_2)*rwthl)

! Compute the liquid water flux
          wqls = aterm * ((w1_1-w_first)*ql1+wql1) + onema * ((w1_2-w_first)*ql2+wql2)
          wqis = aterm * ((w1_1-w_first)*qi1) + onema * ((w1_2-w_first)*qi2)

          end if  ! small RH conditional

! diagnostic buoyancy flux.  Includes effects from liquid water, ice
! condensate, liquid & ice precipitation
          wrk = epsv * thv

          bastoeps = (rv/rgas) * thv   ! thetav / epsilon

          wthv_sec = wthlsec + wrk*wqwsec                                     &
                   + (fac_cond-bastoeps)*wqls                                 &
                   + (fac_sub-bastoeps) *wqis
!                   + ((lstarn1/cp)-thv(i,j,k))*0.5*(wqp_sec(i,j,kd)+wqp_sec(i,j,ku))

  end subroutine partition_dblgss

  subroutine precalc_dblgss(a, wqt, wth, tbar, t2bar, t3bar, qt2bar, qt3bar, &
                            w2bar, w3bar, beta, rwqt, rwth, rtqt, t1, t2, &
                            sigt1, sigt2, qt1, qt2, sigqt1, sigqt2, w1, w2, &
                            sigw1, sigw2)
    ! Input arguments
    real(4), intent(in) :: a, wqt, wth, tbar, t2bar, t3bar, qt2bar, qt3bar, w2bar, w3bar

    ! Output arguments
    real(4), intent(out) :: beta, rwqt, rwth, rtqt, t1, t2, sigt1, sigt2
    real(4), intent(out) :: qt1, qt2, sigqt1, sigqt2, w1, w2, sigw1, sigw2

    ! Local variables
    real(4) :: tmp, fac, qt3bar_local
    logical :: a_ok

    ! Calculate beta
    beta = (MAPL_RGAS/MAPL_RVAP) * (MAPL_ALHL/(MAPL_RGAS*tbar)) * (MAPL_ALHL/(MAPL_CP*tbar))

    ! LUGH (N31) excludes only a == 0.5, G30 requires a < 0.5
    if (KROK_PL .or. LUGH_PL) then
      a_ok = a /= 0.5
    else
      a_ok = a < 0.5
    end if

    ! If some skewness is present
    if (a > 0.001 .and. a_ok .and. &
        (qt3bar > 0.0 .or. t3bar > 0.0 .or. w3bar > 0.0)) then

      ! Empirical adjustment to ensure realizability
      qt3bar_local = min(qt3bar, (sqrt(qt2bar) * (0.6 + 1.5 * exp(-10.0 * a)))**3)

      tmp = 1.0 - (1.0 - a) - a**3 / (1.0 - a)**2

      if (tmp /= 0.0) then
        t2 = sign(1.0, t3bar) * abs(t3bar / tmp)**(1.0/3.0)
        w2 = sign(1.0, w3bar) * abs(w3bar / tmp)**(1.0/3.0)
        qt2 = abs(qt3bar_local / tmp)**(1.0/3.0)
      else
        t2 = sign(1.0, t3bar) * abs(t3bar)**(1.0/3.0)
        w2 = sign(1.0, w3bar) * abs(w3bar)**(1.0/3.0)
        qt2 = abs(qt3bar_local)**(1.0/3.0)
      end if

      t1 = a * t2 / (a - 1.0)
      w1 = a * w2 / (a - 1.0)

      fac = sqrt(a / (1.0 - a))
      tmp = max(0.0, t2bar - (1.0 - a) * t1**2 - a * t2**2)
      sigt1 = sqrt(tmp / (1.0 - a + a * fac))
      sigt2 = fac * sigt1
      tmp = max(0.0, w2bar - (1.0 - a) * w1**2 - a * w2**2)
      sigw1 = sqrt(tmp / (1.0 - a + a * fac))
      sigw2 = fac * sigw1

    else

      t1 = 0.0
      t2 = 0.0
      sigt1 = sqrt(t2bar)
      sigt2 = sigt1
      w1 = 0.0
      w2 = 0.0
      sigw1 = sqrt(w2bar)
      sigw2 = sigw1

    end if

    if (a > 0.001 .and. qt3bar > 0.0 .and. a_ok) then

      qt1 = a * qt2 / (a - 1.0)

      fac = sqrt(a / (1.0 - a))
      tmp = max(0.0, qt2bar - (1.0 - a) * qt1**2 - a * qt2**2)
      sigqt1 = sqrt(tmp / (1.0 - a + a * fac))
      sigqt2 = fac * sigqt1

    else

      qt1 = 0.0
      qt2 = 0.0
      sigqt1 = sqrt(qt2bar)
      sigqt2 = sigqt1

    end if

    ! Set correlation coefficients
    rwqt = 0.
    rwth = 0.
    rtqt = -0.2

  end subroutine precalc_dblgss

  subroutine partition_dblgss2(exner, a, beta, rwqt, rwth, rtqt, t1pert, t2pert, &
                              sigt1, sigt2, qtbar, qt1, qt2, sigqt1, sigqt2,    &
                              w1, w2, sigw1, sigw2, qsat, dqsat, qc, cld, wqc)
    ! Input arguments
    real(4), intent(in) :: exner, a, beta, rwqt, rwth, rtqt, t1pert, t2pert
    real(4), intent(in) :: sigt1, sigt2, qtbar, qt1, qt2, sigqt1, sigqt2
    real(4), intent(in) :: w1, w2, sigw1, sigw2, qsat, dqsat

    ! Output arguments
    real(4), intent(out) :: qc, cld, wqc

    ! Local variables
    real(4) :: qsat1, qsat2, cq, ct, s1, s2, sigs1, sigs2
    real(4) :: cld1, cld2, qc1, qc2

    real(4), parameter :: sqrt2 = 1.4142135
    real(4), parameter :: sqrt2pi = 2.5066282

    ! Calculate saturation mixing ratio for plume 1
    qsat1 = qsat + dqsat * t1pert

    if (PDF_CQ_QSAT) then
      cq = 1.0 / (1.0 + beta * qsat)
    else
      cq = 1.0 / (1.0 + beta * qsat1)
    end if
    ct = (1.0 + beta * qtbar) * exner * &
         (MAPL_CP/MAPL_ALHL) * beta * qsat * cq**2

    s1 = qtbar + qt1 - qsat1 * (1.0 + beta * (qtbar + qt1)) * cq

    sigs1 = max(1e-6*qtbar,sqrt(ct**2 * sigt1**2 + cq**2 * sigqt1**2 - &
                 2.0 * ct * cq * sigt1 * sigqt1 * rtqt))

    cld1 = 0.5 * (1.0 + erf(s1 / (sqrt2 * sigs1)))

    qc1 = max(0.0, s1 * cld1 + (sigs1 / sqrt2pi) * exp(-0.5 * (s1/sigs1)**2))

    if (a > 0.001) then ! If skewed (not single gaussian)
      qsat2 = qsat + dqsat * t2pert
      s2 = qtbar + qt2 - qsat2 * (1.0 + beta * (qtbar + qt2)) / &
           (1.0 + beta * qsat2)
      sigs2 = max(1e-6*qtbar,sqrt(ct**2 * sigt2**2 + cq**2 * sigqt2**2 - &
                   2.0 * ct * cq * sigt2 * sigqt2 * rtqt))
      cld2 = 0.5 * (1.0 + erf(s2 / (sqrt2 * sigs2)))
      qc2 = max(0.0, s2 * cld2 + (sigs2 / sqrt2pi) * exp(-0.5 * (s2/sigs2)**2))
    else
      cld2 = cld1
      qc2 = qc1
    end if

    qc = qc1 * (1.0 - a) + qc2 * a

    if (PDF_WQC_FULL) then
      wqc = (1.0 - a) * (w1 * qc1 + cld1 * (cq * sigw1 * sigqt1 * rwqt - &
                                           ct * sigw1 * sigt1 * rwth)) + &
                    a * (w2 * qc2 + cld2 * (cq * sigw2 * sigqt2 * rwqt - &
                                           ct * sigw2 * sigt2 * rwth))
    else
      wqc = (1.0 - a) * w1 * qc1 + a * w2 * qc2
    end if

    cld = (1.0 - a) * cld1 + a * cld2

  end subroutine partition_dblgss2


  subroutine hystpdf( &
         DT, ALPHA, PDFSHAPE, CNVFRC, SRF_TYPE, PL, ZL, QV, QLLS, QLCN, &
         QILS, QICN, TE, CLLS, CLCN, NL, NI, WHL, WQT, HL2, QT2, HLQT, W3, &
         W2bar, QT3, HL3, PDF_A, PDFITERS, &
#ifdef PDFDIAG
         PDF_SIGW1, PDF_SIGW2, PDF_W1, PDF_W2, PDF_SIGHL1, PDF_SIGHL2, &
         PDF_HL1, PDF_HL2, PDF_SIGQT1, PDF_SIGQT2, PDF_QT1, PDF_QT2, &
         PDF_RHLQT, PDF_RWHL, PDF_RWQT, &
#endif
         WTHV2, WQC, needs_preexisting, USE_BERGERON, SC_ICE, ITER_METHOD )

      ! --- Arguments ---
      real,    intent(in)    :: DT, ALPHA, PL, ZL, NL, NI, CNVFRC, SRF_TYPE
      integer, intent(in)    :: PDFSHAPE
      real,    intent(in)    :: WHL, WQT, HL2, QT2, HLQT, W3, W2bar, QT3, HL3
      real,    intent(inout) :: TE, QV, QLLS, QILS, CLLS, QLCN, QICN, CLCN, PDF_A
      logical, intent(in)    :: needs_preexisting, USE_BERGERON
      real,    optional, intent(in) :: SC_ICE
      integer, optional, intent(in) :: ITER_METHOD
      real,    intent(out)   :: WTHV2, WQC, PDFITERS
#ifdef PDFDIAG
      real,    intent(out)   :: PDF_SIGW1, PDF_SIGW2, PDF_W1, PDF_W2, &
                                PDF_SIGHL1, PDF_SIGHL2, PDF_HL1, PDF_HL2, &
                                PDF_SIGQT1, PDF_SIGQT2, PDF_QT1, PDF_QT2, &
                                PDF_RHLQT, PDF_RWHL, PDF_RWQT
#endif

      ! --- Internal Variables ---
      ! "env" suffix denotes variables representing the environment 
      ! (the portion of the grid box NOT occupied by parameterized cloud)
      real :: inv_env_frac, cf_env, qc_env, qv_env, t_env, qs_env
      real :: qc_old, qv_old, t_old, cf_old
      real :: qc_ice_env, qt_env, hl_env, dqs, qsx, qsnx, scice, fQi
      real :: dq_ice, dq_liq, dq_call, qc_excess, n_fac, nl_v, ni_v
      real :: alhxbcp, sigmaqt1, sigmaqt2
      real :: exner, thv, bastoeps, beta, rwqt, rwhl, rhlqt, t1, t2, sigt1, sigt2, q1, q2, w1, w2, sigw1, sigw2  
      integer :: n, nmax, itermethod_val
      character*(10) :: Iam = 'Process_Library:hystpdf'
      real, parameter :: stratiform_cnv_frc = 0.0

      ! --- Secant Method Variables ---
      real :: f_t_env, t_env_old_p, t_env_old, denom

      ! =======================================================================
      ! PHASE 1: Setup & Environmental Isolation
      ! =======================================================================
      
      itermethod_val = 1
      if (present(ITER_METHOD)) itermethod_val = ITER_METHOD
      
      inv_env_frac = 0.0
      if (CLCN < 1.0) inv_env_frac = 1.0 / (1.0 - CLCN)

      cf_env     = CLLS          * inv_env_frac
      qc_env     = (QLLS + QILS) * inv_env_frac
      qc_ice_env = QILS          * inv_env_frac
      t_env      = TE

      ! Calculate available environmental water vapor by subtracting vapor 
      ! assumed to be locked inside the parameterized cloud
      dqs    = GEOS_DQSAT(t_env, PL, QSAT=qsx)
      qv_env = (QV - qsx*CLCN) * inv_env_frac

      ! Total environmental water (can be negative due to CN saturation assumptions)
      qt_env = qc_env + qv_env  

      scice = 1.0

      ! =======================================================================
      ! PHASE 2: Pre-calculate Double Gaussian PDF (if applicable)
      ! =======================================================================
      if (PDFSHAPE == 6) then
         exner = (PL / 1e3)**MAPL_KAPPA
         call precalc_dblgss( PDF_A, WQT, WHL, t_env, HL2, HL3, QT2, QT3, W2bar, W3, &
                              beta, rwqt, rwhl, rhlqt, t1, t2, sigt1, sigt2, &
                              q1, q2, sigmaqt1, sigmaqt2, w1, w2, sigw1, sigw2 )
#ifdef PDFDIAG
         PDF_SIGW1  = sigw1; PDF_SIGW2 = sigw2; PDF_W1 = w1; PDF_W2 = w2
         PDF_SIGHL1 = sigt1; PDF_SIGHL2 = sigt2
         PDF_HL1    = TE + gravbcp*ZL - alhxbcp*qc_env + t1
         PDF_HL2    = TE + gravbcp*ZL - alhxbcp*qc_env + t2
         PDF_SIGQT1 = sigmaqt1; PDF_SIGQT2 = sigmaqt2
         PDF_QT1    = qt_env + q1; PDF_QT2 = qt_env + q2
         PDF_RHLQT  = rhlqt; PDF_RWHL = rwhl; PDF_RWQT = rwqt
#endif
      end if
         
      ! =======================================================================
      ! PHASE 3: Iteration to Thermodynamic Equilibrium
      ! Adjust temperature, saturation, and condensate until stable.
      ! =======================================================================
      nmax = 20
      do n = 1, nmax
         ! Store state from previous iteration
         qv_old = qv_env
         qc_old = qc_env
         cf_old = cf_env
         t_old  = t_env
         
         dqs = GEOS_DQSAT(t_env, PL, QSAT=qs_env)

         ! Apply sub-grid ice supersaturation scaling if requested
         if (present(SC_ICE)) then
            scice = min(max(SC_ICE, 1.0), 1.8)
            qsnx  = qs_env * scice
            if ((qc_ice_env >= 0.0) .and. (qs_env > qt_env)) qs_env = qsnx
         end if

         ! Setup PDF width (sigma) based on shape
         if (PDFSHAPE < 3) then            ! Top-hat or Triangular
            sigmaqt1 = ALPHA * qs_env
            sigmaqt2 = ALPHA * qs_env
         elseif (PDFSHAPE == 4) then       ! Lognormal
            sigmaqt1 = max(ALPHA/sqrt(3.0), 0.001)
         endif

         ! Evaluate PDF to find new environmental condensate (qc_env) and fraction (cf_env)
         if (PDFSHAPE < 5) then
            call pdffrac      (PDFSHAPE, qt_env, sigmaqt1, sigmaqt2, qs_env, cf_env)
            call pdfcondensate(PDFSHAPE, qt_env, sigmaqt1, sigmaqt2, qs_env, qc_env)
            
         elseif (PDFSHAPE == 5) then
            fQi     = ice_fraction(t_env, stratiform_cnv_frc, SRF_TYPE)
            alhxbcp = (1.0-fQi)*alhlbcp + fQi*alhsbcp
            hl_env  = t_env + gravbcp*ZL - alhxbcp*qc_env

            call partition_dblgss( fQi, t_env, qv_env, qc_env, qs_env, 0.0, ZL, PL*100., &
                                   qt_env, hl_env, WHL, WQT, HL2, QT2, HLQT, W3, W2bar, &
                                   QT3, HL3, PDF_A, WTHV2, WQC, cf_env &
#ifdef PDFDIAG
                                   , PDF_SIGW1, PDF_SIGW2, PDF_W1, PDF_W2, PDF_SIGHL1, &
                                   PDF_SIGHL2, PDF_HL1, PDF_HL2, PDF_SIGQT1, PDF_SIGQT2, &
                                   PDF_QT1, PDF_QT2, PDF_RHLQT, PDF_RWHL, PDF_RWQT
#endif
                                 )
                                 
         elseif (PDFSHAPE == 6) then
            if (qt_env + q2 + 2.*sigmaqt2 > qs_env) then
               fQi     = ice_fraction(t_env, stratiform_cnv_frc, SRF_TYPE)
               alhxbcp = (1.0-fQi)*alhlbcp + fQi*alhsbcp
               hl_env  = t_env + gravbcp*ZL - alhxbcp*qc_env
            
               call partition_dblgss2( exner, PDF_A, beta, rwqt, rwhl, rhlqt, t1, t2, &
                                       sigt1, sigt2, qt_env, q1, q2, sigmaqt1, sigmaqt2, &
                                       w1, w2, sigw1, sigw2, qs_env, dqs, qc_env, cf_env, WQC )
            else
               qc_env = 0.0
               cf_env = 0.0
               WQC    = 0.0
            end if
         endif

         ! Determine ice fraction (fQi) and apply Bergeron process if active
         if (USE_BERGERON) then
            dq_call = qc_env - qc_old
            CLLS    = cf_env * (1.0 - CLCN)
            n_fac   = 100. * PL * R_AIR / t_env
            nl_v    = NL / n_fac
            ni_v    = NI / n_fac
            
            call Bergeron_Partition( DT, PL, t_env, qt_env, QILS, QICN, QLLS, QLCN, &
                                     CLLS, CLCN, nl_v, ni_v, dq_call, fQi, CNVFRC, &
                                     SRF_TYPE, needs_preexisting )
         else
            fQi = ice_fraction(t_env, stratiform_cnv_frc, SRF_TYPE)
         endif

         ! Relax the condensate update to prevent oscillation during iteration
         alhxbcp = (1.0 - fQi)*alhlbcp + fQi*alhsbcp
         if (PDFSHAPE == 1) then
            qc_env = qc_old + (qc_env - qc_old) / (1.0 - (cf_env*(ALPHA-1.0) - (qc_env/qs_env)) * dqs * alhxbcp)
         elseif (PDFSHAPE == 2) then
            qc_env = qc_old + 0.5 * (qc_env - qc_old) / (1.0 - (cf_env*(ALPHA-1.0) - (qc_env/qs_env)) * dqs * alhxbcp)
         elseif (PDFSHAPE >= 5) then
            qc_env = qc_old + 0.7 * (qc_env - qc_old)
         endif

         ! Update vapor based on condensation changes
         qv_env = qv_old - (qc_env - qc_old)
         
         ! TE update methods
         if (itermethod_val == 1) then
            ! Use fixed-point iteration
            t_env = t_old + (1.0 - fQi)*(alhlbcp)*(qc_env - qc_old)*(1.0 - CLCN) &
                          +        fQi *(alhsbcp)*(qc_env - qc_old)*(1.0 - CLCN)
            
            PDFITERS = n
            if (abs(t_env - t_old) < 0.00001) exit
            
         else
            ! Secant method
            f_t_env = t_old + (1.0 - fQi)*(alhlbcp)*(qc_env - qc_old)*(1.0 - CLCN) &
                            +        fQi *(alhsbcp)*(qc_env - qc_old)*(1.0 - CLCN)
            
            PDFITERS = n
            if (abs(f_t_env - t_old) < 1.0E-6) then
               t_env = f_t_env
               exit
            endif
            
            if (n > 1) then
               denom = (f_t_env - t_old) - (t_env_old_p - t_env_old)
               if (abs(denom) > 1.0E-10) then
                  t_env = t_old - (f_t_env - t_old) * (t_old - t_env_old_p) / denom
               else
                  t_env = f_t_env
                  exit ! Prevent division by zero
               endif
            else
               t_env = t_old ! First iteration, use initial guess
            endif
            
            ! Store values for next secant iteration step
            t_env_old_p = t_old      ! Corresponds to TE_old_p
            t_env_old   = f_t_env    ! Corresponds to TE_old (function evaluated at TE_old_p)
            
         end if

      enddo

      ! Calculate double gaussian buoyancy flux post-iteration
      if (PDFSHAPE == 6) then   
          thv      = (t_env / exner) * (1.0 + qv_env*MAPL_H2OMW/MAPL_AIRMW)
          bastoeps = (MAPL_RVAP / MAPL_RGAS) * thv
          WTHV2    = WHL + (MAPL_H2OMW/MAPL_AIRMW)*thv*WQT + (alhxbcp - bastoeps)*WQC
      end if
      
      ! =======================================================================
      ! PHASE 4: Finalization & Mapping back to Absolute Grid Box
      ! Scale the environmental values back down to grid-box absolutes, 
      ! partition into ice/liquid, and update prognostic variables.
      ! =======================================================================
      
      CLLS   = cf_env * (1.0 - CLCN)
      qc_env = qc_env * (1.0 - CLCN)
      
      ! Determine net change in total resolved condensate
      qc_excess = qc_env - (QLLS + QILS)
      
      if (qc_excess < 0.0) then  
         ! Net evaporation: liquid evaporates first, then ice
         dq_liq = max(qc_excess, -QLLS)
         dq_ice = max(qc_excess - dq_liq, -QILS)
      else
         ! Net condensation: partition based on ice fraction
         dq_liq = (1.0 - fQi) * qc_excess
         dq_ice =        fQi  * qc_excess
      end if

      ! Clean up residual clouds if fraction is negligibly small
      if (CLLS < CFMIN) then
         dq_ice = -QILS
         dq_liq = -QLLS
      end if

      ! Update global arrays
      QILS = QILS + dq_ice
      QLLS = QLLS + dq_liq
      QV   = QV   - (dq_ice + dq_liq)

      ! Final temperature update (applies latent heat of vaporization and fusion)
      TE = TE + alhlbcp*(dq_ice + dq_liq) + alhfbcp*(dq_ice)

   end subroutine hystpdf

!==========Estimate RHcrit========================
!==============================
 subroutine pdf_alpha(PP,P_LM, TEMP,  ALPHA, FRLAND, MINRHCRIT, TURNRHCRIT, TURNRHCRIT_UPPER, EIS, MIN_EIS, DST, RHC_SC, TMAXLL, RHC_OPTION)

      real,    intent(in)  :: PP, P_LM, TEMP !mbar
      real,    intent(out) :: ALPHA
      real,    intent(in)  :: FRLAND
      real,    intent(in)  :: MINRHCRIT, TURNRHCRIT, EIS, TURNRHCRIT_UPPER, MIN_EIS, DST, TMAXLL, RHC_SC
      integer, intent(in)  :: RHC_OPTION !0-Slingo(1985), 1-QUAAS (2012),  2-Wang et.al. (2025)
      real :: dw_land = 0.20 !< base value for subgrid deviation / variability over land
      real :: dw_ocean = 0.10 !< base value for ocean
      real :: sloperhcrit =20.
      !real :: TURNRHCRIT_UPPER = 300.
      real ::  aux1, aux2, maxalpha, RHC

      IF (RHC_OPTION .lt. 1) then

          !  Use Slingo-Ritter (1985) formulation for critical relative humidity
          !Reformulated by Donifan Barahona

          maxalpha=1.0-MINRHCRIT
          aux1 = min(max((pp- TURNRHCRIT)/sloperhcrit, -20.0), 20.0)
          aux2 = min(max((TURNRHCRIT_UPPER - pp)/sloperhcrit, -20.0), 20.0)

          if (FRLAND > 0.05)  then
             aux1=1.0
          else
             aux1 = 1.0/(1.0+exp(aux1)) !this function reproduces the old Sligo function.
          end if

           if (TURNRHCRIT_UPPER .gt. 0.0) then
          	 aux2= 1.0/(1.0+exp(aux2)) !this function reverses the profile P< TURNRHCRIT_UPPER
           else
           aux2=1.0
           end if

           ALPHA  = min(maxalpha*aux1*aux2, 0.2)

           RHC =  1.-ALPHA

           !111decrease RHC for stratocumulus regions and liquid clouds

           aux1 = max(min((EIS-MIN_EIS)/DST, 20.), -20.)
           aux1 =  1./(1. + exp(-aux1))

           aux1= 1. + aux1*(RHC_SC - 1)

           aux2=min(max((TEMP -TMAXLL)/2.0, -20.0), 20.0) !onlu for cldtemp > TMAXLL
           aux2 = 1.0/(1.0+exp(-aux2))

           aux1 = aux1*aux2 + 1.0-aux2

           ALPHA =  1.-RHC*aux1


       ELSE IF (RHC_OPTION < 2) THEN
           ! based on Quass 2012 https://doi.org/10.1029/2012JD017495
             if (EIS > 5.0) then ! Stable
                ALPHA = 1.0 - ((1.0-dw_land ) + (0.99 - (1.0-dw_land ))*exp(1.0-(P_LM/PP)**2))
             else ! Unstable
                ALPHA = 1.0 - ((1.0-dw_ocean) + (0.99 - (1.0-dw_ocean))*exp(1.0-(P_LM/PP)**4))
             endif
       
       ELSE 
       
       !Temperature-based formula from Wang et al. (2025) https://www.sciencedirect.com/science/article/pii/S0169809525002753
       
       	RHC =  0.01*(-2.167446e4 + 3.430437e2*TEMP - 2.009108*TEMP*TEMP + 5.182194e-3*TEMP*TEMP*TEMP -4.969437e-6*TEMP*TEMP*TEMP*TEMP) 
         
        RHC =  max(RHC, 0.4)
        RHC =  min(RHC, 0.99)
        
        
        
         
         
         if (TURNRHCRIT_UPPER .gt. 0.0) then
          	 aux2 = min(max((TURNRHCRIT_UPPER - pp)/sloperhcrit, -20.0), 20.0)
             aux2= 1.0/(1.0+exp(aux2)) !this function reverses the profile P< TURNRHCRIT_UPPER
         else
           aux2=1.0
         end if
         
         ALPHA =  (1.-RHC)*aux2
           
        
              
       END IF

   end subroutine pdf_alpha

!==========Correct CF for cloud dimensionality========================

   subroutine cf_geom_correction(CF, EIS_LTS, MIN_ST, MIN_EXP, MAX_EXP, TEMP, TMAXLL, CNV_FRC, DST)




        real, intent(in) :: EIS_LTS, MIN_ST, MIN_EXP, MAX_EXP, TEMP, TMAXLL, CNV_FRC, DST
        real, intent(inout) :: CF
        real ::  USURF, fracover, aux


        !cfc_aux =(TEMP(I, J, LM) - TMAXCFCORR)/2.0
        !              cfc_aux =  min(max(cfc_aux,-20.0), 20.0)
        !              cfc_aux=   1.0/(1.0+exp(-cfc_aux))


        if ((CF .gt. 0.01) .and. (CF.lt. 0.99)) then

            aux= max(min((EIS_LTS-MIN_ST)/DST, 20.), -20.)
            aux =  1./(1. + exp(-aux))

            USURF=MAX_EXP + aux*(MIN_EXP - MAX_EXP)

            USURF   =  USURF - (USURF - 1.)*CNV_FRC !only non-convective regions


            fracover=min(max((TEMP -TMAXLL)/2.0, -20.0), 20.0) !onlu for cldtemp > TMAXLL
            fracover = 1.0/(1.0+exp(-fracover))
            USURF = USURF*fracover + 1.0-fracover   !only near the surface

            Cf=CF**USURF
	    end if

   end subroutine  cf_geom_correction

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!Partitions DQ into ice and liquid. Follows Barahona et al. GMD. 2014
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!Parititions DQ into ice and liquid. Follows Barahona et al. GMD. 2014
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine Bergeron_Partition ( &
         dt, pl, t_env, qv, q_ice_ls, q_ice_cn, q_liq_ls, q_liq_cn, &
         cld_frac_ls, cld_frac_cn, n_liq, n_ice, dq_tot, f_ice, &
         cnvfrc, srf_type, needs_preexisting )

      ! --- Arguments ---
      real,    intent(in)  :: dt                   ! Time step (s)
      real,    intent(in)  :: pl                   ! Pressure (hPa/mb)
      real,    intent(in)  :: t_env                ! Environmental temperature (K)
      real,    intent(in)  :: qv                   ! Water vapor specific humidity
      real,    intent(in)  :: q_ice_ls, q_ice_cn   ! Resolved (LS) & Convective (CN) Ice mass
      real,    intent(in)  :: q_liq_ls, q_liq_cn   ! Resolved (LS) & Convective (CN) Liquid mass
      real,    intent(in)  :: cld_frac_ls          ! Resolved cloud fraction
      real,    intent(in)  :: cld_frac_cn          ! Convective cloud fraction
      real,    intent(in)  :: n_liq, n_ice         ! Specific number concentrations (liquid, ice)
      real,    intent(in)  :: dq_tot               ! Total condensate change in this PDF iteration
      real,    intent(out) :: f_ice                ! Fraction of new condensate that is ice (0.0 to 1.0)
      real,    intent(in)  :: cnvfrc               ! Convective fraction diagnostic (CAPE-derived)
      real,    intent(in)  :: srf_type             ! Surface type flag
      logical, intent(in)  :: needs_preexisting    ! Does deposition strictly require existing ice?

      ! --- Internal Variables ---
      real :: q_tot_ice, q_tot_liq, q_tot_mass, f_mass_ice, n_ice_active
      real :: t_celsius, dq_rate
      real :: qv_inc, qs_liq, qs_ice, dq_sat_liq, dq_sat_ice
      real :: diff, den_air, den_ice, lh_corr
      real :: d_crystal, t_eff_inv, aux, dep_rate
      real :: dq_ice_rate, dq_liq_rate

      ! =======================================================================
      ! PHASE 1: Initialization & Temperature Bounds
      ! =======================================================================
      t_celsius = t_env - MAPL_TICE
      dq_rate   = dq_tot / dt       ! Convert total mass change to a rate

      ! Combine resolved and parameterized masses to get a bulk view of the grid box
      q_tot_ice  = q_ice_ls + q_ice_cn
      q_tot_liq  = q_liq_ls + q_liq_cn
      q_tot_mass = q_tot_ice + q_tot_liq

      ! Calculate active ice crystal number concentration.
      ! (n_ice is total. We scale it by the liquid mass fraction to estimate 
      ! how many crystals are interacting with the liquid environment)
      f_mass_ice = 0.0
      if (q_tot_mass > 0.0) f_mass_ice = q_tot_ice / q_tot_mass
      n_ice_active = (1.0 - f_mass_ice) * n_ice

      ! =======================================================================
      ! PHASE 2: Mixed-Phase Regime & Deposition Physics
      ! Calculate how fast water vapor deposits onto existing ice crystals.
      ! =======================================================================
      f_ice = 0.0
      
      ! If no resolved ice exists, check if we are allowed to spontaneously nucleate
      if (q_ice_ls <= 0.0) then
         if (needs_preexisting) then
            ! Explicit microphysics handles nucleation; no deposition growth allowed here
            return
         else
            ! Fall back to temperature-based diagnostic fraction
            f_ice = ice_fraction(t_env, cnvfrc, srf_type)
            return
         end if
      end if

      ! Calculate saturation thresholds
      qs_liq = GEOS_QsatLQU(t_env, pl*100.0, DQ=dq_sat_liq)
      qs_ice = GEOS_QsatICE(t_env, pl*100.0, DQ=dq_sat_ice)
      
      ! Limit available vapor to liquid saturation (droplets cap the vapor pressure)
      qv_inc = min(qv, qs_liq) 

      ! Diffusivity of water vapor in air (Seinfeld and Pandis 2006)
      diff    = (0.211 * 1013.25 / (pl + 0.1)) * (((t_env + 0.1) / MAPL_TICE)**1.94) * 1e-4
      den_air = (pl * 100.0) / (MAPL_RGAS * t_env)
      den_ice = 1000.0 * (0.9167 - 1.75e-4*t_celsius - 5.0e-7*t_celsius*t_celsius) ! (Pruppacher & Klett 1997)
      lh_corr = 1.0 + dq_sat_ice * (MAPL_ALHS / MAPL_CP)

      ! Estimate ice crystal diameter (assumes a monodisperse size distribution)
      if ((n_ice_active > 1.0) .and. (q_ice_ls > 1.0e-10)) then
         d_crystal = max((q_ice_ls / (n_ice_active * den_ice * MAPL_PI))**(0.333), 20.0e-6)
      else
         d_crystal = 20.0e-6
      end if

      ! Deposition time scale inverse (1/Tau)
      t_eff_inv = n_ice_active * den_air * 2.0 * MAPL_PI * diff * d_crystal / lh_corr

      ! Calculate final deposition rate using analytical integration of the relaxation equation
      dep_rate = 0.0
      if ((t_eff_inv > 0.0) .and. (q_ice_ls > 1.0e-14)) then
         aux      = max(min(dt * t_eff_inv, 20.0), 0.0)
         dep_rate = (qv_inc - qs_ice) * (1.0 - exp(-aux)) / dt
      end if
      
      ! Ice can sublime, but only up to the amount of existing resolved ice
      dep_rate = max(dep_rate, -q_ice_ls / dt) 

      ! =======================================================================
      ! PHASE 3: Condensate Partitioning
      ! Apply the Bergeron-Findeisen process based on the calculated dep_rate
      ! =======================================================================
      dq_ice_rate = 0.0
      dq_liq_rate = 0.0

      if (dq_rate >= 0.0) then  
         ! --- NET CONDENSATION ---
         if (dep_rate > 0.0) then
            ! Ice grows by deposition. It can consume the new condensate (dq_rate) 
            ! PLUS the evaporation of existing resolved liquid (q_liq_ls/dt).
            dq_ice_rate = min(dep_rate, dq_rate + (q_liq_ls / dt))
            dq_liq_rate = dq_rate - dq_ice_rate
         else
            ! Deposition is negative/zero; PDF allows condensation in subsaturated conditions
            dq_liq_rate = dq_rate 
            dq_ice_rate = 0.0
         end if
         
      else
         ! --- NET EVAPORATION ---
         ! Liquid droplets evaporate much faster than ice crystals sublimate.
         ! Therefore, liquid evaporates first, regardless of the deposition calculation.
         dq_liq_rate = max(dq_rate, -q_liq_ls / dt)
         dq_ice_rate = max(dq_rate - dq_liq_rate, -q_ice_ls / dt)
      end if

      ! Calculate the final diagnostic ice fraction for this iteration
      if (dq_rate /= 0.0) then
         f_ice = max(min(dq_ice_rate / dq_rate, 1.0), 0.0)
      end if

   end subroutine Bergeron_Partition

   subroutine MELTFRZ_3D ( DT, CNVFRC, SRFTYPE, TE, QL, QI )
      real, intent(in   ) :: DT, CNVFRC(:,:),SRFTYPE(:,:)
      real, intent(inout) :: TE(:,:,:), QL(:,:,:), QI(:,:,:)
      integer :: i,j,l
      do l=1,size(TE,3)
      do j=1,size(TE,2)
      do i=1,size(TE,1)
        call MELTFRZ_SC(DT, CNVFRC(i,j),SRFTYPE(i,j), TE(i,j,l), QL(i,j,l), QI(i,j,l))
      enddo
      enddo
      enddo
   end subroutine MELTFRZ_3D

   subroutine MELTFRZ_2D ( DT, CNVFRC, SRFTYPE, TE, QL, QI )
      real, intent(in   ) :: DT, CNVFRC(:,:),SRFTYPE(:,:)
      real, intent(inout) :: TE(:,:), QL(:,:), QI(:,:)
      integer :: i,j
      do j=1,size(TE,2)
      do i=1,size(TE,1)
        call MELTFRZ_SC(DT, CNVFRC(i,j),SRFTYPE(i,j), TE(i,j), QL(i,j), QI(i,j))
      enddo
      enddo
   end subroutine MELTFRZ_2D

   subroutine MELTFRZ_1D ( DT, CNVFRC, SRFTYPE, TE, QL, QI )
      real, intent(in   ) :: DT, CNVFRC(:),SRFTYPE(:)
      real, intent(inout) :: TE(:), QL(:), QI(:)
      integer :: i
      do i=1,size(TE)
        call MELTFRZ_SC(DT, CNVFRC(i),SRFTYPE(i), TE(i), QL(i), QI(i))
      enddo
   end subroutine MELTFRZ_1D

   subroutine MELTFRZ_SC( DT, CNVFRC, SRFTYPE, TE, QL, QI )
      real, intent(in   ) :: DT, CNVFRC, SRFTYPE
      real, intent(inout) :: TE, QL, QI

      real :: fQi, dQil, target_ice, target_melt, max_phase_change
      real :: L_f, fac_phase
      
      ! Define the physical hard-stop temperatures based on TICE
      real, parameter :: TFRZ_INST = MAPL_TICE + T_HOM ! Homogeneous freezing limit
      real, parameter :: TMLT_FAST = MAPL_TICE + 2.0   ! Fast melt limit for surviving cloud ice

      ! Latent heat of fusion
      L_f = MAPL_ALHS - MAPL_ALHL

      if ( TE <= MAPL_TICE ) then
         ! -------------------------------------------------------------
         ! FREEZING REGIME (TE <= TICE)
         ! -------------------------------------------------------------

         ! 1. Target ice deficit and Timescale
         if ( TE < TFRZ_INST ) then
            ! Homogeneous regime: All liquid shatters instantly
            fQi = 1.0
            fac_phase = 1.0 ! Instantaneous phase change (100%)
         else
            ! Mixed-phase regime: Follow the specified polynomial/curve
            fQi = ice_fraction( TE, CNVFRC, SRFTYPE )
            fac_phase = 1.0 - EXP( -DT / max(DT,taufrz) ) ! Normal slow relaxation
         endif
         
         target_ice = min( max(0.0, fQi*(QL + QI) - QI), QL )

         ! 2. Thermodynamic limit (prevent latent heating above freezing point)
         max_phase_change = max( 0.0, (MAPL_TICE - TE) * MAPL_CP / L_f )

         ! 3. Apply relaxation timescale
         dQil = fac_phase * min( target_ice, max_phase_change )

         ! 4. Update states (liquid -> ice, temp warms)
         Qi = Qi + dQil
         Ql = Ql - dQil
         TE = TE + (L_f * dQil) / MAPL_CP

      else
         ! -------------------------------------------------------------
         ! MELTING REGIME (TE > TICE)
         ! -------------------------------------------------------------

         ! 1. Target melt (assuming 0% ice fraction above freezing)
         target_melt = QI

         ! 2. Thermodynamic limit (prevent latent cooling below freezing point)
         max_phase_change = max( 0.0, (TE - MAPL_TICE) * MAPL_CP / L_f )

         ! 3. Apply relaxation timescale
         if ( TE > TMLT_FAST ) then
            ! Cloud ice falls too far into warm air: melt it instantly
            fac_phase = 1.0 
         else
            ! Just above freezing: let it melt slowly (mixed-phase transition)
            fac_phase = 1.0 - EXP( -DT / max(DT,taumlt) )
         endif

         dQil = fac_phase * min( target_melt, max_phase_change )

         ! 4. Update states (ice -> liquid, temp cools)
         Qi = Qi - dQil
         Ql = Ql + dQil
         TE = TE - (L_f * dQil) / MAPL_CP

      end if
   end subroutine MELTFRZ_SC

  subroutine FILLQ2ZERO_OLD( Q, MASS, DT, DQDT, WARNING_LABEL, VM, RC )

    ! New algorithm to fill the negative q values in a mass conserving way.
    ! Conservation of TPW was checked. Donifan Barahona
    ! Updated from FILLQ2ZERO, avoids the usage of scalars

    real, dimension(:,:,:),   intent(inout)  :: Q
    real, dimension(:,:,:),   intent(in)     :: MASS
    real, optional,           intent(in)     :: DT
    real, optional, pointer,  intent(out)    :: DQDT(:,:,:)
    character(*), optional,   intent(in)     :: WARNING_LABEL
    type( ESMF_VM ), optional,intent(in)     :: VM
    integer,                  intent(out)    :: RC
    ! Locals
    real, dimension(:,:), allocatable        :: TPW1, TPW2, TPWC
    integer                                  :: IM,JM,LM, l
    integer                                  :: RANK
    integer :: neg_count, total_count, I1D(2)
    character(len=ESMF_MAXSTR)               :: IAm="FILLQ2ZERO"
    integer                                  :: STATUS

    if (PRESENT(WARNING_LABEL) .AND. PRESENT(VM)) then
      ! Calculate local statistics
      if (any(Q < 0.0)) then
        neg_count = count(Q < 0.0)
      else
        neg_count = 0
      endif
      total_count = size(Q)
      if (PRESENT(VM)) then
        call ESMF_VmGet(VM, localPet=RANK, rc=STATUS)
        VERIFY_(STATUS)
        call ESMF_VMAllReduce(VM, sendData=[neg_count,total_count], &
                              recvData=I1D, count=2, &
                              reduceflag=ESMF_REDUCE_SUM, rc=STATUS)
        VERIFY_(STATUS)
        if ((RANK==0) .AND. (I1D(1)>0) .AND. (I1D(2)>0)) &
        write(*,'(A,A,A,/,2X,A,I0,A,I0,A,F5.1,A)') &
              'WARNING: Negative values filled in ', trim(WARNING_LABEL), ':', &
              'Count: ', I1D(1), '/', I1D(2), ' (', &
                (real(I1D(1))/real(I1D(2)))*100.0, '%)'
      endif
    endif

    IM = SIZE( Q, 1 )
    JM = SIZE( Q, 2 )
    LM = SIZE( Q, 3 )

    ALLOCATE(TPW1(IM, JM))
    ALLOCATE(TPW2(IM, JM))
    ALLOCATE(TPWC(IM, JM))

    TPW2 =0.0
    TPWC= 0.0
    TPW1 = SUM( Q*MASS, 3 )

    if (PRESENT(DQDT) .AND. PRESENT(DT)) then
       if (ASSOCIATED(DQDT)) DQDT = Q
    endif

    WHERE (Q < 1.e-15)
       Q=0.0
    END WHERE

    TPW2 = SUM( Q*MASS, 3 )

    WHERE (TPW2 > 0.0)
       TPWC=(TPW2-TPW1)/TPW2
    END WHERE

    do l=1,LM
       Q(:, :, l)= Q(:, :, l)*(1.0-TPWC) !reduce Q proportionally to the increase in TPW
    end do

    if (PRESENT(DQDT) .AND. PRESENT(DT)) then
       if (ASSOCIATED(DQDT)) DQDT = (Q - DQDT)/DT
    endif

    DEALLOCATE(TPW1)
    DEALLOCATE(TPW2)
    DEALLOCATE(TPWC)
  end subroutine FILLQ2ZERO_OLD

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

      call ESMF_VMGet(VM, localPet=RANK, rc=STATUS)
      VERIFY_(STATUS)

      call ESMF_VMAllReduce(VM, sendData=[neg_count_local,total_count_local], &
                            recvData=I1D, count=2, &
                            reduceflag=ESMF_REDUCE_SUM, rc=STATUS)
      VERIFY_(STATUS)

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

  subroutine DIAGNOSE_PRECIP_TYPE(IM, JM, LM, TPREC, RAIN_LS, RAIN_CU, RAIN, SNOW, ICE, FRZR, PTYPE, PLE, TH, PK, PKE, ZL0, LUPDATE_PRECIP_TYPE)
    integer,                        intent(in   )  :: IM, JM, LM
    real,    dimension(IM,JM),      intent(inout)  :: TPREC, RAIN_LS, RAIN_CU, RAIN, SNOW, ICE, FRZR
    real,    dimension(IM,JM),      intent(  out)  :: PTYPE
    real,    dimension(IM,JM,LM),   intent(in   )  :: TH, PK, ZL0
    real,    dimension(IM,JM,0:LM), intent(in   )  :: PLE, PKE
    logical,                        intent(in   )  :: LUPDATE_PRECIP_TYPE

    integer :: I,J,L,KTOP
    real    :: TL, NA, PA, PA2, TH_TOP, TH_BOT, TL_MEAN, Z_LAYER, ZTHICK

         PTYPE(:,:) = 0 ! default PTYPE to rain
         ! Surface Precip Type diagnostic
         !
         !   PTYPE = 0  => Rain
         !   PTYPE = 1  => Freezing Rain
         !   PTYPE = 2  => Ice Pellets (sleet)
         !   PTYPE = 3  => Rain mixed with Snow
         !   PTYPE = 4  => Snow
         !
         ! Based on Pierre Bourgouin, 1999, "A Method to Determine Precipitation Types"
         !       in WEATHER AND FORECASTING Vol 15 pp 583-592
         do J=1,JM
         do I=1,IM
          if (SNOW(I,J)+ICE(I,J)+FRZR(I,J) > 0.0) then ! Only diagnose where model has frozen precip
           PTYPE(I,J) = 4 ! Start as snow
           PA2 = -999
           ! Sweep down the column from ~300mb looking for freezing/melting layers
           KTOP = max(1,count(PLE(I,J,:) < 30000.))
           do while (KTOP < LM)
            NA = 0.0
            PA = 0.0
            TH_TOP  = TH(I,J,KTOP) ! Potential Temp at top of layer
            TL_MEAN = 0.0 ! Layer mean absolute temperature
            Z_LAYER = 0.0 ! Layer thickness
            if (TH(I,J,KTOP)*PK(I,J,KTOP) > MAPL_TICE) then
               do L=KTOP,LM-1
                  KTOP = L
                  TL = TH(I,J,L)*PK(I,J,L)
                  if (TL > MAPL_TICE) then
                      ZTHICK = TH(I,J,L) * (PKE(I,J,L) - PKE(I,J,L-1)) * cpbgrav
                      TL_MEAN = TL_MEAN + TL*ZTHICK
                      Z_LAYER = Z_LAYER + ZTHICK
                   else
                      if (Z_LAYER > 0) then
                         TL_MEAN = TL_MEAN/Z_LAYER
                         TH_BOT = TH(I,J,L)
                        ! Determine depth of the warm layer [Positive Area (PA)]
                         PA = MAPL_CP*TL_MEAN*log( TH_TOP/TH_BOT )
                      endif
                      EXIT
                   endif
               enddo
            else
               do L=KTOP,LM-1
                  KTOP = L
                  TL = TH(I,J,L)*PK(I,J,L)
                  if (TL <= MAPL_TICE) then
                      ZTHICK = TH(I,J,L) * (PKE(I,J,L) - PKE(I,J,L-1)) * cpbgrav
                      TL_MEAN = TL_MEAN + TL*ZTHICK
                      Z_LAYER = Z_LAYER + ZTHICK
                  else
                     if (Z_LAYER > 0) then
                        TL_MEAN = TL_MEAN/Z_LAYER
                        TH_BOT = TH(I,J,L)
                       ! Determine depth of the freezing layer [Negative Area (NA)]
                        NA = MAPL_CP*TL_MEAN*log( TH_TOP/TH_BOT )
                     endif
                     EXIT
                  endif
               enddo
            endif
            if (KTOP == LM-1) then
               TL     = TH(I,J,LM)*PK(I,J,LM)
               TH_BOT = (TL + gravbcp*ZL0(I,J,LM)) / PKE(I,J,LM)
               ZTHICK = TH(I,J,LM) * (PKE(I,J,LM) - PKE(I,J,LM-1)) * cpbgrav
               TL_MEAN = TL_MEAN + TL*ZTHICK
               Z_LAYER = Z_LAYER + ZTHICK
               if (TL > MAPL_TICE) then
                  if (Z_LAYER > 0) then
                     TL_MEAN = TL_MEAN/Z_LAYER
                     ! Determine depth of the warm layer [Positive Area (PA)]
                     PA = MAPL_CP*TL_MEAN*log( TH_TOP/TH_BOT )
                  endif
               else
                  if (Z_LAYER > 0) then
                     TL_MEAN = TL_MEAN/Z_LAYER
                     ! Determine depth of the freezing layer [Negative Area (NA)]
                     NA = MAPL_CP*TL_MEAN*log( TH_TOP/TH_BOT )
                  endif
               endif
               if (PTYPE(I,J) == 4) then ! No Warm layer found above the surface yet
                 if (PA <  5.6) PTYPE(I,J) = 4 ! SNOW
                 if (PA >= 5.6) PTYPE(I,J) = 3 ! Mix of Snow Ice and Rain
                 if (PA > 13.2) PTYPE(I,J) = 0 ! RAIN
               else
                 if ( NA <  (46.0 + 0.66*PA2) ) PTYPE(I,J) = 1   ! Freezing Rain
                 if ( NA >= (46.0 + 0.66*PA2) ) PTYPE(I,J) = 1.5 ! Freezing Rain & Ice Pellets (sleet)
                 if ( NA >  (66.0 + 0.66*PA2) ) PTYPE(I,J) = 2   ! Ice Pellets (sleet)
               endif
               KTOP = LM
            else
               if (PA > 2.0) then ! Found a warm layer...
                  if (PA <  5.6) PTYPE(I,J) = 4 ! SNOW
                  if (PA >= 5.6) PTYPE(I,J) = 3 ! Mix of Snow and Rain
                  if (PA > 13.2) PTYPE(I,J) = 0 ! RAIN
                  PA2 = PA
               else ! Found a freezing layer
                  PA2 = 0
                  if ( (PTYPE(I,J) <= 3) ) then
                     if (NA > 50.0 ) PTYPE(I,J) = 1 ! Freezing Rain
                     if (NA > 200.0) PTYPE(I,J) = 2 ! Ice Pellets (sleet)
                  endif
               endif
            endif
           enddo
          endif
         enddo
         enddo

      UPDATE_PTYPE: if (LUPDATE_PRECIP_TYPE) then
         SNOW = 0.0
         WHERE (PTYPE > 2)
            SNOW = TPREC
         END WHERE
         ICE = 0.0
         WHERE ( (PTYPE == 2) .OR. (PTYPE == 1.5) )
            ICE = TPREC
         END WHERE
         FRZR = 0.0
         WHERE (PTYPE == 1)
            FRZR = TPREC
         END WHERE
         RAIN = 0.0
         WHERE ( PTYPE < 1 )
            RAIN = TPREC
            RAIN_LS = MIN(RAIN_LS,TPREC)
            RAIN_CU = MAX(TPREC-RAIN_LS,0.0)
         ELSEWHERE
            RAIN_LS = 0.0
            RAIN_CU = 0.0
         END WHERE
      endif UPDATE_PTYPE

  end subroutine DIAGNOSE_PRECIP_TYPE

  subroutine VertInterp(v2,v3,ple,pp,rc)

    real    , intent(OUT) :: v2(:,:)
    real    , intent(IN ) :: v3(:,:,:)
    real    , intent(IN ) :: ple(:,:,:)
    real    , intent(IN ) :: pp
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
      ! final protection to avoid undef
       where( v2 .eq. MAPL_UNDEF)
          v2 = v3(:,:,km)
       end where
    end if

    RETURN_(ESMF_SUCCESS)
  end subroutine VertInterp

!finds the level closets to X2=criteria
  subroutine find_l(kp, X, crit, im, jm, lm, kmin, kmax)

      real, intent(in):: crit, X(im, jm, lm)
      integer, intent (in) :: im, jm, lm, kmin, kmax
      integer, intent (out) :: kp(im, jm)
      integer :: i, j , k

        DO j = 1, jm
             DO i = 1, im
                   DO k = lm-1, kmin, -1
                     if ((X(i, j, k) .lt. crit) .and.  (X(i, j, k+1) .gt. crit))then
                       kp(i, j) =  max(min(k  + 1, kmax), kmin)
                       exit
                     end if
                    end do
               end do
       end do
  end subroutine find_l

  subroutine FIND_EIS(TH, QSAT, T, ZL0, PLE, KLCL, IM, JM, LM, LTS, EIS)
   ! !DESCRIPTION:  Returns Estimated Inversion Strength (K) according to Wood and Betherton, J.Climate, 2006
   ! Written by Donifan Barahona

    integer, intent(in) :: IM,JM,LM
    real   , dimension(IM,JM,LM)  , intent(in)  :: TH, QSAT, T, ZL0
    real   , dimension(IM,JM,0:LM), intent(in)  :: PLE
    integer, dimension(IM,JM)     , intent(in)  :: KLCL
    real   , dimension(IM,JM)     , intent(out) :: EIS, LTS

    real   , dimension(IM,JM) :: TH700, T700, Z700
    real    ::  ZLCL, QS850, T850, GAMMA850
    integer :: I, J, K

    call VertInterp(TH700, TH,log(100.0*PLE),log(70000.))
    call VertInterp( T700,  T,log(100.0*PLE),log(70000.))
    call VertInterp( Z700,ZL0,log(100.0*PLE),log(70000.))

    do J = 1, JM
       do I = 1, IM
          LTS(I,J) = TH700(I,J)-TH(I,J,LM)
          ZLCL = ZL0(I,J,KLCL(I,J)-1)

          ! Simplified single adiabat eq4 of https://doi.org/10.1175/JCLI3988.1
           T850 = 0.5*(T(I,J,LM)+T700(I,J))
          QS850 = GEOS_QSAT(T850, 850.0)

          GAMMA850 =  (1.0+(          MAPL_ALHL*QS850/(        MAPL_RGAS*T850     )))/ &
                      (1.0+(MAPL_ALHL*MAPL_ALHL*QS850/(MAPL_CP*MAPL_RVAP*T850*T850)))
          GAMMA850 =  gravbcp*(1.0-GAMMA850)

          EIS(I,J) =  LTS(I,J) - GAMMA850*(Z700(I,J) - ZLCL)

       end do
    end do

  end subroutine FIND_EIS

  FUNCTION FIND_TLCL ( tk, rh ) result( tlcl )
  ! Description:
  !    This function calculates the temperature of a parcel of air would have
  !    if lifed dry adiabatically to it's lifting condensation level (lcl).
  ! References:
  !    Bolton (1980), Monthly Weather Review, pg. 1048, Eq. 22
    IMPLICIT NONE
    REAL, INTENT ( IN ) :: tK   !~ Temperature ( K )
    REAL, INTENT ( IN ) :: rh   !~ Relative Humidity ( % )
    REAL                :: tlcl
    REAL :: denom, term1, term2
    term1 = 1.0 / ( tK - 55.0 )
    term2 = ( LOG (max(0.1,rh)/100.0)  / 2840.0 )
    denom = term1 - term2
    tlcl = ( 1.0 / denom ) + 55.0
  END FUNCTION FIND_TLCL

  function FIND_KLCL( T, Q, PL, IM, JM, LM ) result( KLCL )
    ! !DESCRIPTION:
    integer,                      intent(in) :: IM, JM, LM
    real,    dimension(IM,JM,LM), intent(in) :: T, Q, PL ! T in K, PL in mb
    integer, dimension(IM,JM)             :: KLCL

    real    :: RHSFC, TLCL, Rm, Cpm, PLCL
    integer :: I, J, L, KOFFSET

    do J=1,JM
       do I=1,IM
          RHSFC = 100.0*Q(I,J,LM)/GEOS_QSAT( T(I,J,LM), PL(I,J,LM) ) ! surface RH %
          TLCL  = FIND_TLCL(T(I,J,LM),RHSFC) ! T at LCL
          Rm    = (1.0-Q(I,J,LM))*MAPL_RGAS  + Q(I,J,LM)*MAPL_RVAP
          Cpm   = (1.0-Q(I,J,LM))*MAPL_CPDRY + Q(I,J,LM)*MAPL_CPVAP
          PLCL  = PL(I,J,LM) * ( (TLCL/T(I,J,LM))**(Cpm/Rm) ) ! P at LCL
          do L=LM,1,-1
             KLCL(I,J) = L
             if (PL(I,J,L) <= PLCL) exit
          end do
       end do
    end do

  end function FIND_KLCL

  function GET_LCL_AGL( T, Q, PL, Z, IM, JM, LM ) result( LCL_AGL )
    ! !DESCRIPTION: 
    ! Calculates the precise height of the Lifting Condensation Level (LCL)
    ! in meters Above Ground Level (AGL).

    integer,                      intent(in) :: IM, JM, LM
    real,    dimension(IM,JM,LM), intent(in) :: T, Q, PL, Z ! T(K), PL(mb), Z(m)
    real,    dimension(IM,JM)                :: LCL_AGL

    real    :: RHSFC, TLCL, Rm, Cpm, PLCL, ZSFC
    real    :: frac
    integer :: I, J, L

    do J=1,JM
       do I=1,IM
          ! 1. Calculate Surface Properties
          ZSFC  = Z(I,J,LM)
          RHSFC = 100.0*Q(I,J,LM)/GEOS_QSAT( T(I,J,LM), PL(I,J,LM) )
          TLCL  = FIND_TLCL(T(I,J,LM), RHSFC)

          ! 2. Calculate Pressure at LCL (Dry Adiabatic Ascent)
          Rm    = (1.0-Q(I,J,LM))*MAPL_RGAS  + Q(I,J,LM)*MAPL_RVAP
          Cpm   = (1.0-Q(I,J,LM))*MAPL_CPDRY + Q(I,J,LM)*MAPL_CPVAP
          PLCL  = PL(I,J,LM) * ( (TLCL/T(I,J,LM))**(Cpm/Rm) )

          ! 3. Find the bracket levels and interpolate for Height
          LCL_AGL(I,J) = 0.0 ! Default for saturated surface

          if (PLCL < PL(I,J,LM)) then
             do L = LM-1, 1, -1
                if (PL(I,J,L) <= PLCL) then
                   ! Log-P interpolation between level L and L+1
                   ! L is above LCL, L+1 is below LCL
                   frac = log(PLCL / PL(I,J,L+1)) / log(PL(I,J,L) / PL(I,J,L+1))
                   LCL_AGL(I,J) = Z(I,J,L+1) + frac * (Z(I,J,L) - Z(I,J,L+1)) - ZSFC
                   exit
                end if

                ! Safety: if we hit the top of the model
                if (L == 1) LCL_AGL(I,J) = Z(I,J,1) - ZSFC
             end do
          end if

       end do
    end do

  end function GET_LCL_AGL

  !Find cloud top based on cloud fraction

  subroutine find_cldtop(ncol, pver, cf, kcldtop)

    integer, intent(in)  :: pver , ncol ! number of vertical layers
    real,    intent(in)  :: cf(ncol,pver)     ! midpoint potential temperatures
    integer, intent(out) ::  kcldtop
    integer              ::  kuppest, ibot, k
    real                 ::  stab,  cfcrit, cf00, cfp1


    ibot = pver-1
    kcldtop  = ibot+1
    kuppest = 20
    cfcrit = 1.0e-2


    do k =  kuppest , ibot
       cfp1 = cf(ncol, k+1)  ! qc one level down

       if ( ( cfp1  .ge. cfcrit ) ) then
          kcldtop  = k +1
          exit
       end if
    end do

    if (kcldtop .ge. ibot) then
       kcldtop = pver
       return
    endif


  end subroutine find_cldtop


!Find cloud base  for a given cloud fraction

  subroutine find_cldbase(ncol, pver, cf, kcldbase)

    integer, intent(in)  :: pver , ncol ! number of vertical layers
    real,    intent(in)  :: cf(ncol,pver)     ! midpoint potential temperatures
    integer, intent(out) ::  kcldbase
    integer              ::  kuppest, ibot, k
    real                 ::  stab,  cfcrit, cf00, cfp1


    ibot = pver-1
    kcldbase  = 20
    kuppest = 20
    cfcrit = 1.0e-3


    do k =  ibot, kuppest, -1
       cfp1 = cf(ncol, k)  !

       if ( ( cfp1  .ge. cfcrit ) ) then
          kcldbase  = k
          exit
       end if
    end do

    if (kcldbase .le. kuppest) then
       kcldbase = 1
       return
    endif


  end subroutine find_cldbase

  !DONIF Calculate the Brunt_Vaisala frequency

  !===============================================================================
  subroutine gw_prof (pcols, pver, ncol, t, pm, pi, rhoi, ni, ti, nm)
    !-----------------------------------------------------------------------
    ! Compute profiles of background state quantities for the multiple
    ! gravity wave drag parameterization.
    !
    ! The parameterization is assumed to operate only where water vapor
    ! concentrations are negligible in determining the density.
    !-----------------------------------------------------------------------
    !------------------------------Arguments--------------------------------
    integer, intent(in)  :: ncol               ! number of atmospheric columns
    integer, intent(in)  :: pcols              ! number of atmospheric columns
    integer, intent(in)  :: pver               ! number of vertical layers

    !real,    intent(in)  :: u(pcols,pver)      ! midpoint zonal wind
    !real,    intent(in)  :: v(pcols,pver)      ! midpoint meridional wind
    real,    intent(in)  :: t(pcols,pver)      ! midpoint temperatures
    real,    intent(in)  :: pm(pcols,pver)     ! midpoint pressures
    real,    intent(in)  :: pi(pcols,0:pver)   ! interface pressures

    real,    intent(out) :: rhoi(pcols,0:pver) ! interface density
    real,    intent(out) :: ni(pcols,0:pver)   ! interface Brunt-Vaisalla frequency
    real,    intent(out) :: ti(pcols,0:pver)   ! interface temperature
    real,    intent(out) :: nm(pcols,pver)     ! midpoint Brunt-Vaisalla frequency

    !---------------------------Local storage-------------------------------
    integer :: ix,kx                            ! loop indexes

    real    :: dtdp
    real    :: n2, cpair, r,g                              ! Brunt-Vaisalla frequency squared
    real :: n2min   = 1.e-8
    r=MAPL_RGAS
    cpair=MAPL_CP
    g=MAPL_GRAV

    !-----------------------------------------------------------------------------
    ! Determine the interface densities and Brunt-Vaisala frequencies.
    !-----------------------------------------------------------------------------

    ! The top interface values are calculated assuming an isothermal atmosphere
    ! above the top level.
    kx = 0
    do ix = 1, ncol
       ti(ix,kx) = t(ix,kx+1)
       rhoi(ix,kx) = pi(ix,kx) / (r*ti(ix,kx))
       ni(ix,kx) = sqrt (g*g / (cpair*ti(ix,kx)))
    end do

    ! Interior points use centered differences
    do kx = 1, pver-1
       do ix = 1, ncol
          ti(ix,kx) = 0.5 * (t(ix,kx) + t(ix,kx+1))
          rhoi(ix,kx) = pi(ix,kx) / (r*ti(ix,kx))
          dtdp = (t(ix,kx+1)-t(ix,kx)) / (pm(ix,kx+1)-pm(ix,kx))
          n2 = g*g/ti(ix,kx) * (1./cpair - rhoi(ix,kx)*dtdp)
          ni(ix,kx) = sqrt (max (n2min, n2))
       end do
    end do

    ! Bottom interface uses bottom level temperature, density; next interface
    ! B-V frequency.
    kx = pver
    do ix = 1, ncol
       ti(ix,kx) = t(ix,kx)
       rhoi(ix,kx) = pi(ix,kx) / (r*ti(ix,kx))
       ni(ix,kx) = ni(ix,kx-1)
    end do

    !-----------------------------------------------------------------------------
    ! Determine the midpoint Brunt-Vaisala frequencies.
    !-----------------------------------------------------------------------------
    do kx=1,pver
       do ix=1,ncol
          nm(ix,kx) = 0.5 * (ni(ix,kx-1) + ni(ix,kx))
       end do
    end do

    return
  end subroutine gw_prof


!+---+-----------------------------------------------------------------+
!+---+-----------------------------------------------------------------+
!----- module_mp_thompson_make_number_concentrations
!- Developed by H. Barnes @ NOAA/OAR/ESRL/GSL Earth Prediction Advancement Division
!-----------------------------------------------------------------------
!      Q_ice              is cloud ice mixing ratio, units of kg/m3
!      Q_cloud            is cloud water mixing ratio, units of kg/m3
!      Q_rain             is rain mixing ratio, units of kg/m3
!      temp               is air temperature in Kelvin
!      make_IceNumber     is cloud droplet number mixing ratio, units of number per m3
!      make_DropletNumber is rain number mixing ratio, units of number per kg of m3
!      make_RainNumber    is rain number mixing ratio, units of number per kg of m3
!      qnwfa              is number of water-friendly aerosols in number per kg

!+---+-----------------------------------------------------------------+
!+---+-----------------------------------------------------------------+
      elemental real function make_IceNumber (Q_ice, temp)

      implicit none
      real, parameter:: ice_density = 890.0
      real, intent(in):: q_ice, temp
      integer idx_rei
      real corr, reice, deice, mui, k,  TC, lambdai

      double precision lambda

!+---+-----------------------------------------------------------------+
!..Table of lookup values of radiative effective radius of ice crystals
!.. as a function of Temperature from -94C to 0C.  Taken from WRF RRTMG
!.. radiation code where it is attributed to Jon Egill Kristjansson
!.. and coauthors.
!+---+-----------------------------------------------------------------+

      real, dimension(95), parameter:: retab = (/                       &
         5.92779, 6.26422, 6.61973, 6.99539, 7.39234,                   &
         7.81177, 8.25496, 8.72323, 9.21800, 9.74075, 10.2930,          &
         10.8765, 11.4929, 12.1440, 12.8317, 13.5581, 14.2319,          &
         15.0351, 15.8799, 16.7674, 17.6986, 18.6744, 19.6955,          &
         20.7623, 21.8757, 23.0364, 24.2452, 25.5034, 26.8125,          &
         27.7895, 28.6450, 29.4167, 30.1088, 30.7306, 31.2943,          &
         31.8151, 32.3077, 32.7870, 33.2657, 33.7540, 34.2601,          &
         34.7892, 35.3442, 35.9255, 36.5316, 37.1602, 37.8078,          &
         38.4720, 39.1508, 39.8442, 40.5552, 41.2912, 42.0635,          &
         42.8876, 43.7863, 44.7853, 45.9170, 47.2165, 48.7221,          &
         50.4710, 52.4980, 54.8315, 57.4898, 60.4785, 63.7898,          &
         65.5604, 71.2885, 75.4113, 79.7368, 84.2351, 88.8833,          &
         93.6658, 98.5739, 103.603, 108.752, 114.025, 119.424,          &
         124.954, 130.630, 136.457, 142.446, 148.608, 154.956,          &
         161.503, 168.262, 175.248, 182.473, 189.952, 197.699,          &
         205.728, 214.055, 222.694, 231.661, 240.971, 250.639 /)

      if (Q_ice == 0) then
         make_IceNumber = 0
         return
      end if

!+---+-----------------------------------------------------------------+
!..From the model 3D temperature field, subtract 179K for which
!.. index value of retab as a start.  Value of corr is for
!.. interpolating between neighboring values in the table.
!+---+-----------------------------------------------------------------+

      idx_rei = int(temp-179.)
      idx_rei = min(max(idx_rei,1),94)
      corr = temp - FLOOR(temp)
      reice = retab(idx_rei)*(1.-corr) + retab(idx_rei+1)*corr
      deice = 2.*reice * 1.E-6

!+---+-----------------------------------------------------------------+
!..Now we have the final radiative effective size of ice (as function
!.. of temperature only).  This size represents 3rd moment divided by
!.. second moment of the ice size distribution, so we can compute a
!.. number concentration from the mean size and mass mixing ratio.
!.. The mean (radiative effective) diameter is 3./Slope for an inverse
!.. exponential size distribution.  So, starting with slope, work
!.. backwords to get number concentration.
!+---+-----------------------------------------------------------------+

      lambda = 3.0 / deice


      ! value of the dispersion parameter according to Heymsfield et al 2002, Table3.
            TC=temp-273.15

            TC=MIN(MAX(TC, -70.0), -15.0)

            if (TC .gt. -27.0) then
               lambdai=6.8*exp(-0.096*TC)
            else
               lambdai=24.8*exp(-0.049*TC)
            end if

            mui=(0.13*(lambdai**0.64))-2.




      k =  (mui+3)*(mui*3)/(mui+2)/(mui+1)
      make_IceNumber = k*Q_ice * lambda*lambda*lambda / (MAPL_PI*Ice_density)

!+---+-----------------------------------------------------------------+
!..Example1: Common ice size coming from Thompson scheme is about 30 microns.
!.. An example ice mixing ratio could be 0.001 g/kg for a temperature of -50C.
!.. Remember to convert both into MKS units.  This gives N_ice=357652 per kg.
!..Example2: Lower in atmosphere at T=-10C matching ~162 microns in retab,
!.. and assuming we have 0.1 g/kg mixing ratio, then N_ice=28122 per kg,
!.. which is 28 crystals per liter of air if the air density is 1.0.
!+---+-----------------------------------------------------------------+

      return
      end function make_IceNumber

!+---+-----------------------------------------------------------------+
!+---+-----------------------------------------------------------------+

      elemental real function make_DropletNumber (Q_cloud, qnwfa)

      implicit none
      real, intent(in):: q_cloud, qnwfa
      real, parameter:: am_r = MAPL_PI*1000./6.
      real, dimension(15), parameter:: g_ratio = (/24,60,120,210,336,   &
                      504,720,990,1320,1716,2184,2730,3360,4080,4896/)
      double precision:: lambda, qnc
      real:: q_nwfa, x1, xDc
      integer:: nu_c

      if (Q_cloud .le. 0.) then
         make_DropletNumber = 0.0
         return
      end if

!+---+

      q_nwfa = MAX(99.E6, MIN(qnwfa,5.E10))
      nu_c = MAX(2, MIN(NINT(2.5E10/q_nwfa), 15))

      x1 = MAX(1., MIN(q_nwfa*1.E-9, 10.)) - 1.
      xDc = (30. - x1*20./9.) * 1.E-6

      lambda = (4.0D0 + nu_c) / xDc
      qnc = Q_cloud / g_ratio(nu_c) * lambda*lambda*lambda / am_r
      make_DropletNumber = SNGL(qnc)


      return
      end function make_DropletNumber

!+---+-----------------------------------------------------------------+

      elemental real function make_RainNumber (Q_rain, temp)

      IMPLICIT NONE

      real, intent(in):: Q_rain, temp
      double precision:: lambda, N0, qnr
      real, parameter:: am_r = MAPL_PI*1000./6.

      if (Q_rain == 0) then
         make_RainNumber = 0
         return
      end if

      !+---+-----------------------------------------------------------------+
      !.. Not thrilled with it, but set Y-intercept parameter to Marshal-Palmer value
      !.. that basically assumes melting snow becomes typical rain. However, for
      !.. -2C < T < 0C, make linear increase in exponent to attempt to keep
      !.. supercooled collision-coalescence (warm-rain) similar to drizzle rather
      !.. than bigger rain drops.  While this could also exist at T>0C, it is
      !.. more difficult to assume it directly from having mass and not number.
      !+---+-----------------------------------------------------------------+

      N0 = 8.E6

      if (temp .le. 271.15) then
         N0 = 8.E8
      elseif (temp .gt. 271.15 .and. temp.lt.273.15) then
         N0 = 8. * 10**(279.15-temp)
      endif

      lambda = SQRT(SQRT(N0*am_r*6.0/Q_rain))
      qnr = Q_rain / 6.0 * lambda*lambda*lambda / am_r
      make_RainNumber = SNGL(qnr)

      return
      end function make_RainNumber

!+---+-----------------------------------------------------------------+

   SUBROUTINE  dissipative_ke_heating(IM,JM,LM &
                             ,mass,us,vs,du,dv,ttend)

   implicit none
   integer                       ,intent (in ) :: IM,JM,LM
   real   , dimension (IM,JM,LM) ,intent (in ) :: mass  ! delp/gravity
   real   , dimension (IM,JM,LM) ,intent (in ) :: us,vs ! winds prior to cumulus process
   real   , dimension (IM,JM,LM) ,intent (in ) :: du,dv ! wind tendency due to cumulus process
   real   , dimension (IM,JM,LM) ,intent (out) :: ttend ! K/s

   real :: dts,fp,dp,fpi,ke(LM)
   integer ::i,j,l

! since kinetic energy is being dissipated, add heating accordingly (from ECMWF)
!
   ttend = 0.0
   do j=1,JM
     do i=1,IM
          dts=0.
          fpi=0.
          do l=1,LM
             !total KE dissiptaion estimate
             dts = dts - (du(i,j,l)*us(i,j,l)+dv(i,j,l)*vs(i,j,l))*mass(i,j,l)
             !
             ! fpi needed for calcualtion of conversion to pot. energyintegrated
             ke(l) = sqrt(du(i,j,l)*du(i,j,l) + dv(i,j,l)*dv(i,j,l))
             fpi = fpi + ke(l)*mass(i,j,l)
          enddo
          if(fpi.gt.0.)then
             do l=1,LM
                ttend(i,j,l) = (ke(l)/fpi)*dts*(1.0/MAPL_CP)
             enddo
          endif
     enddo
   enddo

  end SUBROUTINE  dissipative_ke_heating

    !+---+-----------------------------------------------------------------+
    ! Diagnostic post-microphysics cloud-fraction update.
    !
    ! This routine does NOT invert the PDF and does NOT alter the
    ! thermodynamic or microphysical state.  It evaluates the same assumed
    ! PDF in forward mode using the post-microphysics QV, condensate, and T,
    ! then updates only the resolved/environmental cloud fraction CF.
    !
    ! AF is the parameterized/anvil cloud fraction and is intentionally held
    ! fixed. Only resolved condensate QCl + QCi belongs to the environmental PDF.
    !+---+-----------------------------------------------------------------+
    subroutine update_cld( &
             ALPHA       , &
             PDFFLAG     , &
             CNVFRC      , &
             SRFTYPE     , &
             PL          , &
             QV          , &
             QCl         , &
             QCi         , &
             TE          , &
             CF          , &
             AF          , &
             SCICE       , &
             ZL          , &
             WHL         , &
             WQT         , &
             HL2         , &
             QT2         , &
             HLQT        , &
             W3          , &
             W2bar       , &
             QT3         , &
             HL3         , &
             PDF_A       )

       implicit none

       !-------------------------------------------------------------------
       ! Arguments
       !-------------------------------------------------------------------
       real,    intent(in)    :: ALPHA
       integer, intent(in)    :: PDFFLAG
       real,    intent(in)    :: CNVFRC
       real,    intent(in)    :: SRFTYPE
       real,    intent(in)    :: PL

       real, intent(in)    :: QV
       real, intent(in)    :: QCl
       real, intent(in)    :: QCi
       real, intent(in)    :: TE
       real, intent(inout) :: CF
       real, intent(in)    :: AF
       real, intent(in)    :: SCICE

       real, intent(in) :: ZL
       real, intent(in) :: WHL
       real, intent(in) :: WQT
       real, intent(in) :: HL2
       real, intent(in) :: QT2
       real, intent(in) :: HLQT
       real, intent(in) :: W3
       real, intent(in) :: W2bar
       real, intent(in) :: QT3
       real, intent(in) :: HL3
       real, intent(in) :: PDF_A

       !-------------------------------------------------------------------
       ! Environmental state
       !-------------------------------------------------------------------
       real :: env_frac
       real :: inv_env_frac
       real :: cf_env
       real :: qc_env
       real :: qc_ice_env
       real :: qv_env
       real :: qt_env

       !-------------------------------------------------------------------
       ! Saturation threshold and PDF widths
       !-------------------------------------------------------------------
       real :: alpha_use
       real :: qs_sat
       real :: dqs_sat
       real :: qs_ice
       real :: dqs_ice
       real :: qs_thr
       real :: dqs_thr
       real :: scice_use
       real :: sigmaqt1
       real :: sigmaqt2
       real :: sigma_ln
       real :: mu_ln

       logical :: scice_enabled
       logical :: ice_active
       logical :: use_ice_pdf_threshold

       !-------------------------------------------------------------------
       ! Double-Gaussian working variables
       !-------------------------------------------------------------------
       real :: pdf_a_work
       real :: qc_pdf
       real :: wqc_dummy
       real :: wthv_dummy
       real :: fQi
       real :: alhxbcp
       real :: hl_env
       real :: exner
       real :: beta
       real :: rwqt
       real :: rwhl
       real :: rhlqt
       real :: t1
       real :: t2
       real :: sigt1
       real :: sigt2
       real :: q1
       real :: q2
       real :: w1
       real :: w2
       real :: sigw1
       real :: sigw2

#ifdef PDFDIAG
       ! partition_dblgss requires these arguments when PDFDIAG is enabled.
       ! They are intentionally local because this routine is diagnostic only.
       real :: pdf_sigw1_dummy
       real :: pdf_sigw2_dummy
       real :: pdf_w1_dummy
       real :: pdf_w2_dummy
       real :: pdf_sighl1_dummy
       real :: pdf_sighl2_dummy
       real :: pdf_hl1_dummy
       real :: pdf_hl2_dummy
       real :: pdf_sigqt1_dummy
       real :: pdf_sigqt2_dummy
       real :: pdf_qt1_dummy
       real :: pdf_qt2_dummy
       real :: pdf_rhlqt_dummy
       real :: pdf_rwhl_dummy
       real :: pdf_rwqt_dummy
#endif

       real, parameter :: CLD_QABS_MIN = 1.0e-12
       real, parameter :: SQRT_TWO     = 1.4142135623730951

     
       !===================================================================
       ! 1. Isolate the environmental region outside the anvil/parameterized
       !    cloud fraction AF.
       !===================================================================
       env_frac = max(1.0 - AF, 0.0)

       if (env_frac <= CLD_QABS_MIN) then
          ! No environmental area remains for resolved cloud.
          CF = 0.0
          return
       end if

       inv_env_frac = 1.0/env_frac

       ! Retain the incoming environmental cloud fraction as a safe fallback
       ! for an unsupported PDFFLAG.
       cf_env = min(max(CF*inv_env_frac, 0.0), 1.0)

       ! Only resolved condensate belongs to the environmental PDF.
       qc_env     = max(QCl + QCi, 0.0)*inv_env_frac
       qc_ice_env = max(QCi,       0.0)*inv_env_frac

       ! GEOS_DQSAT expects pressure in hPa.
       dqs_sat = GEOS_DQSAT(TE, PL, QSAT=qs_sat)
       qs_sat  = max(qs_sat, CLD_QABS_MIN)

       ! vapor assigned to AF is assumed saturated at the
       ! grid-mean temperature, and the remainder defines environmental vapor.
       qv_env = (QV - qs_sat*AF)*inv_env_frac
       qt_env = qv_env + qc_env

       !===================================================================
       ! 2. Select the condensation threshold.
       !
       !    SCICE=1, absent ice activation, or T>=THOM:
       !       legacy saturation threshold.
       !
       !    SCICE>1 and T<THOM:
       !       no resolved ice -> SCICE*QSICE nucleation threshold
       !       resolved ice    -> QSICE maintenance threshold
       !===================================================================
       qs_thr  = qs_sat
       dqs_thr = dqs_sat

       scice_use     = min(max(SCICE, 1.0), 1.7)
       scice_enabled = scice_use > 1.0
       ice_active    = qc_ice_env > QCMIN

       use_ice_pdf_threshold = .false.

       if (scice_enabled .and. TE < THOM) then
          ! GEOS_QsatICE expects pressure in Pa.
          qs_ice = GEOS_QsatICE(TE, PL*100.0, DQ=dqs_ice)
          qs_ice = max(qs_ice, CLD_QABS_MIN)

          use_ice_pdf_threshold = .true.

          if (ice_active) then
             ! Existing ice is maintained at ice saturation.
             qs_thr  = qs_ice
             dqs_thr = dqs_ice
          else
             ! New ice requires the elevated nucleation threshold.
             qs_thr  = scice_use*qs_ice
             dqs_thr = scice_use*dqs_ice
          end if
       end if

       ! The PDF width is based on ordinary saturation, not SCICE*QSICE.
       alpha_use = max(ALPHA, 0.0)

       !===================================================================
       ! 3. Forward diagnostic cloud-fraction calculation
       !===================================================================
       select case (PDFFLAG)

       case (0, 1)
          ! Uniform/top-hat PDF.  PDFFLAG=0 is accepted as an alias because
          ! some calling code refers to the uniform case as shape zero.
          sigmaqt1 = alpha_use*qs_sat

          call pdffrac( 1, qt_env, sigmaqt1, sigmaqt1, qs_thr, cf_env )

       case (2)
          ! Symmetric triangular PDF.
          sigmaqt1 = alpha_use*qs_sat
          sigmaqt2 = sigmaqt1

          call pdffrac( 2, qt_env, sigmaqt1, sigmaqt2, qs_thr, cf_env )

       case (3)
          ! Gaussian total-water PDF.  This explicit expression is supplied
          ! because the current pdffrac helper only implements shapes 1 and 2.
          sigmaqt1 = alpha_use*qs_sat

          if (sigmaqt1 > CLD_QABS_MIN) then
             cf_env = 0.5*erfc( &
                  (qs_thr - qt_env)/(SQRT_TWO*sigmaqt1) )
          else if (qt_env >= qs_thr) then
             cf_env = 1.0
          else
             cf_env = 0.0
          end if

       case (4)
          ! Lognormal total-water PDF, with QT_ENV interpreted as its
          ! arithmetic mean and sigma_ln 
          sigma_ln = max(alpha_use/sqrt(3.0), 0.001)

          if (qs_thr <= 0.0) then
             cf_env = 1.0
          else if (qt_env <= CLD_QABS_MIN) then
             cf_env = 0.0
          else
             mu_ln = log(qt_env) - 0.5*sigma_ln*sigma_ln
             cf_env = 0.5*erfc( &
                  (log(qs_thr) - mu_ln)/(SQRT_TWO*sigma_ln) )
          end if

       case (5)
          ! Full legacy double-Gaussian forward operator.  All state-changing
          ! outputs are directed to local work variables and discarded.
          fQi     = ice_fraction(TE, CNVFRC, SRFTYPE)
          alhxbcp = (1.0-fQi)*alhlbcp + fQi*alhsbcp
          hl_env  = TE + gravbcp*ZL - alhxbcp*qc_env

          qc_pdf     = qc_env
          pdf_a_work = PDF_A
          wthv_dummy = 0.0
          wqc_dummy  = 0.0

          call partition_dblgss( &
               fQi, TE, qv_env, qc_pdf, qs_thr, 0.0, ZL, PL*100.0, &
               qt_env, hl_env, WHL, WQT, HL2, QT2, HLQT, W3,      &
               W2bar, QT3, HL3, pdf_a_work, wthv_dummy,            &
               wqc_dummy, cf_env &
#ifdef PDFDIAG
               , pdf_sigw1_dummy, pdf_sigw2_dummy,                 &
               pdf_w1_dummy, pdf_w2_dummy,                         &
               pdf_sighl1_dummy, pdf_sighl2_dummy,                 &
               pdf_hl1_dummy, pdf_hl2_dummy,                       &
               pdf_sigqt1_dummy, pdf_sigqt2_dummy,                 &
               pdf_qt1_dummy, pdf_qt2_dummy,                       &
               pdf_rhlqt_dummy, pdf_rwhl_dummy, pdf_rwqt_dummy     &
#endif
               )

       case (6)
          ! Analytic double-Gaussian forward operator.  PDF moments are held
          ! fixed; only the post-microphysics mean state has changed.
          exner = (PL/1.0e3)**MAPL_KAPPA

          call precalc_dblgss( &
               PDF_A, WQT, WHL, TE, HL2, HL3, QT2, QT3, W2bar, W3, &
               beta, rwqt, rwhl, rhlqt, t1, t2, sigt1, sigt2,     &
               q1, q2, sigmaqt1, sigmaqt2, w1, w2, sigw1, sigw2 )

          qc_pdf    = qc_env
          wqc_dummy = 0.0

          if (use_ice_pdf_threshold .or. &
              qt_env + q2 + 2.0*sigmaqt2 > qs_thr) then

             ! The ice-threshold path evaluates the complete double-Gaussian
             ! mixture. Otherwise, retain the legacy component-2 two-sigma gate.
             call partition_dblgss2( &
                  exner, PDF_A, beta, rwqt, rwhl, rhlqt,           &
                  t1, t2, sigt1, sigt2, qt_env, q1, q2,           &
                  sigmaqt1, sigmaqt2, w1, w2, sigw1, sigw2,       &
                  qs_thr, dqs_thr, qc_pdf, cf_env, wqc_dummy )

          else
             qc_pdf    = 0.0
             cf_env    = 0.0
             wqc_dummy = 0.0
          end if

       case default
          ! Unsupported PDF: retain the incoming environmental cloud fraction.
          ! This is safer than returning an uninitialized or arbitrary value.

       end select

       !===================================================================
       ! 4. Return only resolved cloud fraction.
       !
       ! AF and all prognostic variables are unchanged.  Scaling by the
       ! available environmental area guarantees CF + AF <= 1.
       !===================================================================
       cf_env = min(max(cf_env, 0.0), 1.0)
       CF     = cf_env*env_frac

    end subroutine update_cld




!==========================================================

   subroutine meltfrz_inst2M  ( IM, JM, LM,    &
         TE       , &
         QCL       , &
         QAL       , &
         QCI        , &
         QAI        , &
         NL       , &
         NI            )

      real ,   intent(inout), dimension(:,:,:)   :: TE,QCL,QCI, QAL, QAI, NI, NL
      integer, intent(in) :: IM, JM, LM

      real ,   dimension(im,jm,lm)              :: dQil, DQmax, QLTOT, QITOT, dNil, FQA
      real :: T_ICE_ALL =  240.
      real :: T_ICE_MAX =  273.

      QITOT= QCI+QAI
      QLTOT=QCL + QAL
      FQA = 0.0

      where (QITOT+QLTOT .gt. tiny(0.0))
         FQA= (QAI+QAL)/(QITOT+QLTOT)
      end where


      dQil = 0.0
      dNil =0.0
      DQmax  = 0.0

      ! freeze liquid instantaneosly below -40 C
      where( TE <= T_ICE_ALL )
         DQmax = (T_ICE_ALL - TE)*MAPL_CP/(MAPL_ALHS-MAPL_ALHL)
         dQil = min(QLTOT , DQmax)
      end where

      where ((dQil .le. DQmax) .and. (dQil .gt. 0.0))
         dNil = NL
      end where

      where ((dQil .gt. DQmax) .and. (dQil .gt. tiny(0.0)))
         dNil  =  NL*DQmax/dQil
      end where

      dQil = max(  0., dQil )
      QITOT = max(QITOT + dQil, 0.0)
      QLTOT= max(QLTOT -  dQil, 0.0)
      NL  = NL - dNil
      NI   = NI  + dNil
      TE   = TE + (MAPL_ALHS-MAPL_ALHL)*dQil/MAPL_CP

      dQil = 0.0
      dNil =0.0
      DQmax  = 0.0

      ! melt ice instantly above 0^C
      where( TE > T_ICE_MAX )
         DQmax =  (TE-T_ICE_MAX) *MAPL_CP/(MAPL_ALHS-MAPL_ALHL)
         dQil = min(QITOT, DQmax)
      endwhere

      where ((dQil .le. DQmax) .and. (dQil .gt. 0.0))
         dNil = NI
      end where
      where ((dQil .gt. DQmax) .and. (dQil .gt. tiny(0.0)))
         dNil  =  NI*DQmax/dQil
      end where
      dQil = max(  0., dQil )
      QLTOT =  max(QLTOT+ dQil, 0.)
      QITOT = max(QITOT - dQil, 0.)
      NL  = NL + dNil
      NI   = NI  - dNil

      TE   = TE - (MAPL_ALHS-MAPL_ALHL)*dQil/MAPL_CP

      QCI   = QITOT*(1.0-FQA)
      QAI = QITOT*FQA
      QCL   = QLTOT*(1.0-FQA)
      QAL = QLTOT*FQA

   end subroutine meltfrz_inst2M

      subroutine FIX_NEGATIVE_PRECIP(QRAIN, QSNOW, QGRAUPEL)
          real, dimension(:,:,:), intent(inout) :: QRAIN, QSNOW, QGRAUPEL

          WHERE (QRAIN < QPMIN)
            QRAIN = 0.0
          END WHERE

          WHERE (QSNOW < QPMIN)
            QSNOW = 0.0
          END WHERE

          WHERE (QGRAUPEL < QPMIN)
            QGRAUPEL = 0.0
          END WHERE

    end subroutine FIX_NEGATIVE_PRECIP

    subroutine REDISTRIBUTE_CLOUDS_SCALAR(CF, QL, QI, CLCN, CLLS, QLCN, QLLS, QICN, QILS, QV, TE)
      real, intent(inout) :: CF, QL, QI, CLCN, CLLS, QLCN, QLLS, QICN, QILS, QV, TE
      
      real :: QL_old, QI_old, CF_old
      real :: f_cn
      real, parameter :: epsilon = 1.0e-15

      ! ---------------------------------------------------------
      ! 1. Liquid Growth vs. Decay Redistribution
      ! ---------------------------------------------------------
      QL_old = QLCN + QLLS
      if (QL < QL_old) then
        ! DECAY: Microphysics consumed liquid. Reduce proportionally.
        if (QL_old > epsilon) then
          f_cn = QLCN / QL_old
          QLCN = QL * f_cn
          QLLS = QL * (1.0 - f_cn)
        else
          QLCN = 0.0
          QLLS = 0.0
        endif
      else
        ! GROWTH: Microphysics created new liquid. All new mass is Large-Scale.
        ! QLCN remains unchanged
        QLLS = QL - QLCN
      endif

      ! ---------------------------------------------------------
      ! 2. Ice Growth vs. Decay Redistribution
      ! ---------------------------------------------------------
      QI_old = QICN + QILS
      if (QI < QI_old) then
        ! DECAY: Reduce proportionally
        if (QI_old > epsilon) then
          f_cn = QICN / QI_old
          QICN = QI * f_cn
          QILS = QI * (1.0 - f_cn)
        else
          QICN = 0.0
          QILS = 0.0
        endif
      else
        ! GROWTH: All new ice is Large-Scale
        ! QICN remains unchanged
        QILS = QI - QICN
      endif

      ! ---------------------------------------------------------
      ! 3. Cloud Fraction Growth vs. Decay Redistribution
      ! ---------------------------------------------------------
      ! Using Maximum-Random Overlap: CF = CLCN + CLLS - (CLCN*CLLS)
      ! We assume grid-scale microphysics primarily changes the Large-Scale cloud (CLLS).
      
      if (CF <= 0.0) then
         CLCN = 0.0
         CLLS = 0.0
      else
         ! If the new total CF is smaller than the convective core, the core must shrink
         if (CF < CLCN) then
            CLCN = CF
            CLLS = 0.0
         else
            ! Otherwise, CLCN remains rigid, and we back-calculate the new CLLS
            ! required to achieve the total CF using the overlap formula.
            if (CLCN < 1.0) then
               CLLS = (CF - CLCN) / (1.0 - CLCN)
            else
               CLLS = 0.0
            endif
         endif
      endif
      
      ! Defensively bound the fractions
      CLCN = MAX(0.0, MIN(CLCN, 1.0))
      CLLS = MAX(0.0, MIN(CLLS, 1.0))

      ! ---------------------------------------------------------
      ! 4. Clean up: Evaporate/Sublimate if clouds are completely gone
      ! ---------------------------------------------------------
      if ( (CLLS <= 0.0) .and. (QLLS+QILS > 0.0) ) then
        QV = QV + QLLS + QILS
        TE = TE - (alhlbcp)*QLLS - (alhsbcp)*QILS
        ! MUST update the totals to maintain mass conservation!
        QL = max(0.0, QL - QLLS) 
        QI = max(0.0, QI - QILS)
        CLLS = 0.0
        QLLS = 0.0
        QILS = 0.0
      endif

      if ( (CLCN <= 0.0) .and. (QLCN+QICN > 0.0) ) then
        QV = QV + QLCN + QICN
        TE = TE - (alhlbcp)*QLCN - (alhsbcp)*QICN
        ! MUST update the totals to maintain mass conservation!
        QL = max(0.0, QL - QLCN)
        QI = max(0.0, QI - QICN)
        CLCN = 0.0
        QLCN = 0.0
        QICN = 0.0
      endif

   end subroutine REDISTRIBUTE_CLOUDS_SCALAR

   subroutine REDISTRIBUTE_CLOUDS(CF, QL, QI, CLCN, CLLS, QLCN, QLLS, QICN, QILS, QV, TE)
      real, dimension(:,:,:), intent(inout) :: CF, QL, QI, CLCN, CLLS, QLCN, QLLS, QICN, QILS, QV, TE

      ! Liquid
      QLLS = QLLS + (QL - (QLCN+QLLS))
      WHERE (QLLS < 0.0)
        QLCN = max(0.0,QLCN + QLLS)
        QLLS = 0.0
      END WHERE

      ! Ice
      QILS = QILS + (QI - (QICN+QILS))
      WHERE (QILS < 0.0)
        QICN = max(0.0,QICN + QILS)
        QILS = 0.0
      END WHERE

      ! Cloud
      CLLS = min(1.0,CLLS + (CF - (CLCN+CLLS)))
      WHERE (CLLS < 0.0)
        CLCN = max(0.0,min(1.0,CLCN + CLLS))
        CLLS = 0.0
      END WHERE

      ! Evaporate/Sublimate liquid/ice where clouds are gone
      WHERE ( (CLLS == 0.0) .AND. (QLLS+QILS > 0.0) )
        QV = QV + QLLS + QILS
        TE = TE - (alhlbcp)*QLLS - (alhsbcp)*QILS
        CLLS = 0.
        QLLS = 0.
        QILS = 0.
      END WHERE
      WHERE ( (CLCN == 0.0) .AND. (QLCN+QICN > 0.0) )
        QV = QV + QLCN + QICN
        TE = TE - (alhlbcp)*QLCN - (alhsbcp)*QICN
        CLCN = 0.
        QLCN = 0.
        QICN = 0.
      END WHERE

   end subroutine REDISTRIBUTE_CLOUDS

 subroutine cs_interpolator(is, ie, js, je, km, qin, zout, wz, qout, qmin)
 integer,  intent(in):: is, ie, js, je, km
 real, intent(in):: zout, qmin
 real, intent(in):: qin(is:ie,js:je,km)
 real, intent(in):: wz(is:ie,js:je,km+1)
 real, intent(out):: qout(is:ie,js:je)
! local:
 real:: qe(is:ie,km+1)
 real, dimension(is:ie,km):: q2, dz
 real:: s0, a6
 integer:: i,j,k

 do j=js,je

   do i=is,ie
      do k=1,km
         dz(i,k) = wz(i,j,k) - wz(i,j,k+1)
         q2(i,k) = qin(i,j,k)
      enddo
   enddo

   call cs_prof(q2, dz, qe, km, is, ie, 1)

   do i=is,ie
      if( zout >= wz(i,j,1) ) then
! Higher than the top:
          qout(i,j) = qe(i,1)
      elseif ( zout <= wz(i,j,km+1) ) then
          qout(i,j) = qe(i,km+1)
      else
          do k=1,km
             if ( zout<=wz(i,j,k) .and. zout >= wz(i,j,k+1) ) then
! PPM distribution: f(s) = AL + s*[(AR-AL) + A6*(1-s)]         ( 0 <= s <= 1 )
                  a6 = 3.*(2.*q2(i,k) - (qe(i,k)+qe(i,k+1)))
                  s0 = (wz(i,j,k)-zout) / dz(i,k)
                  qout(i,j) = qe(i,k) + s0*(qe(i,k+1)-qe(i,k)+a6*(1.-s0))
                  go to 500
             endif
          enddo
      endif
500   qout(i,j) = max(qmin, qout(i,j))
   enddo
 enddo

! Send_data here

 end subroutine cs_interpolator

 subroutine cs_prof(q2, delp, q, km, i1, i2, iv)
! Latest: Dec 2015 S.-J. Lin, NOAA/GFDL
 integer, intent(in):: i1, i2, km
 integer, intent(in):: iv
 real, intent(in)   :: q2(i1:i2,km)
 real, intent(in)   :: delp(i1:i2,km)     ! layer pressure thickness
 real, intent(out):: q(i1:i2,km+1)
!-----------------------------------------------------------------------
 real  gam(i1:i2,km)
 real   d4(i1:i2)
 real   bet, a_bot, grat
 integer i, k

  do i=i1,i2
         grat = delp(i,2) / delp(i,1)   ! grid ratio
          bet = grat*(grat+0.5)
       q(i,1) = ( (grat+grat)*(grat+1.)*q2(i,1) + q2(i,2) ) / bet
     gam(i,1) = ( 1. + grat*(grat+1.5) ) / bet
  enddo

  do k=2,km
     do i=i1,i2
           d4(i) = delp(i,k-1) / delp(i,k)
             bet =  2. + d4(i) + d4(i) - gam(i,k-1)
          q(i,k) = ( 3.*(q2(i,k-1)+d4(i)*q2(i,k)) - q(i,k-1) )/bet
        gam(i,k) = d4(i) / bet
     enddo
  enddo

  do i=i1,i2
         a_bot = 1. + d4(i)*(d4(i)+1.5)
     q(i,km+1) = (2.*d4(i)*(d4(i)+1.)*q2(i,km)+q2(i,km-1)-a_bot*q(i,km))  &
               / ( d4(i)*(d4(i)+0.5) - a_bot*gam(i,km) )
  enddo

  do k=km,1,-1
     do i=i1,i2
        q(i,k) = q(i,k) - gam(i,k)*q(i,k+1)
     enddo
  enddo

! Apply *large-scale* constraints
  do i=i1,i2
     q(i,2) = min( q(i,2), max(q2(i,1), q2(i,2)) )
     q(i,2) = max( q(i,2), min(q2(i,1), q2(i,2)) )
  enddo

  do k=2,km
     do i=i1,i2
        gam(i,k) = q2(i,k) - q2(i,k-1)
     enddo
  enddo

! Interior:
  do k=3,km-1
     do i=i1,i2
        if ( gam(i,k-1)*gam(i,k+1)>0. ) then
! Apply large-scale constraint to ALL fields if not local max/min
             q(i,k) = min( q(i,k), max(q2(i,k-1),q2(i,k)) )
             q(i,k) = max( q(i,k), min(q2(i,k-1),q2(i,k)) )
        else
          if ( gam(i,k-1) > 0. ) then
! There exists a local max
               q(i,k) = max(q(i,k), min(q2(i,k-1),q2(i,k)))
          else
! There exists a local min
               q(i,k) = min(q(i,k), max(q2(i,k-1),q2(i,k)))
               if ( iv==0 ) q(i,k) = max(0., q(i,k))
          endif
        endif
     enddo
  enddo

! Bottom:
  do i=i1,i2
     q(i,km) = min( q(i,km), max(q2(i,km-1), q2(i,km)) )
     q(i,km) = max( q(i,km), min(q2(i,km-1), q2(i,km)) )
  enddo

 end subroutine cs_prof

   integer function FIND_KLID (plid, ple, rc)  RESULT(klid)

! !USES:
   implicit NONE

! !INPUT PARAMETERS:
   real, intent(in)     :: plid ! pressure lid [hPa]
   real, dimension(:,:,:), intent(in) :: ple  ! air pressure [Pa]

! !OUTPUT PARAMETERS:
   integer, intent(out) :: rc ! return code; 0 - all is good
!                                            1 - bad

! !DESCRIPTION: Finds corresponding vertical index for defined pressure lid
!
! !REVISION HISTORY:
!
! 25Aug2020 E.Sherman - Written
!
! !Local Variables
   integer :: k, j, i
   real :: plid_, diff, refDiff
   real, allocatable, dimension(:) :: pres  ! pressure at each model level [Pa]

!EOP
!----------------------------------------------------------------------------------
!  Begin...
   klid = 1
   rc = 0

!  convert from hPa to Pa
   plid_ = plid*100.0

   allocate(pres(ubound(ple,3)))

!  find pressure at each model level
   do k = 1, ubound(ple,3)
      pres(k) = ple(1,1,k)
   end do

!  find smallest absolute difference between plid and average pressure at each model level
   refDiff = 150000.0
   do k = 1, ubound(ple,3)
      diff = abs(pres(k) - plid_)
      if (diff < refDiff) then
         klid = k
         refDiff = diff
      end if
   end do

!  Check to make sure that all pressures at (i,j) were the same
   do j = 1, ubound(ple,2)
      do i = 1, ubound(ple,1)
         if (pres(klid) /= ple(i,j,klid)) then
            rc = 1
            return
         end if
      end do
   end do

   end function FIND_KLID

!  (C) Copr. 1986-92 Numerical Recipes Software 2.02
!+---+-----------------------------------------------------------------+
      REAL FUNCTION WGAMMA(y)
      IMPLICIT NONE
      REAL, INTENT(IN):: y
      WGAMMA = EXP(GAMMLN(y))
      END FUNCTION WGAMMA

!! Returns the value ln(gamma(xx)) for xx > 0.
      REAL FUNCTION GAMMLN(XX)
!     --- RETURNS THE VALUE LN(GAMMA(XX)) FOR XX > 0.
      IMPLICIT NONE
      REAL, INTENT(IN):: XX
      DOUBLE PRECISION, PARAMETER:: STP = 2.5066282746310005D0
      DOUBLE PRECISION, DIMENSION(6), PARAMETER:: &
               COF = (/76.18009172947146D0, -86.50532032941677D0, &
                       24.01409824083091D0, -1.231739572450155D0, &
                      .1208650973866179D-2, -.5395239384953D-5/)
      DOUBLE PRECISION:: SER,TMP,X,Y
      INTEGER:: J
      X=XX
      Y=X
      TMP=X+5.5D0
      TMP=(X+0.5D0)*LOG(TMP)-TMP
      SER=1.000000000190015D0
      DO 11 J=1,6
        Y=Y+1.D0
        SER=SER+COF(J)/Y
11    CONTINUE
      GAMMLN=TMP+LOG(STP*SER/X)
      END FUNCTION GAMMLN
!  (C) Copr. 1986-92 Numerical Recipes Software 2.02

   subroutine init_refl10cm ()

      IMPLICIT NONE

      integer :: n

      cre(1) = bm_r + 1.
      cre(2) = mu_r + 1.
      cre(3) = bm_r + mu_r + 1.
      cre(4) = bm_r*2. + mu_r + 1.
      cre(5) = mu_r + bv_r + 1.
      cre(6) = bm_r + mu_r + bv_r + 1.
      cre(7) = bm_r*0.5 + mu_r + bv_r + 1.
      cre(8) = bm_r + mu_r + bv_r + 3.
      cre(9) = mu_r + bv_r + 3.
      cre(10) = mu_r + 2.
      cre(11) = 0.5*(bv_r + 5. + 2.*mu_r)
      cre(12) = bm_r*0.5 + mu_r + 1.
      cre(13) = bm_r*2. + mu_r + bv_r + 1.
      do n = 1, 13
         crg(n) = WGAMMA(cre(n))
      enddo
      obmr = 1./bm_r
      ore1 = 1./cre(1)
      org1 = 1./crg(1)
      org2 = 1./crg(2)
      org3 = 1./crg(3)

      cse(1) = bm_s + 1.
      cse(2) = bm_s + 2.
      cse(3) = bm_s*2.
      cse(4) = bm_s + bv_s + 1.
      cse(5) = bm_s*2. + bv_s + 1.
      cse(6) = bm_s*2. + 1.
      cse(7) = bm_s + mu_s + 1.
      cse(8) = bm_s + mu_s + 2.
      cse(9) = bm_s + mu_s + 3.
      cse(10) = bm_s + mu_s + bv_s + 1.
      cse(11) = bm_s*2. + mu_s + bv_s + 1.
      cse(12) = bm_s*2. + mu_s + 1.
      cse(13) = bv_s + 2.
      cse(14) = bm_s + bv_s
      cse(15) = mu_s + 1.
      cse(16) = 1.0 + (1.0 + bv_s)/2.
      cse(17) = cse(16) + mu_s + 1.
      cse(18) = bv_s + mu_s + 3.
      do n = 1, 18
         csg(n) = WGAMMA(cse(n))
      enddo
      oams = 1./am_s
      obms = 1./bm_s
      ocms = oams**obms

      cge(1) = bm_g + 1.
      cge(2) = mu_g + 1.
      cge(3) = bm_g + mu_g + 1.
      cge(4) = bm_g*2. + mu_g + 1.
      cge(5) = bm_g*2. + mu_g + bv_g + 1.
      cge(6) = bm_g + mu_g + bv_g + 1.
      cge(7) = bm_g + mu_g + bv_g + 2.
      cge(8) = bm_g + mu_g + bv_g + 3.
      cge(9) = mu_g + bv_g + 3.
      cge(10) = mu_g + 2.
      cge(11) = 0.5*(bv_g + 5. + 2.*mu_g)
      cge(12) = 0.5*(bv_g + 5.) + mu_g
      do n = 1, 12
         cgg(n) = WGAMMA(cge(n))
      enddo
      oamg = 1./am_g
      obmg = 1./bm_g
      ocmg = oamg**obmg
      oge1 = 1./cge(1)
      ogg1 = 1./cgg(1)
      ogg2 = 1./cgg(2)
      ogg3 = 1./cgg(3)

      r2o7 = 2./7.
      lam_r000 = am_g*cgg(1)
      lam_r001 = (cgg(3)*ogg2*ogg1)**obmg

!>  - Call radar_init() to initialize various constants for computing radar reflectivity
      xam_r = am_r
      xbm_r = bm_r
      xmu_r = mu_r
      xam_s = am_s
      xbm_s = bm_s
      xmu_s = mu_s
      xam_g = am_g
      xbm_g = bm_g
      xmu_g = mu_g
      call radar_init

      sa3_cse1 = sa(3)*cse(1)
      sa4_cse1 = sa(4)*cse(1)
      sa6_cse1 = sa(6)*cse(1)*cse(1)
      sa7_cse1 = sa(7)*cse(1)
      sa8_cse1 = sa(8)*cse(1)*cse(1)
      sa10_cse1 = sa(10)*cse(1)*cse(1)*cse(1)

      sb3_cse1 = sb(3)*cse(1)
      sb4_cse1 = sb(4)*cse(1)
      sb6_cse1 = sb(6)*cse(1)*cse(1)
      sb7_cse1 = sb(7)*cse(1)
      sb8_cse1 = sb(8)*cse(1)*cse(1)
      sb10_cse1 = sb(10)*cse(1)*cse(1)*cse(1)

      sa3_cse3 = sa(3)*cse(3)
      sa4_cse3 = sa(4)*cse(3)
      sa6_cse3 = sa(6)*cse(3)*cse(3)
      sa7_cse3 = sa(7)*cse(3)
      sa8_cse3 = sa(8)*cse(3)*cse(3)
      sa10_cse3 = sa(10)*cse(3)*cse(3)*cse(3)

      sb3_cse3 = sb(3)*cse(3)
      sb4_cse3 = sb(4)*cse(3)
      sb6_cse3 = sb(6)*cse(3)*cse(3)
      sb7_cse3 = sb(7)*cse(3)
      sb8_cse3 = sb(8)*cse(3)*cse(3)
      sb10_cse3 = sb(10)*cse(3)*cse(3)*cse(3)

   end subroutine init_refl10cm

!+---+-----------------------------------------------------------------+
!>\ingroup aathompson
!! Compute radar reflectivity assuming 10 cm wavelength radar and using
!! Rayleigh approximation.  Only complication is melted snow/graupel
!! which we treat as water-coated ice spheres and use Uli Blahak's
!! library of routines.  The meltwater fraction is simply the amount
!! of frozen species remaining from what initially existed at the
!! melting level interface.

      subroutine calc_refl10cm (qv1d, qr1d, nr1d, qs1d, qg1d, &
               t1d, p1d, dBZ, rand1, kts, kte, ii, jj, &
               vt_dBZ, first_time_step, ktopin, kbotin)

      IMPLICIT NONE

!..Sub arguments
      INTEGER, INTENT(IN):: kts, kte, ii, jj
      REAL, INTENT(IN):: rand1
      REAL, DIMENSION(kts:kte), INTENT(IN)::                            &
                          qv1d, qr1d, nr1d, qs1d, qg1d, t1d, p1d
      REAL, DIMENSION(kts:kte), INTENT(INOUT):: dBZ
      REAL, DIMENSION(kts:kte), OPTIONAL, INTENT(INOUT):: vt_dBZ
      LOGICAL, OPTIONAL, INTENT(IN) :: first_time_step
      INTEGER, OPTIONAL, INTENT(IN) :: ktopin, kbotin

!..Local variables
      LOGICAL :: do_vt_dBZ
      REAL, DIMENSION(kts:kte):: temp, pres, qv, rho, rhof
      REAL, DIMENSION(kts:kte):: rr, nr, rs, rg

      DOUBLE PRECISION, DIMENSION(kts:kte):: ilamr, ilamg, N0_r, N0_g
      REAL, DIMENSION(kts:kte):: mvd_r
      REAL, DIMENSION(kts:kte):: smob, smo2, smoc, smoz
      REAL:: oM3, M0, Mrat, slam1, slam2, xDs
      REAL:: ils1, ils2, t1_vts, t2_vts, t3_vts, t4_vts
      REAL:: vtr_dbz_wt, vts_dbz_wt, vtg_dbz_wt

      REAL, DIMENSION(kts:kte):: ze_rain, ze_snow, ze_graupel

      DOUBLE PRECISION:: N0_exp, N0_min, lam_exp, lamr, lamg
      REAL:: a_, b_, loga_, tc0, tc0_2, tc0_3, sa1259, sb1259, SR
      DOUBLE PRECISION:: fmelt_s, fmelt_g

      INTEGER:: i, k, k_0, ktop, kbot, kdwn, n
      LOGICAL:: melti
      REAL:: frland
      LOGICAL, DIMENSION(kts:kte):: L_qr, L_qs, L_qg

      DOUBLE PRECISION:: cback, x, eta, f_d
      REAL:: xslw1, ygra1, zans1

      REAL, PARAMETER:: R  = MAPL_RGAS
      REAL, PARAMETER:: PI = MAPL_PI
      REAL, PARAMETER:: R1 = 1.E-12
      REAL, PARAMETER:: R2 = 1.E-6

      LOGICAL:: allow_wet_snow
      LOGICAL:: allow_wet_graupel

!+---+
      if (present(ktopin) .and. present(kbotin)) then
         ktop=ktopin
         kbot=kbotin
         if (ktop < kbot) then
           kdwn= 1
         else
           kdwn=-1
         endif
      else
         ktop=kte
         kbot=kts
         kdwn=-1
      endif

      if (present(vt_dBZ) .and. present(first_time_step)) then
         do_vt_dBZ = .true.
         if (first_time_step) then
!           no bright banding, to be consistent with hydrometeor retrieval in GSI
            allow_wet_snow = .false.
         else
            allow_wet_snow = refl10cm_allow_wet_snow
         endif
         allow_wet_graupel = refl10cm_allow_wet_graupel
      else
         do_vt_dBZ = .false.
         allow_wet_snow = refl10cm_allow_wet_snow
         allow_wet_graupel = refl10cm_allow_wet_graupel
      endif
      melti = (allow_wet_snow .or. allow_wet_graupel)

      do k = kts, kte
         dBZ(k) = -35.0
      enddo

!+---+-----------------------------------------------------------------+
!..Put column of data into local arrays.
!+---+-----------------------------------------------------------------+
      do k = kts, kte
         temp(k) = t1d(k)
         qv(k) = MAX(1.E-10, qv1d(k))
         pres(k) = p1d(k)
         rho(k) = 0.622*pres(k)/(R*temp(k)*(qv(k)+0.622))
         rhof(k) = SQRT(RHO_NOT/rho(k))
         if (qr1d(k) .gt. R2) then
            rr(k) = qr1d(k)*rho(k)
            nr(k) = MAX(R2, nr1d(k)*rho(k))
            lamr = (am_r*crg(3)*org2*nr(k)/rr(k))**obmr
            ilamr(k) = 1./lamr
            N0_r(k) = nr(k)*org2*lamr**cre(2)
            mvd_r(k) = (3.0 + mu_r + 0.672) * ilamr(k)
            L_qr(k) = .true.
         else
            rr(k) = R1
            nr(k) = R1
            mvd_r(k) = 50.E-6
            L_qr(k) = .false.
         endif
         if (qs1d(k) .gt. R2) then
            rs(k) = qs1d(k)*rho(k)
            L_qs(k) = .true.
         else
            rs(k) = R1
            L_qs(k) = .false.
         endif
         if (qg1d(k) .gt. R2) then
            rg(k) = qg1d(k)*rho(k)
            L_qg(k) = .true.
         else
            rg(k) = R1
            L_qg(k) = .false.
         endif
      enddo

!+---+-----------------------------------------------------------------+
!..Calculate y-intercept, slope, and useful moments for snow.
!+---+-----------------------------------------------------------------+
      do k = kts, kte
         smo2(k) = 0.
         smob(k) = 0.
         smoc(k) = 0.
         smoz(k) = 0.
      enddo
      if (ANY(L_qs .eqv. .true.)) then
      do k = kts, kte
         if (.not. L_qs(k)) CYCLE
         tc0 = MIN(-0.1, temp(k)-273.15)
         tc0_2 = tc0*tc0
         tc0_3 = tc0*tc0_2
         smob(k) = rs(k)*oams

         sa1259 = sa(1) + sa(2)*tc0 + sa(5)*tc0_2 + sa(9)*tc0_3
         sb1259 = sb(1) + sb(2)*tc0 + sb(5)*tc0_2 + sb(9)*tc0_3

!..All other moments based on reference, 2nd moment.  If bm_s.ne.2,
!.. then we must compute actual 2nd moment and use as reference.
         if (bm_s.gt.(2.0-1.e-3) .and. bm_s.lt.(2.0+1.e-3)) then
            smo2(k) = smob(k)
         else
            loga_ = sa1259 + sa3_bm_s &
     &         + sa4_bm_s*tc0 &
     &         + sa6_bm_s  + sa7_bm_s*tc0_2 &
     &         + sa8_bm_s*tc0 &
     &         + sa10_bm_s
            a_ = 10.0**loga_
            b_ = sb1259 + sb3_bm_s &
     &         + sb4_bm_s*tc0 &
     &         + sb6_bm_s  + sb7_bm_s*tc0_2 &
     &         + sb8_bm_s*tc0 &
     &         + sb10_bm_s
            smo2(k) = (smob(k)/a_)**(1./b_)
         endif

!..Calculate bm_s+1 (th) moment.  Useful for diameter calcs.
         loga_ = sa1259 + sa3_cse1 &
     &         + sa4_cse1*tc0 &
     &         + sa6_cse1  + sa7_cse1*tc0_2 &
     &         + sa8_cse1*tc0 &
     &         + sa10_cse1
         a_ = 10.0**loga_
         b_    = sb1259 + sb3_cse1 &
     &        + sb4_cse1*tc0 &
     &        + sb6_cse1  + sb7_cse1*tc0_2 &
     &        + sb8_cse1*tc0 &
     &        + sb10_cse1
         smoc(k) = a_ * smo2(k)**b_

!..Calculate bm_s*2 (th) moment.  Useful for reflectivity.
         loga_ = sa1259 + sa3_cse3 &
     &         + sa4_cse3*tc0 &
     &         + sa6_cse3  + sa7_cse3*tc0_2 &
     &         + sa8_cse3*tc0 &
     &         + sa10_cse3
         a_ = 10.0**loga_
         b_    = sb1259 + sb3_cse3 &
     &        + sb4_cse3*tc0 &
     &        + sb6_cse3  + sb7_cse3*tc0_2 &
     &        + sb8_cse3*tc0 &
     &        + sb10_cse3
         smoz(k) = a_ * smo2(k)**b_

      enddo
      endif

!+---+-----------------------------------------------------------------+
!..Calculate y-intercept, slope values for graupel.
!+---+-----------------------------------------------------------------+

      if (ANY(L_qg .eqv. .true.)) then
      do k = ktop, kbot, kdwn
         ygra1 = alog10(max(1.E-9, rg(k)))
         zans1 = 3.4 + r2o7*(ygra1+8.) + rand1
         N0_exp = 10.**(zans1)
         N0_exp = MAX(DBLE(gonv_min), MIN(N0_exp, DBLE(gonv_max)))
         lam_exp = (N0_exp*lam_r000/rg(k))**oge1
         lamg = lam_exp * lam_r001
         ilamg(k) = 1./lamg
         N0_g(k) = N0_exp/(cgg(2)*lam_exp) * lamg**cge(2)
      enddo
      endif

!+---+-----------------------------------------------------------------+
!..Locate K-level of start of melting (k_0 is level above).
!+---+-----------------------------------------------------------------+
      k_0 = kbot
      if ( melti ) then
        K_LOOP:do k = ktop+kdwn, kbot, kdwn
          if ((temp(k).gt.273.15) .and. L_qr(k)                         &
     &                            .and. (L_qs(k-kdwn).or.L_qg(k-kdwn)) ) then
             if (kdwn < 0) then
                k_0 = MAX(k-kdwn, k_0)
             else
                k_0 = MIN(k-kdwn, k_0)
             endif
             EXIT K_LOOP
          endif
        enddo K_LOOP
      endif
!+---+-----------------------------------------------------------------+
!..Assume Rayleigh approximation at 10 cm wavelength. Rain (all temps)
!.. and non-water-coated snow and graupel when below freezing are
!.. simple. Integrations of m(D)*m(D)*N(D)*dD.
!+---+-----------------------------------------------------------------+

      do k = kts, kte
         ze_rain(k) = 1.e-22
         ze_snow(k) = 1.e-22
         ze_graupel(k) = 1.e-22
         if (L_qr(k)) ze_rain(k) = N0_r(k)*crg(4)*ilamr(k)**cre(4)
         if (L_qs(k)) ze_snow(k) = am_s_r001*smoz(k)
         if (L_qg(k)) ze_graupel(k) = am_g_r001 * &
     &                                N0_g(k)*cgg(4)*ilamg(k)**cge(4)
      enddo

!+---+-----------------------------------------------------------------+
!..Special case of melting ice (snow/graupel) particles.  Assume the
!.. ice is surrounded by the liquid water.  Fraction of meltwater is
!.. extremely simple based on amount found above the melting level.
!.. Uses code from Uli Blahak (rayleigh_soak_wetgraupel and supporting
!.. routines).
!+---+-----------------------------------------------------------------+

      if (.not. iiwarm .and. melti .and. k_0.ge.2) then
       do k = k_0+kdwn, kbot, kdwn

!..Reflectivity contributed by melting snow
          if (allow_wet_snow .and. L_qs(k) .and. L_qs(k_0) ) then
           SR = MAX(0.01, MIN(1.0 - rs(k)/(rs(k) + rr(k)), 0.99))
           fmelt_s = DBLE(SR*SR)
           eta = 0.d0
           oM3 = 1./smoc(k)
           M0 = (smob(k)*oM3)
           Mrat = smob(k)*M0*M0*M0
           slam1 = M0 * Lam0
           slam2 = M0 * Lam1
           do n = 1, nrbins
              x = am_s * xxDs(n)**bm_s
              call rayleigh_soak_wetgraupel (x, DBLE(ocms), DBLE(obms), &
     &              fmelt_s, melt_outside_s, m_w_0, m_i_0, lamda_radar, &
     &              CBACK, mixingrulestring_s, matrixstring_s,          &
     &              inclusionstring_s, hoststring_s,                    &
     &              hostmatrixstring_s, hostinclusionstring_s)
              f_d = Mrat*(Kap0*DEXP(-slam1*xxDs(n))                     &
     &              + Kap1*(M0*xxDs(n))**mu_s * DEXP(-slam2*xxDs(n)))
              eta = eta + f_d * CBACK * simpson(n) * xdts(n)
           enddo
           ze_snow(k) = SNGL(lamda4 / (pi5 * K_w) * eta)
          endif

!..Reflectivity contributed by melting graupel
          if (allow_wet_graupel .and. L_qg(k) .and. L_qg(k_0) ) then
           SR = MAX(0.01, MIN(1.0 - rg(k)/(rg(k) + rr(k)), 0.99))
           fmelt_g = DBLE(SR*SR)
           eta = 0.d0
           lamg = 1./ilamg(k)
           do n = 1, nrbins
              x = am_g * xxDg(n)**bm_g
              call rayleigh_soak_wetgraupel (x, DBLE(ocmg), DBLE(obmg), &
     &              fmelt_g, melt_outside_g, m_w_0, m_i_0, lamda_radar, &
     &              CBACK, mixingrulestring_g, matrixstring_g,          &
     &              inclusionstring_g, hoststring_g,                    &
     &              hostmatrixstring_g, hostinclusionstring_g)
              f_d = N0_g(k)*xxDg(n)**mu_g * DEXP(-lamg*xxDg(n))
              eta = eta + f_d * CBACK * simpson(n) * xdtg(n)
           enddo
           ze_graupel(k) = SNGL(lamda4 / (pi5 * K_w) * eta)
          endif

       enddo
      endif

      do k = ktop, kbot, kdwn
         dBZ(k) = 10.*log10((ze_rain(k)+ze_snow(k)+ze_graupel(k))*1.d18)
      enddo

!..Reflectivity-weighted terminal velocity (snow, rain, graupel, mix).
      if (do_vt_dBZ) then
         do k = ktop, kbot, kdwn
            vt_dBZ(k) = 1.E-3
            if (rs(k).gt.R2) then
             Mrat = smob(k) / smoc(k)
             ils1 = 1./(Mrat*Lam0 + fv_s)
             ils2 = 1./(Mrat*Lam1 + fv_s)
             t1_vts = Kap0*csg(5)*ils1**cse(5)
             t2_vts = Kap1*Mrat**mu_s*csg(11)*ils2**cse(11)
             ils1 = 1./(Mrat*Lam0)
             ils2 = 1./(Mrat*Lam1)
             t3_vts = Kap0*csg(6)*ils1**cse(6)
             t4_vts = Kap1*Mrat**mu_s*csg(12)*ils2**cse(12)
             vts_dbz_wt = rhof(k)*av_s * (t1_vts+t2_vts)/(t3_vts+t4_vts)
             if (temp(k).ge.273.15 .and. temp(k).lt.275.15) then
                vts_dbz_wt = vts_dbz_wt*1.5
             elseif (temp(k).ge.275.15) then
                vts_dbz_wt = vts_dbz_wt*2.0
             endif
            else
             vts_dbz_wt = 1.E-3
            endif

            if (rr(k).gt.R1) then
             lamr = 1./ilamr(k)
             vtr_dbz_wt = rhof(k)*av_r*crg(13)*(lamr+fv_r)**(-cre(13))      &
                        / (crg(4)*lamr**(-cre(4)))
            else
             vtr_dbz_wt = 1.E-3
            endif

            if (rg(k).gt.R2) then
             lamg = 1./ilamg(k)
             vtg_dbz_wt = rhof(k)*av_g*cgg(5)*lamg**(-cge(5))               &
                        / (cgg(4)*lamg**(-cge(4)))
            else
             vtg_dbz_wt = 1.E-3
            endif

            vt_dBZ(k) = (vts_dbz_wt*ze_snow(k) + vtr_dbz_wt*ze_rain(k)      &
                         + vtg_dbz_wt*ze_graupel(k))                        &
                         / (ze_rain(k)+ze_snow(k)+ze_graupel(k))
         enddo
      endif

      end subroutine calc_refl10cm


subroutine neg_adj_external(IM, JM, LM, &
                            QV, QL, QR, QI, QS, QG, &
                            WARNING_LABEL, VM, RC)

  implicit none

  !------------------------------------------------------------------
  ! Arguments
  !------------------------------------------------------------------

  integer, intent(in) :: IM, JM, LM

  real, intent(inout), dimension(IM,JM,LM) :: &
       QV, QL, QR, QI, QS, QG

  character(*), optional, intent(in) :: WARNING_LABEL
  type(ESMF_VM), optional, intent(in) :: VM
  integer, intent(out) :: RC

  !------------------------------------------------------------------
  ! Local variables
  !------------------------------------------------------------------

  integer :: I, J, L
  real    :: dq

  integer :: n_solid_fix
  integer :: n_liquid_fix
  integer :: n_vapor_col

  integer :: RANK, STATUS
  integer :: local_counts(6), global_counts(6)

  RC = 0

  n_solid_fix  = 0
  n_liquid_fix = 0
  n_vapor_col  = 0

  !------------------------------------------------------------------
  ! 1. Local phase borrowing (GFDL neg_adj style)
  !------------------------------------------------------------------

  do L = 1, LM
     do J = 1, JM
        do I = 1, IM

           !-------------------------------
           ! Solid phase adjustments
           !-------------------------------

           if (QI(I,J,L) < 0.0 .and. QS(I,J,L) > 0.0) then
              dq = min(-QI(I,J,L), QS(I,J,L))
              QI(I,J,L) = QI(I,J,L) + dq
              QS(I,J,L) = QS(I,J,L) - dq
              n_solid_fix = n_solid_fix + 1
           endif

           if (QS(I,J,L) < 0.0 .and. QG(I,J,L) > 0.0) then
              dq = min(-QS(I,J,L), QG(I,J,L))
              QS(I,J,L) = QS(I,J,L) + dq
              QG(I,J,L) = QG(I,J,L) - dq
              n_solid_fix = n_solid_fix + 1
           endif

           if (QG(I,J,L) < 0.0 .and. QR(I,J,L) > 0.0) then
              dq = min(-QG(I,J,L), QR(I,J,L))
              QG(I,J,L) = QG(I,J,L) + dq
              QR(I,J,L) = QR(I,J,L) - dq
              n_solid_fix = n_solid_fix + 1
           endif

           !-------------------------------
           ! Liquid phase adjustments
           !-------------------------------

           if (QR(I,J,L) < 0.0 .and. QL(I,J,L) > 0.0) then
              dq = min(-QR(I,J,L), QL(I,J,L))
              QR(I,J,L) = QR(I,J,L) + dq
              QL(I,J,L) = QL(I,J,L) - dq
              n_liquid_fix = n_liquid_fix + 1
           endif

           if (QL(I,J,L) < 0.0 .and. QV(I,J,L) > 0.0) then
              dq = min(-QL(I,J,L), QV(I,J,L))
              QL(I,J,L) = QL(I,J,L) + dq
              QV(I,J,L) = QV(I,J,L) - dq
              n_liquid_fix = n_liquid_fix + 1
           endif

        enddo
     enddo
  enddo

  !------------------------------------------------------------------
  ! 2. Column water vapor borrowing
  !------------------------------------------------------------------

  do J = 1, JM
     do I = 1, IM

        do L = 1, LM - 1
           if (QV(I,J,L) < 0.0) then
              QV(I,J,L+1) = QV(I,J,L+1) + QV(I,J,L)
              QV(I,J,L)   = 0.0
              n_vapor_col = n_vapor_col + 1
           endif
        enddo

        if (QV(I,J,LM) < 0.0 .and. QV(I,J,LM-1) > 0.0) then
           dq = min(-QV(I,J,LM), QV(I,J,LM-1))
           QV(I,J,LM-1) = QV(I,J,LM-1) - dq
           QV(I,J,LM  ) = QV(I,J,LM  ) + dq
           n_vapor_col = n_vapor_col + 1
        endif

     enddo
  enddo

  !------------------------------------------------------------------
  ! 3. Final safety clamp
  !------------------------------------------------------------------

  QV = max(QV, 1.e-15)
  QL = max(QL, 0.0)
  QR = max(QR, 0.0)
  QI = max(QI, 0.0)
  QS = max(QS, 0.0)
  QG = max(QG, 0.0)

  !------------------------------------------------------------------
  ! 4. Parallel-safe reporting
  !------------------------------------------------------------------

  if (present(WARNING_LABEL) .and. present(VM)) then

    ! local_counts = [ solid_fix, solid_total,
    !                  liquid_fix, liquid_total,
    !                  vapor_fix, vapor_total ]

    local_counts(1) = n_solid_fix
    local_counts(2) = IM * JM * LM

    local_counts(3) = n_liquid_fix
    local_counts(4) = IM * JM * LM

    local_counts(5) = n_vapor_col
    local_counts(6) = IM * JM

    call ESMF_VMGet(VM, localPet=RANK, rc=STATUS)
    VERIFY_(STATUS)

    call ESMF_VMAllReduce(VM, sendData=local_counts, recvData=global_counts, &
                          count=6, reduceflag=ESMF_REDUCE_SUM, rc=STATUS)
    VERIFY_(STATUS)

    if (RANK == 0) then

      if (global_counts(1) > 0 .and. global_counts(2) > 0) then
        write(*,'(A,A,A,2X,A,I0,A,I0,A,F5.1,A)') &
          'WARNING: Negative values filled in ', trim(WARNING_LABEL), ':', &
          'Solid  Count: ', global_counts(1), '/', global_counts(2), ' (', &
          real(global_counts(1))/real(global_counts(2))*100.0, '%)'
      endif

      if (global_counts(3) > 0 .and. global_counts(4) > 0) then
        write(*,'(A,A,A,2X,A,I0,A,I0,A,F5.1,A)') &
          'WARNING: Negative values filled in ', trim(WARNING_LABEL), ':', &
          'Liquid Count: ', global_counts(3), '/', global_counts(4), ' (', &
          real(global_counts(3))/real(global_counts(4))*100.0, '%)'
      endif

      if (global_counts(5) > 0 .and. global_counts(6) > 0) then
        write(*,'(A,A,A,2X,A,I0,A,I0,A,F5.1,A)') &
          'WARNING: Negative values filled in ', trim(WARNING_LABEL), ':', &
          'Vapor  Count: ', global_counts(5), '/', global_counts(6), ' (', &
          real(global_counts(5))/real(global_counts(6))*100.0, '%)'
      endif

    endif

  endif

end subroutine neg_adj_external

real function get_fac_eis (eis, SRF_TYPE)
    real, intent(in) :: eis, SRF_TYPE
    if (eis >= 10.0) then
       ! Very stable regime
       get_fac_eis = 1.0
    elseif (eis <= 0.0) then
       ! Very unstable regime
       get_fac_eis = 0.0
    else
       ! Smooth function from 0 to 1
       if (KROK_PL .or. LUGH_PL) then
          get_fac_eis = SQRT(eis / 10.0)
       else
          get_fac_eis = (eis / 10.0)**2
       endif
    endif
end function get_fac_eis

subroutine compute_sgs_vvel(IM,JM,LM,ZLE0,W,BYNCY, &
                            SGS_VVEL_DP,SGS_VVEL_MD,SGS_VVEL_SH)

implicit none

integer, intent(in) :: IM,JM,LM
real, intent(in) :: ZLE0(IM,JM,0:LM)
real, intent(in) :: W(IM,JM,LM)
real, intent(in) :: BYNCY(IM,JM,LM)

real, intent(out) :: SGS_VVEL_DP(IM,JM,LM)
real, intent(out) :: SGS_VVEL_MD(IM,JM,LM)
real, intent(out) :: SGS_VVEL_SH(IM,JM,LM)

integer :: i,j,k
real :: dz,B
real :: Ldeep,Lmid,Lshal
real :: wsgs,weff
real, parameter :: wmin = 0.1

do j=1,JM
do i=1,IM
do k=1,LM

   dz = ZLE0(i,j,k) - ZLE0(i,j,k-1)
   B  = max(BYNCY(i,j,k),0.0)

   ! Mixing lengths
   Ldeep = min(1000.0,max(200.0,2.0*dz))
   Lmid  = min(600.0 ,max(150.0,1.5*dz))
   Lshal = min(300.0 ,max(75.0 ,1.0*dz))

   ! Deep
   wsgs = sqrt(2.0*B*Ldeep)
   weff = sqrt(W(i,j,k)**2 + wsgs**2)
   SGS_VVEL_DP(i,j,k) = max(weff,wmin)

   ! Congestus
   wsgs = sqrt(2.0*B*Lmid)
   weff = sqrt(W(i,j,k)**2 + wsgs**2)
   SGS_VVEL_MD(i,j,k) = max(weff,wmin)

   ! Shallow
   wsgs = sqrt(2.0*B*Lshal)
   weff = sqrt(W(i,j,k)**2 + wsgs**2)
   SGS_VVEL_SH(i,j,k) = max(weff,wmin)

enddo
enddo
enddo

end subroutine compute_sgs_vvel


!*************************************************************
! Error function wrapper.
!
! Uses intrinsic erf when available and enabled at compile time:
!   add -DHAVE_INTRINSIC_ERF to CPP/FPP flags.
!
! Otherwise uses Winitzki-style approximation.
!*************************************************************
real function ERFAPP(x)

  implicit none

  real, intent(in) :: x

#ifdef HAVE_INTRINSIC_ERF

  intrinsic :: erf

  ERFAPP = erf(x)

#else

  real*8 :: xx, arg

  xx = x * x

  arg = xx * (1.27324d0 + 0.147d0 * xx) / &
             (1.0d0     + 0.147d0 * xx)

  ERFAPP = sqrt(max(0.0d0, 1.0d0 - exp(-arg)))

  if (x < 0.0d0) ERFAPP = -ERFAPP

#endif

end function ERFAPP

!=============================================

subroutine hystpdf_2M( &
      DT, ALPHA, PDFSHAPE, CNVFRC, SRF_TYPE, PL, ZL, QV, QLLS, QLCN, &
      QILS, QICN, TE, CLLS, CLCN, NL, NI, WHL, WQT, HL2, QT2, HLQT, W3, &
      W2bar, QT3, HL3, PDF_A, PDFITERS, &
#ifdef PDFDIAG
      PDF_SIGW1, PDF_SIGW2, PDF_W1, PDF_W2, PDF_SIGHL1, PDF_SIGHL2, &
      PDF_HL1, PDF_HL2, PDF_SIGQT1, PDF_SIGQT2, PDF_QT1, PDF_QT2, &
      PDF_RHLQT, PDF_RWHL, PDF_RWQT, &
#endif
      WTHV2, WQC, needs_preexisting, USE_BERGERON, SC_ICE )

   ! --- Arguments ---
   real,    intent(in)    :: DT, ALPHA, PL, ZL, NL, NI, CNVFRC, SRF_TYPE
   integer, intent(in)    :: PDFSHAPE
   real,    intent(in)    :: WHL, WQT, HL2, QT2, HLQT, W3, W2bar, QT3, HL3
   real,    intent(inout) :: TE, QV, QLLS, QILS, CLLS, QLCN, QICN, CLCN, PDF_A
   logical, intent(in)    :: needs_preexisting, USE_BERGERON
   real,    optional, intent(in) :: SC_ICE
   real,    intent(out)   :: WTHV2, WQC, PDFITERS
#ifdef PDFDIAG
   real,    intent(out)   :: PDF_SIGW1, PDF_SIGW2, PDF_W1, PDF_W2, &
                             PDF_SIGHL1, PDF_SIGHL2, PDF_HL1, PDF_HL2, &
                             PDF_SIGQT1, PDF_SIGQT2, PDF_QT1, PDF_QT2, &
                             PDF_RHLQT, PDF_RWHL, PDF_RWQT
#endif

   ! --- Internal variables ---
   real :: inv_env_frac, cf_env, qc_env, qv_env, t_env, qs_env
   real :: qc_old, qv_old, t_old, cf_old, qc_old_0
   real :: qc_ice_env, qt_env, hl_env, dqs, qsx, qsnx, scice, fQi
   real :: qs_sat, qs_thr, dqs_sat, dqs_thr
   real :: qs_ice, dqs_ice

   real :: dq_ice, dq_liq, dq_call, qc_excess, n_fac, nl_v, ni_v
   real :: alhxbcp, sigmaqt1, sigmaqt2
   real :: exner, thv, bastoeps, beta, rwqt, rwhl, rhlqt
   real :: t1, t2, sigt1, sigt2, q1, q2, w1, w2, sigw1, sigw2

   logical :: scice_enabled
   logical :: ice_active
   logical :: use_ice_nucleation_threshold
   logical :: use_ice_pdf_threshold
   logical :: nucleated_this_iter

   integer :: n, nmax
   character*(10) :: Iam = 'Process_Library:hystpdf'


   ! =======================================================================
   ! PHASE 1: Setup and environmental isolation
   ! =======================================================================
   inv_env_frac = 0.0
   if (CLCN < 1.0) inv_env_frac = 1.0 / (1.0 - CLCN)

   cf_env     = CLLS          * inv_env_frac
   qc_env     = (QLLS + QILS) * inv_env_frac
   qc_ice_env = QILS          * inv_env_frac
   t_env      = TE

   ! GEOS_DQSAT expects pressure in hPa.
   dqs    = GEOS_DQSAT(t_env, PL, QSAT=qsx)
   qv_env = (QV - qsx*CLCN) * inv_env_frac

   qt_env = qc_env + qv_env

   ! SC_ICE=1 follows the legacy path exactly.
   scice = 1.0
   if (present(SC_ICE)) scice = min(max(SC_ICE, 1.0), 1.8)

   scice_enabled = scice > 1.0

   ! Resolved environmental ice controls the hysteresis state.
   ! QICN is outside the environmental fraction solved here.
   ice_active = qc_ice_env > QCMIN

   ! =======================================================================
   ! PHASE 2: Precalculate double-Gaussian PDF
   ! =======================================================================
   if (PDFSHAPE == 6) then
      exner = (PL / 1.e3)**MAPL_KAPPA

      call precalc_dblgss( PDF_A, WQT, WHL, t_env, HL2, HL3, QT2, QT3, &
                           W2bar, W3, beta, rwqt, rwhl, rhlqt, t1, t2, &
                           sigt1, sigt2, q1, q2, sigmaqt1, sigmaqt2,   &
                           w1, w2, sigw1, sigw2 )

#ifdef PDFDIAG
      PDF_SIGW1  = sigw1
      PDF_SIGW2  = sigw2
      PDF_W1     = w1
      PDF_W2     = w2
      PDF_SIGHL1 = sigt1
      PDF_SIGHL2 = sigt2
      PDF_HL1    = TE + gravbcp*ZL - alhxbcp*qc_env + t1
      PDF_HL2    = TE + gravbcp*ZL - alhxbcp*qc_env + t2
      PDF_SIGQT1 = sigmaqt1
      PDF_SIGQT2 = sigmaqt2
      PDF_QT1    = qt_env + q1
      PDF_QT2    = qt_env + q2
      PDF_RHLQT  = rhlqt
      PDF_RWHL   = rwhl
      PDF_RWQT   = rwqt
#endif
   end if

   ! =======================================================================
   ! PHASE 3: Iteration to thermodynamic equilibrium
   ! =======================================================================
   nmax = 20

   qc_old_0 = qc_env

   do n = 1, nmax

      qv_old = qv_env
      qc_old = qc_env
      cf_old = cf_env
      t_old  = t_env

      nucleated_this_iter          = .false.
      use_ice_nucleation_threshold = .false.
      use_ice_pdf_threshold        = .false.

      ! Legacy saturation. This remains the default and determines PDF width.
      ! GEOS_DQSAT expects pressure in hPa.
      dqs_sat = GEOS_DQSAT(t_env, PL, QSAT=qs_sat)

      qs_thr  = qs_sat
      dqs_thr = dqs_sat

      ! Activate the ice criterion only below homogeneous freezing and only
      ! when SC_ICE is explicitly greater than one.
      !
      ! Before nucleation:
      !
      !     QT > SC_ICE * QS_ICE
      !
      ! After nucleation or with preexisting resolved ice:
      !
      !     QT > QS_ICE
      !
      if (scice_enabled .and. t_env < THOM) then

         ! GEOS_QsatICE expects pressure in Pa.
         qs_ice = GEOS_QsatICE(t_env, PL*100.0, DQ=dqs_ice)

         use_ice_pdf_threshold = .true.

         if (ice_active) then
            ! Maintenance threshold.
            qs_thr  = qs_ice
            dqs_thr = dqs_ice
         else
            ! Nucleation threshold.
            qs_thr  = scice * qs_ice
            dqs_thr = scice * dqs_ice

            use_ice_nucleation_threshold = .true.
         end if
      end if

      qs_env = qs_thr
      dqs    = dqs_thr

      ! SC_ICE and QS_ICE do not alter the PDF width.
      if (PDFSHAPE < 3) then
         sigmaqt1 = ALPHA * qs_sat
         sigmaqt2 = ALPHA * qs_sat

      elseif (PDFSHAPE == 4) then
         sigmaqt1 = max(ALPHA/sqrt(3.0), 0.001)
      end if

      ! --------------------------------------------------------------------
      ! Diagnose environmental cloud fraction and condensate
      ! --------------------------------------------------------------------
      if (PDFSHAPE < 5) then

         call pdffrac( PDFSHAPE, qt_env, sigmaqt1, sigmaqt2, &
                       qs_env, cf_env )

         call pdfcondensate( PDFSHAPE, qt_env, sigmaqt1, sigmaqt2, &
                             qs_env, qc_env )

      elseif (PDFSHAPE == 5) then

         ! Left internally unchanged.
         fQi     = ice_fraction(t_env, CNVFRC, SRF_TYPE)
         alhxbcp = (1.0-fQi)*alhlbcp + fQi*alhsbcp
         hl_env  = t_env + gravbcp*ZL - alhxbcp*qc_env

         call partition_dblgss( fQi, t_env, qv_env, qc_env, qs_env, 0.0, &
                                ZL, PL*100.0, qt_env, hl_env, WHL, WQT,  &
                                HL2, QT2, HLQT, W3, W2bar, QT3, HL3,    &
                                PDF_A, WTHV2, WQC, cf_env &
#ifdef PDFDIAG
                                , PDF_SIGW1, PDF_SIGW2, PDF_W1, PDF_W2, &
                                PDF_SIGHL1, PDF_SIGHL2, PDF_HL1, PDF_HL2, &
                                PDF_SIGQT1, PDF_SIGQT2, PDF_QT1, PDF_QT2, &
                                PDF_RHLQT, PDF_RWHL, PDF_RWQT
#endif
                              )

      elseif (PDFSHAPE == 6) then

         if (use_ice_pdf_threshold) then

            ! Ice-threshold path:
            !
            ! Evaluate both Gaussian components without the legacy
            ! two-sigma prefilter. The original t1/t2 plume-temperature
            ! perturbations remain active inside partition_dblgss2.

            call partition_dblgss2( exner, PDF_A, beta, rwqt, rwhl, rhlqt, &
                                    t1, t2, sigt1, sigt2, qt_env, q1, q2,  &
                                    sigmaqt1, sigmaqt2, w1, w2, sigw1,    &
                                    sigw2, qs_env, dqs, qc_env, cf_env, WQC )

         else

            ! Exact legacy PDFSHAPE=6 path. This is used when:
            !
            !   * SC_ICE is absent;
            !   * SC_ICE = 1;
            !   * T >= THOM.
            !
            if (qt_env + q2 + 2.0*sigmaqt2 > qs_env) then


               call partition_dblgss2( exner, PDF_A, beta, rwqt, rwhl, &
                                       rhlqt, t1, t2, sigt1, sigt2,    &
                                       qt_env, q1, q2, sigmaqt1,       &
                                       sigmaqt2, w1, w2, sigw1, sigw2, &
                                       qs_env, dqs, qc_env, cf_env, WQC )
            else
               qc_env = 0.0
               cf_env = 0.0
               WQC    = 0.0
            end if
         end if
      end if

      ! --------------------------------------------------------------------
      ! Phase partition and Bergeron processing
      ! --------------------------------------------------------------------
      if (USE_BERGERON) then

         dq_call = qc_env - qc_old

         call WBF_Partition( DT, PL, t_env, qt_env, QILS, QICN, QLLS, &
                             QLCN, CLLS, CLCN, NL, NI, dq_call, fQi,   &
                             CNVFRC, SRF_TYPE, needs_preexisting )
      else
         fQi = ice_fraction(t_env, CNVFRC, SRF_TYPE)
      end if

      ! Once the nucleation threshold is crossed, make ice active and force
      ! another iteration using the unscaled QS_ICE maintenance threshold.
      if (use_ice_nucleation_threshold) then
         if (cf_env > CFMIN .and. qc_env > QCMIN) then
            ice_active          = .true.
            nucleated_this_iter = .true.
         end if
      end if

      ! --------------------------------------------------------------------
      ! Relax condensate update
      ! --------------------------------------------------------------------
      alhxbcp = (1.0-fQi)*alhlbcp + fQi*alhsbcp

      if (PDFSHAPE == 1) then

         qc_env = qc_old + (qc_env-qc_old) / &
              (1.0 - (cf_env*(ALPHA-1.0) - qc_env/qs_env) * &
               dqs*alhxbcp)

      elseif (PDFSHAPE == 2) then

         qc_env = qc_old + 0.5*(qc_env-qc_old) / &
              (1.0 - (cf_env*(ALPHA-1.0) - qc_env/qs_env) * &
               dqs*alhxbcp)

      elseif (PDFSHAPE >= 5) then
         qc_env = qc_old + 0.7*(qc_env-qc_old)
      end if

      ! Update environmental vapor and temperature.
      qv_env = qv_old - (qc_env-qc_old)

      t_env = t_old                                                     &
            + (1.0-fQi)*alhlbcp*(qc_env-qc_old)*(1.0-CLCN)             &
            +       fQi *alhsbcp*(qc_env-qc_old)*(1.0-CLCN)

      PDFITERS = n

      ! Force another iteration immediately after nucleation so the final
      ! condensate does not remain equilibrated at SC_ICE*QS_ICE.
      if (.not. nucleated_this_iter) then
         if (abs(t_env-t_old) < 0.00001) exit
      end if
   end do

   ! -----------------------------------------------------------------------
   ! Double-Gaussian buoyancy flux
   ! -----------------------------------------------------------------------
   if (PDFSHAPE == 6) then
      thv = (t_env/exner) * &
            (1.0 + qv_env*MAPL_H2OMW/MAPL_AIRMW)

      bastoeps = (MAPL_RVAP/MAPL_RGAS) * thv

      WTHV2 = WHL                                                   &
             + (MAPL_H2OMW/MAPL_AIRMW)*thv*WQT                     &
             + (alhxbcp-bastoeps)*WQC
   end if

   ! =======================================================================
   ! PHASE 4: Map environmental state back to the grid box
   ! =======================================================================
   CLLS   = cf_env * (1.0-CLCN)
   qc_env = qc_env * (1.0-CLCN)

   qc_excess = qc_env - (QLLS + QILS)

   if (qc_excess < 0.0) then

      ! Evaporate liquid first, followed by ice.
      dq_liq = max(qc_excess, -QLLS)
      dq_ice = max(qc_excess-dq_liq, -QILS)

   else

      ! Partition new condensate according to the diagnosed ice fraction.
      dq_liq = (1.0-fQi)*qc_excess
      dq_ice =       fQi *qc_excess
   end if

   if (CLLS < CFMIN) then
      dq_ice = -QILS
      dq_liq = -QLLS
   end if

   QILS = QILS + dq_ice
   QLLS = QLLS + dq_liq
   QV   = QV   - (dq_ice+dq_liq)

   TE = TE + alhlbcp*(dq_ice+dq_liq) + alhfbcp*dq_ice

end subroutine hystpdf_2M
   
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!Parititions DQ into ice and liquid. Follows Barahona et al. GMD. 2014
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine WBF_Partition ( &
         dt, pl, t_env, qv, q_ice_ls, q_ice_cn, q_liq_ls, q_liq_cn, &
         cld_frac_ls, cld_frac_cn, n_liq, n_ice, dq_tot, f_ice, &
         cnvfrc, srf_type, needs_preexisting )

      ! --- Arguments ---
      real,    intent(in)  :: dt                   ! Time step (s)
      real,    intent(in)  :: pl                   ! Pressure (hPa/mb)
      real,    intent(in)  :: t_env                ! Environmental temperature (K)
      real,    intent(in)  :: qv                   ! Water vapor specific humidity
      real,    intent(in)  :: q_ice_ls, q_ice_cn   ! Resolved (LS) & Convective (CN) Ice mass
      real,    intent(in)  :: q_liq_ls, q_liq_cn   ! Resolved (LS) & Convective (CN) Liquid mass
      real,    intent(in)  :: cld_frac_ls          ! Resolved cloud fraction
      real,    intent(in)  :: cld_frac_cn          ! Convective cloud fraction
      real,    intent(in)  :: n_liq, n_ice         ! Specific number concentrations (liquid, ice)
      real,    intent(in)  :: dq_tot               ! Total condensate change in this PDF iteration
      real,    intent(out) :: f_ice                ! Fraction of new condensate that is ice (0.0 to 1.0)
      real,    intent(in)  :: cnvfrc               ! Convective fraction diagnostic (CAPE-derived)
      real,    intent(in)  :: srf_type             ! Surface type flag
      logical, intent(in)  :: needs_preexisting    ! Does deposition strictly require existing ice?

      ! --- Internal Variables ---
      real :: q_tot_ice, q_tot_liq, q_tot_mass, f_mass_ice, n_ice_active
      real :: t_celsius, dq_rate
      real :: qv_inc, qs_liq, qs_ice, dq_sat_liq, dq_sat_ice
      real :: diff, den_air, den_ice, lh_corr
      real :: d_crystal, t_eff_inv, aux, dep_rate
      real :: dq_ice_rate, dq_liq_rate

      ! =======================================================================
      ! PHASE 1: Initialization & Temperature Bounds
      ! =======================================================================
      t_celsius = t_env - MAPL_TICE
      dq_rate   = dq_tot / dt       ! Convert total mass change to a rate

      ! Combine resolved and parameterized masses to get a bulk view of the grid box BEFORZE CONDENSATION
      q_tot_ice  = q_ice_ls + q_ice_cn
      q_tot_liq  = q_liq_ls + q_liq_cn
      q_tot_mass = q_tot_ice + q_tot_liq

      ! Calculate active ice crystal number concentration. SHOUD NOT BE DONE
      ! (n_ice is total. We scale it by the liquid mass fraction to estimate 
      !
      !f_mass_ice = 0.0
      !if (q_tot_mass > 0.0) f_mass_ice = q_tot_ice / q_tot_mass
      !n_ice_active = (1.0 - f_mass_ice) * n_ice S



      ! Handle completely glaciated or completely liquid regimes immediately
      if (t_env > MAPL_TICE) then        ! Pure liquid cloud
         f_ice = 0.0
         return
      elseif (t_env < MAPL_TICE-T_HOM) then    ! Pure ice cloud
         f_ice = 1.0
         return
      end if
      
      ! =======================================================================
      ! PHASE 2: Mixed-Phase Regime & Deposition Physics
      ! Calculate how fast water vapor deposits onto existing ice crystals.
      ! =======================================================================
      f_ice = 0.0
      
      ! If no resolved ice exists, check if we are allowed to spontaneously nucleate
      if (q_tot_ice <= 0.0) then
         if (needs_preexisting) then
            ! Explicit microphysics handles nucleation; no deposition growth allowed here
            return
         else
            ! Fall back to temperature-based diagnostic fraction
            f_ice = ice_fraction(t_env, cnvfrc, srf_type)
            return
         end if
      end if

      ! Calculate saturation thresholds
      qs_liq = GEOS_QsatLQU(t_env, pl*100.0, DQ=dq_sat_liq)
      qs_ice = GEOS_QsatICE(t_env, pl*100.0, DQ=dq_sat_ice)
      
      ! Limit available vapor to liquid saturation (droplets cap the vapor pressure)
      qv_inc = min(qv, qs_liq) 

      ! Diffusivity of water vapor in air (Seinfeld and Pandis 2006)
      diff    = (0.211 * 1013.25 / (pl + 0.1)) * (((t_env + 0.1) / MAPL_TICE)**1.94) * 1e-4
      den_air = (pl * 100.0) / (MAPL_RGAS * t_env)
      den_ice = 1000.0 * (0.9167 - 1.75e-4*t_celsius - 5.0e-7*t_celsius*t_celsius) ! (Pruppacher & Klett 1997)
      lh_corr = 1.0 + dq_sat_ice * (MAPL_ALHS / MAPL_CP)

      ! Estimate ice crystal diameter (assumes a monodisperse size distribution) 
      !USE ALL ICE to be more consistent with the MuPhys.  
      if ((n_ice > 1.0) .and. (q_tot_ice > 1.0e-10)) then
         d_crystal = max((q_tot_ice / (n_ice * den_ice * MAPL_PI))**(0.333), 20.0e-6)
      else
         d_crystal = 20.0e-6
      end if

      ! Deposition time scale inverse (1/Tau)
      t_eff_inv = n_ice * den_air * 2.0 * MAPL_PI * diff * d_crystal / lh_corr

      ! Calculate final deposition rate using analytical integration of the relaxation equation
      ! Even though we calculate only LS deposition, ice can grow on any existing icce, including CN, However only use all ice for dep rate time scale.
      dep_rate = 0.0
      if ((t_eff_inv > 0.0) .and. (q_tot_ice > 1.0e-10)) then
         aux      = max(min(dt * t_eff_inv, 20.0), 0.0)
         dep_rate = (qv_inc - qs_ice) * (1.0 - exp(-aux)) / dt
      end if
      
      ! Ice can sublime, but only up to the amount of existing resolved ice
      dep_rate = max(dep_rate, -q_ice_ls / dt) 

      ! =======================================================================
      ! PHASE 3: Condensate Partitioning
      ! Apply the Bergeron-Findeisen process based on the calculated dep_rate
      ! =======================================================================
      dq_ice_rate = 0.0
      dq_liq_rate = 0.0

      if (dq_rate >= 0.0) then  
         ! --- NET CONDENSATION ---
         if (dep_rate > 0.0) then
            ! Ice grows by deposition. It can consume the new condensate (dq_rate) 
            ! PLUS the evaporation of existing resolved liquid (q_liq_ls/dt).
            dq_ice_rate = min(dep_rate, dq_rate + (q_liq_ls / dt))
            dq_liq_rate = dq_rate - dq_ice_rate
         else
            ! Deposition is negative/zero; PDF allows condensation in subsaturated conditions
            dq_liq_rate = dq_rate 
            dq_ice_rate = 0.0
         end if
         
      else
         ! --- NET EVAPORATION ---
         ! Liquid droplets evaporate much faster than ice crystals sublimate.
         ! Therefore, liquid evaporates first, regardless of the deposition calculation.
         dq_liq_rate = max(dq_rate, -q_liq_ls / dt)
         dq_ice_rate = max(dq_rate - dq_liq_rate, -q_ice_ls / dt)
      end if

      ! Calculate the final diagnostic ice fraction for this iteration
      if (dq_rate /= 0.0) then
         f_ice = max(min(dq_ice_rate / dq_rate, 1.0), 0.0)
      end if

   end subroutine WBF_Partition


subroutine Pfreezing( &
      ALPHA, PDFSHAPE, PL, QV, QLLS, QILS, TE, CLCN, &
      WHL, WQT, HL2, QT2, W3, W2bar, QT3, HL3, PDF_A, &
      SICE, PFREEZE, PFREEZE_GRID )

   implicit none

   ! -----------------------------------------------------------------------
   ! Inputs
   ! -----------------------------------------------------------------------
   real,    intent(in) :: ALPHA
   integer, intent(in) :: PDFSHAPE

   ! PL is assumed to be in hPa, consistent with hystpdf_2M.
   real, intent(in) :: PL

   real, intent(in) :: QV
   real, intent(in) :: QLLS
   real, intent(in) :: QILS
   real, intent(in) :: TE
   real, intent(in) :: CLCN

   ! Double-Gaussian PDF moments.
   real, intent(in) :: WHL
   real, intent(in) :: WQT
   real, intent(in) :: HL2
   real, intent(in) :: QT2
   real, intent(in) :: W3
   real, intent(in) :: W2bar
   real, intent(in) :: QT3
   real, intent(in) :: HL3
   real, intent(in) :: PDF_A

   ! Supersaturation threshold relative to ice.
   real, intent(in) :: SICE

   ! -----------------------------------------------------------------------
   ! Outputs
   ! -----------------------------------------------------------------------

   ! Probability conditional on being outside the parameterized cloud:
   !
   !     PFREEZE = P(QT > SICE*QS_ICE | environmental region)
   !
   real, intent(out) :: PFREEZE

   ! Optional probability expressed as a full-grid-box fraction:
   !
   !     PFREEZE_GRID = (1 - CLCN)*PFREEZE
   !
   real, optional, intent(out) :: PFREEZE_GRID

   ! -----------------------------------------------------------------------
   ! Local variables
   ! -----------------------------------------------------------------------
   real :: env_frac
   real :: qv_env
   real :: qc_env
   real :: qt_env

   real :: qs_ref
   real :: qs_ice
   real :: qcrit
   real :: dqs_dummy

   real :: sigmaqt1
   real :: sigmaqt2
   real :: sigma_ln
   real :: mu_ln

   real :: a
   real :: p1
   real :: p2

   ! Double-Gaussian parameters not directly needed by the final probability.
   real :: beta
   real :: rwqt
   real :: rwhl
   real :: rhlqt
   real :: t1
   real :: t2
   real :: sigt1
   real :: sigt2
   real :: q1
   real :: q2
   real :: w1
   real :: w2
   real :: sigw1
   real :: sigw2

   real, parameter :: SQRT_TWO = 1.4142135623730951
   real, parameter :: TINY_SIG = 1.0e-12
   real, parameter :: TINY_QT  = 1.0e-20

   ! -----------------------------------------------------------------------
   ! Initialization
   ! -----------------------------------------------------------------------
   PFREEZE = 0.0

   if (present(PFREEZE_GRID)) then
      PFREEZE_GRID = 0.0
   end if

   ! -----------------------------------------------------------------------
   ! Isolate the environmental region
   ! -----------------------------------------------------------------------
   env_frac = 1.0 - CLCN

   if (env_frac <= TINY_SIG) return

   ! QS_REF defines the reference saturation used for the PDF width and for
   ! estimating the vapor contained inside the parameterized cloud.
   dqs_dummy = GEOS_DQSAT(TE, PL, QSAT=qs_ref)

   ! Saturation specific humidity strictly with respect to ice.
   qs_ice = GEOS_QsatICE(TE, PL*100.0)

   ! Resolved condensate and vapor concentrations within the environmental
   ! portion of the grid box.
   qc_env = (QLLS + QILS) / env_frac
   qv_env = (QV - CLCN*qs_ref) / env_frac

   ! Environmental total water.
   qt_env = qv_env + qc_env

   ! Ice-supersaturation threshold.
   qcrit = SICE * qs_ice

   ! -----------------------------------------------------------------------
   ! Evaluate P(QT > qcrit)
   ! -----------------------------------------------------------------------
   select case (PDFSHAPE)

   case (1)
      ! ================================================================
      ! Uniform/top-hat PDF
      ! ================================================================
      sigmaqt1 = max(ALPHA*qs_ref, 0.0)

      if (sigmaqt1 <= TINY_SIG) then
         if (qt_env > qcrit) PFREEZE = 1.0
      else
         PFREEZE = min(                                      &
              max(qt_env + sigmaqt1 - qcrit, 0.0),           &
              2.0*sigmaqt1 ) / (2.0*sigmaqt1)
      end if

   case (2)
      ! ================================================================
      ! Triangular PDF
      ! ================================================================
      sigmaqt1 = max(ALPHA*qs_ref, 0.0)
      sigmaqt2 = sigmaqt1

      if (max(sigmaqt1, sigmaqt2) <= TINY_SIG) then
         if (qt_env > qcrit) PFREEZE = 1.0
      else
         call pdffrac( PDFSHAPE, qt_env, sigmaqt1, sigmaqt2, &
                       qcrit, PFREEZE )
      end if

   case (3)
      ! ================================================================
      ! Gaussian PDF
      ! ================================================================
      sigmaqt1 = max(ALPHA*qs_ref, 0.0)

      PFREEZE = normal_exceedance( &
           qt_env, sigmaqt1, qcrit )

   case (4)
      ! ================================================================
      ! Lognormal PDF
      !
      ! This assumes QT itself is lognormally distributed and QT_ENV is
      ! its arithmetic mean. The log-space width follows hystpdf_2M.
      ! ================================================================
      sigma_ln = max(ALPHA/sqrt(3.0), 0.001)

      if (qcrit <= 0.0) then
         PFREEZE = 1.0

      elseif (qt_env <= TINY_QT) then
         PFREEZE = 0.0

      else
         mu_ln = log(qt_env) - 0.5*sigma_ln*sigma_ln

         PFREEZE = 0.5*erfc( &
              (log(qcrit) - mu_ln) / (SQRT_TWO*sigma_ln) )
      end if

   case (5, 6)
      ! ================================================================
      ! Double-Gaussian QT PDF
      !
      ! Only the marginal QT distribution is required. Temperature-QT
      ! covariance and saturation adjustment are intentionally excluded
      ! because the requested criterion is simply:
      !
      !                QT > SICE*QS_ICE(TE,PL)
      ! ================================================================
      call precalc_dblgss( &
           PDF_A, WQT, WHL, TE, HL2, HL3, QT2, QT3, W2bar, W3, &
           beta, rwqt, rwhl, rhlqt, t1, t2, sigt1, sigt2,       &
           q1, q2, sigmaqt1, sigmaqt2, w1, w2, sigw1, sigw2 )

      a = min(max(PDF_A, 0.0), 1.0)

      p1 = normal_exceedance( &
           qt_env + q1, sigmaqt1, qcrit )

      if (a > 0.001) then
         p2 = normal_exceedance( &
              qt_env + q2, sigmaqt2, qcrit )
      else
         p2 = p1
      end if

      ! Same weighting convention used by partition_dblgss2.
      PFREEZE = (1.0 - a)*p1 + a*p2

   case default
      ! Unsupported PDF shape.
      PFREEZE = 0.0

   end select

   
   
   ! Protect against roundoff outside the probability interval.
   PFREEZE = min(max(PFREEZE, 0.0), 1.0)

   if (present(PFREEZE_GRID)) then
      PFREEZE_GRID = env_frac*PFREEZE
   end if

contains

   real function normal_exceedance(mean_qt, sigma_qt, threshold) result(prob)

      implicit none

      real, intent(in) :: mean_qt
      real, intent(in) :: sigma_qt
      real, intent(in) :: threshold

      if (sigma_qt > TINY_SIG) then
         prob = 0.5*erfc( &
              (threshold - mean_qt) / (SQRT_TWO*sigma_qt) )
      else
         if (mean_qt > threshold) then
            prob = 1.0
         else
            prob = 0.0
         end if
      end if

   end function normal_exceedance

end subroutine Pfreezing

subroutine ANVIL_EVAP_SUBL3( &
      DT       , &
      A_EFF_L  , &
      A_EFF_I  , &
      F_EXP    , &
      PL       , &
      TE       , &
      QV       , &
      QL       , &
      QI       , &
      F        , &
      NL       , &
      NI       , &
      CNV_FRC  )

   implicit none

   !-------------------------------------------------------------------
   ! Arguments
   !-------------------------------------------------------------------
   real, intent(in   ) :: DT
   real, intent(in   ) :: A_EFF_L
   real, intent(in   ) :: A_EFF_I
   real, intent(in   ) :: F_EXP
   real, intent(in   ) :: PL

   real, intent(inout) :: TE
   real, intent(inout) :: QV
   real, intent(inout) :: QL
   real, intent(inout) :: QI
   real, intent(inout) :: F

   real, intent(in   ) :: NL
   real, intent(in   ) :: NI
   real, intent(in   ) :: CNV_FRC

   !-------------------------------------------------------------------
   ! Local variables
   !-------------------------------------------------------------------
   real :: QSLIQ, QSICE, QSMIX
   real :: ESLIQ, ESICE

   real :: RHLIQ, RHICE
   real :: ENVF, QV_ENV

   real :: QC_OLD, QC_NEW
   real :: FLIQ

   real :: QCM_L, QCM_I
   real :: RADIUS_L, RADIUS_I

   real :: K1_L, K2_L
   real :: K1_I, K2_I

   real :: EVAP_POT, SUBL_POT
   real :: EVAP, SUBL

   real :: DQ_POT
   real :: DQ_MAX
   real :: SCALE

   real :: FRATIO
   real :: FEXP_USE

   real, parameter :: QSMALL = 1.0e-12
   real, parameter :: FSMALL = 1.0e-8

   !===================================================================
   ! Combined evaporation/sublimation of parameterized anvil condensate
   !
   ! Fraction scaling:
   !
   !   Fnew = Fold * (QCnew/QCold)**F_EXP
   !
   ! Therefore:
   !
   !   F_EXP = 0    : F unchanged
   !   F_EXP = 0.5  : weak fraction response
   !   F_EXP = 1    : legacy-like proportional response
   !   F_EXP > 1    : stronger fraction response
   !
   ! Liquid and ice tendencies are diagnosed from the SAME initial
   ! environmental state. This removes the EVAP3 -> SUBL3 ordering
   ! dependence.
   !===================================================================

   QC_OLD = max(QL + QI, 0.0)

   if (QC_OLD <= QSMALL) return
   if (F      <= FSMALL) return
   if (DT     <= 0.0   ) return

   !-------------------------------------------------------------------
   ! Fraction of the grid box outside the parameterized anvil
   !-------------------------------------------------------------------

   ENVF = max(1.0 - F, 0.0)

   ! If essentially the entire grid box is occupied by anvil, there is
   ! no external environment into which condensate can evaporate.
   if (ENVF <= FSMALL) return

   !===================================================================
   ! Saturation values
   !
   ! GEOS_QsatLQU and GEOS_QsatICE expect pressure in Pa.
   !===================================================================

   QSLIQ = GEOS_QsatLQU(TE, PL*100.0)
   QSICE = GEOS_QsatICE(TE, PL*100.0)

   QSLIQ = max(QSLIQ, QSMALL)
   QSICE = max(QSICE, QSMALL)

   !-------------------------------------------------------------------
   ! Condensate-weighted saturation state.
   !
   ! This is used only to separate the mean vapor associated with the
   ! parameterized anvil from the surrounding environment.
   !-------------------------------------------------------------------

   FLIQ = min(max(QL/QC_OLD, 0.0), 1.0)

   QSMIX = FLIQ*QSLIQ + &
           (1.0-FLIQ)*QSICE

   !-------------------------------------------------------------------
   ! Environmental vapor outside the anvil.
   !
   ! Assume the vapor within the parameterized anvil is approximately
   ! saturated at QSMIX.
   !-------------------------------------------------------------------

   QV_ENV = (QV - F*QSMIX) / ENVF
   QV_ENV = max(QV_ENV, 0.0)

   RHLIQ = min(max(QV_ENV/QSLIQ, 0.0), 1.0)
   RHICE = min(max(QV_ENV/QSICE, 0.0), 1.0)

   !===================================================================
   ! Diffusional resistance terms
   !===================================================================

   ESLIQ = 100.0*PL*QSLIQ / &
           (EPSILON + (1.0-EPSILON)*QSLIQ)

   ESICE = 100.0*PL*QSICE / &
           (EPSILON + (1.0-EPSILON)*QSICE)

   !-------------------------------------------------------------------
   ! Liquid
   !-------------------------------------------------------------------

   K1_L = MAPL_ALHL**2 * RHO_W / &
          (K_COND*MAPL_RVAP*TE**2)

   K2_L = MAPL_RVAP*TE*RHO_W / &
          (DIFFU*(1000.0/PL)*ESLIQ)

   !-------------------------------------------------------------------
   ! Ice
   !-------------------------------------------------------------------

   K1_I = MAPL_ALHS**2 * RHO_I / &
          (K_COND*MAPL_RVAP*TE**2)

   K2_I = MAPL_RVAP*TE*RHO_I / &
          (DIFFU*(1000.0/PL)*ESICE)

   !===================================================================
   ! Effective particle radii
   !
   ! F remains fixed while both tendencies are calculated.
   !===================================================================

   if (QL > 0.0) then
      QCM_L = QL/F
   else
      QCM_L = 0.0
   end if

   if (QI > 0.0) then
      QCM_I = QI/F
   else
      QCM_I = 0.0
   end if

   RADIUS_L = LDRADIUS4(PL, TE, QCM_L, NL, NI, 1, CNV_FRC)
   RADIUS_I = LDRADIUS4(PL, TE, QCM_I, NL, NI, 2, CNV_FRC)

   !===================================================================
   ! Potential liquid evaporation
   !===================================================================

   EVAP_POT = 0.0

   if (QL > 0.0 .and. &
       RADIUS_L > 0.0 .and. &
       RHLIQ < 1.0) then

      EVAP_POT = A_EFF_L * QL * DT * (1.0-RHLIQ) / &
                 ((K1_L+K2_L)*RADIUS_L**2)

      EVAP_POT = min(max(EVAP_POT, 0.0), QL)

   end if

   !===================================================================
   ! Potential ice sublimation
   !===================================================================

   SUBL_POT = 0.0

   if (QI > 0.0 .and. &
       RADIUS_I > 0.0 .and. &
       RHICE < 1.0) then

      SUBL_POT = A_EFF_I * QI * DT * (1.0-RHICE) / &
                 ((K1_I+K2_I)*RADIUS_I**2)

      SUBL_POT = min(max(SUBL_POT, 0.0), QI)

   end if

   !===================================================================
   ! Joint environmental vapor-capacity limit
   !
   ! Both liquid evaporation and ice sublimation add vapor to the same
   ! environmental air. Do not independently use the same vapor deficit
   ! twice.
   !
   ! QSMIX provides a simple mixed-phase saturation closure.
   !===================================================================

   DQ_POT = EVAP_POT + SUBL_POT

   DQ_MAX = ENVF * max(QSMIX-QV_ENV, 0.0)

   if (DQ_POT > QSMALL) then
      SCALE = min(1.0, DQ_MAX/DQ_POT)
   else
      SCALE = 0.0
   end if

   EVAP = EVAP_POT*SCALE
   SUBL = SUBL_POT*SCALE

   !===================================================================
   ! Apply tendencies
   !===================================================================

   QL = max(QL-EVAP, 0.0)
   QI = max(QI-SUBL, 0.0)

   QV = QV + EVAP + SUBL

   TE = TE - alhlbcp*EVAP &
           - alhsbcp*SUBL

   !===================================================================
   ! Optional anvil-fraction response
   !
   ! This is deliberately applied ONCE after both phase changes.
   !===================================================================

   QC_NEW = max(QL + QI, 0.0)

   FEXP_USE = max(F_EXP, 0.0)

   if (FEXP_USE > 0.0 .and. QC_OLD > QSMALL) then

      FRATIO = QC_NEW/QC_OLD
      FRATIO = min(max(FRATIO, 0.0), 1.0)

      F = F * FRATIO**FEXP_USE
      F = min(max(F, 0.0), 1.0)

   end if

end subroutine ANVIL_EVAP_SUBL3

!=============================================================================
! NEW SUBROUTINES FOR UPDATED BERGERON / WBF CONDENSATE PARTITIONING
! (Preserves legacy hystpdf and Bergeron_Partition bit-for-bit)
!=============================================================================

  subroutine hystpdf_wbf( &
         DT, ALPHA, PDFSHAPE, CNVFRC, SRF_TYPE, PL, ZL, QV, QLLS, QLCN, &
         QILS, QICN, TE, CLLS, CLCN, NL, NI, WHL, WQT, HL2, QT2, HLQT, W3, &
         W2bar, QT3, HL3, PDF_A, PDFITERS, &
#ifdef PDFDIAG
         PDF_SIGW1, PDF_SIGW2, PDF_W1, PDF_W2, PDF_SIGHL1, PDF_SIGHL2, &
         PDF_HL1, PDF_HL2, PDF_SIGQT1, PDF_SIGQT2, PDF_QT1, PDF_QT2, &
         PDF_RHLQT, PDF_RWHL, PDF_RWQT, &
#endif
         WTHV2, WQC, needs_preexisting, USE_BERGERON, SC_ICE, ITER_METHOD )

      ! --- Arguments ---
      real,    intent(in)    :: DT, ALPHA, PL, ZL, NL, NI, CNVFRC, SRF_TYPE
      integer, intent(in)    :: PDFSHAPE
      real,    intent(in)    :: WHL, WQT, HL2, QT2, HLQT, W3, W2bar, QT3, HL3
      real,    intent(inout) :: TE, QV, QLLS, QILS, CLLS, QLCN, QICN, CLCN, PDF_A
      logical, intent(in)    :: needs_preexisting, USE_BERGERON
      real,    optional, intent(in) :: SC_ICE
      integer, optional, intent(in) :: ITER_METHOD
      real,    intent(out)   :: WTHV2, WQC, PDFITERS
#ifdef PDFDIAG
      real,    intent(out)   :: PDF_SIGW1, PDF_SIGW2, PDF_W1, PDF_W2, &
                                PDF_SIGHL1, PDF_SIGHL2, PDF_HL1, PDF_HL2, &
                                PDF_SIGQT1, PDF_SIGQT2, PDF_QT1, PDF_QT2, &
                                PDF_RHLQT, PDF_RWHL, PDF_RWQT
#endif

      ! --- Internal Variables ---
      ! "env" suffix denotes variables representing the environment 
      ! (the portion of the grid box NOT occupied by parameterized cloud)
      real :: inv_env_frac, cf_env, qc_env, qv_env, t_env, qs_env
      real :: qc_old, qc_env_0, qv_old, t_old, cf_old
      real :: qc_ice_env, qc_liq_env, qt_env, hl_env, dqs, qsx, qsnx, scice, fQi
      real :: dq_ice, dq_liq, dq_call, qc_excess, n_fac, nl_v, ni_v
      real :: alhxbcp, sigmaqt1, sigmaqt2
      real :: exner, thv, bastoeps, beta, rwqt, rwhl, rhlqt, t1, t2, sigt1, sigt2, q1, q2, w1, w2, sigw1, sigw2  
      integer :: n, nmax, itermethod_val
      character*(10) :: Iam = 'Process_Library:hystpdf_wbf'
      real, parameter :: stratiform_cnv_frc = 0.0

      ! --- Secant Method Variables ---
      real :: f_t_env, t_env_old_p, t_env_old, denom

      ! =======================================================================
      ! PHASE 1: Setup & Environmental Isolation
      ! =======================================================================
      
      itermethod_val = 1
      if (present(ITER_METHOD)) itermethod_val = ITER_METHOD
      
      inv_env_frac = 0.0
      if (CLCN < 1.0) inv_env_frac = 1.0 / (1.0 - CLCN)

      cf_env     = CLLS          * inv_env_frac
      qc_env     = (QLLS + QILS) * inv_env_frac
      qc_liq_env = QLLS          * inv_env_frac
      qc_ice_env = QILS          * inv_env_frac
      t_env      = TE

      ! Calculate available environmental water vapor by subtracting vapor 
      ! assumed to be locked inside the parameterized cloud
      dqs    = GEOS_DQSAT(t_env, PL, QSAT=qsx)
      qv_env = (QV - qsx*CLCN) * inv_env_frac

      ! Total environmental water (can be negative due to CN saturation assumptions)
      qt_env = qc_env + qv_env  

      scice = 1.0
      fQi   = ice_fraction(t_env, stratiform_cnv_frc, SRF_TYPE)

      ! =======================================================================
      ! PHASE 2: Pre-calculate Double Gaussian PDF (if applicable)
      ! =======================================================================
      if (PDFSHAPE == 6) then
         exner = (PL / 1e3)**MAPL_KAPPA
         call precalc_dblgss( PDF_A, WQT, WHL, t_env, HL2, HL3, QT2, QT3, W2bar, W3, &
                              beta, rwqt, rwhl, rhlqt, t1, t2, sigt1, sigt2, &
                              q1, q2, sigmaqt1, sigmaqt2, w1, w2, sigw1, sigw2 )
#ifdef PDFDIAG
         alhxbcp    = (1.0 - fQi)*alhlbcp + fQi*alhsbcp
         PDF_SIGW1  = sigw1; PDF_SIGW2 = sigw2; PDF_W1 = w1; PDF_W2 = w2
         PDF_SIGHL1 = sigt1; PDF_SIGHL2 = sigt2
         PDF_HL1    = TE + gravbcp*ZL - alhxbcp*qc_env + t1
         PDF_HL2    = TE + gravbcp*ZL - alhxbcp*qc_env + t2
         PDF_SIGQT1 = sigmaqt1; PDF_SIGQT2 = sigmaqt2
         PDF_QT1    = qt_env + q1; PDF_QT2 = qt_env + q2
         PDF_RHLQT  = rhlqt; PDF_RWHL = rwhl; PDF_RWQT = rwqt
#endif
      end if
         
      ! =======================================================================
      ! PHASE 3: Iteration to Thermodynamic Equilibrium
      ! Adjust temperature, saturation, and condensate until stable.
      ! =======================================================================
      nmax     = 20
      qc_env_0 = qc_env

      do n = 1, nmax
         ! Store state from previous iteration
         qv_old = qv_env
         qc_old = qc_env
         cf_old = cf_env
         t_old  = t_env
         
         dqs = GEOS_DQSAT(t_env, PL, QSAT=qs_env)

         ! Apply sub-grid ice supersaturation scaling if requested
         if (present(SC_ICE)) then
            scice = min(max(SC_ICE, 1.0), 1.8)
            qsnx  = qs_env * scice
            if ((qc_ice_env >= 0.0) .and. (qs_env > qt_env)) qs_env = qsnx
         end if

         ! Setup PDF width (sigma) based on shape
         if (PDFSHAPE < 3) then            ! Top-hat or Triangular
            sigmaqt1 = ALPHA * qs_env
            sigmaqt2 = ALPHA * qs_env
         elseif (PDFSHAPE == 4) then       ! Lognormal
            sigmaqt1 = max(ALPHA/sqrt(3.0), 0.001)
         endif

         ! Evaluate PDF to find new environmental condensate (qc_env) and fraction (cf_env)
         if (PDFSHAPE < 5) then
            call pdffrac      (PDFSHAPE, qt_env, sigmaqt1, sigmaqt2, qs_env, cf_env)
            call pdfcondensate(PDFSHAPE, qt_env, sigmaqt1, sigmaqt2, qs_env, qc_env)
            
         elseif (PDFSHAPE == 5) then
            fQi     = ice_fraction(t_env, stratiform_cnv_frc, SRF_TYPE)
            alhxbcp = (1.0-fQi)*alhlbcp + fQi*alhsbcp
            hl_env  = t_env + gravbcp*ZL - alhxbcp*qc_env

            call partition_dblgss( fQi, t_env, qv_env, qc_env, qs_env, 0.0, ZL, PL*100., &
                                   qt_env, hl_env, WHL, WQT, HL2, QT2, HLQT, W3, W2bar, &
                                   QT3, HL3, PDF_A, WTHV2, WQC, cf_env &
#ifdef PDFDIAG
                                   , PDF_SIGW1, PDF_SIGW2, PDF_W1, PDF_W2, PDF_SIGHL1, &
                                   PDF_SIGHL2, PDF_HL1, PDF_HL2, PDF_SIGQT1, PDF_SIGQT2, &
                                   PDF_QT1, PDF_QT2, PDF_RHLQT, PDF_RWHL, PDF_RWQT
#endif
                                 )
                                 
         elseif (PDFSHAPE == 6) then
            if (qt_env + q2 + 2.*sigmaqt2 > qs_env) then
               fQi     = ice_fraction(t_env, stratiform_cnv_frc, SRF_TYPE)
               alhxbcp = (1.0-fQi)*alhlbcp + fQi*alhsbcp
               hl_env  = t_env + gravbcp*ZL - alhxbcp*qc_env
            
               call partition_dblgss2( exner, PDF_A, beta, rwqt, rwhl, rhlqt, t1, t2, &
                                       sigt1, sigt2, qt_env, q1, q2, sigmaqt1, sigmaqt2, &
                                       w1, w2, sigw1, sigw2, qs_env, dqs, qc_env, cf_env, WQC )
            else
               qc_env = 0.0
               cf_env = 0.0
               WQC    = 0.0
            end if
         endif

         ! Determine ice fraction (fQi) and apply Bergeron process if active
         ! Use cumulative condensate change (qc_env - qc_env_0) so fQi does not
         ! artificially saturate at 1.0 as per-iteration increments approach zero.
         if (USE_BERGERON) then
            dq_call = qc_env - qc_env_0
            CLLS    = cf_env * (1.0 - CLCN)
            n_fac   = 100. * PL * R_AIR / t_env
            nl_v    = NL / n_fac
            ni_v    = NI / n_fac
            
            call Bergeron_Partition_WBF( DT, PL, t_env, qv_env, qc_ice_env, QICN, qc_liq_env, QLCN, &
                                         CLLS, CLCN, nl_v, ni_v, dq_call, fQi, CNVFRC, &
                                         SRF_TYPE, needs_preexisting )
         else
            fQi = ice_fraction(t_env, stratiform_cnv_frc, SRF_TYPE)
         endif

         ! Relax the condensate update to prevent oscillation during iteration
         alhxbcp = (1.0 - fQi)*alhlbcp + fQi*alhsbcp
         if (PDFSHAPE == 1) then
            qc_env = qc_old + (qc_env - qc_old) / (1.0 - (cf_env*(ALPHA-1.0) - (qc_env/qs_env)) * dqs * alhxbcp)
         elseif (PDFSHAPE == 2) then
            qc_env = qc_old + 0.5 * (qc_env - qc_old) / (1.0 - (cf_env*(ALPHA-1.0) - (qc_env/qs_env)) * dqs * alhxbcp)
         elseif (PDFSHAPE >= 5) then
            qc_env = qc_old + 0.7 * (qc_env - qc_old)
         endif

         ! Update vapor based on condensation changes
         qv_env = qv_old - (qc_env - qc_old)
         
         ! TE update methods
         if (itermethod_val == 1) then
            ! Use fixed-point iteration
            t_env = t_old + (1.0 - fQi)*(alhlbcp)*(qc_env - qc_old)*(1.0 - CLCN) &
                          +        fQi *(alhsbcp)*(qc_env - qc_old)*(1.0 - CLCN)
            
            PDFITERS = n
            if (abs(t_env - t_old) < 0.00001) exit
            
         else
            ! Secant method
            f_t_env = t_old + (1.0 - fQi)*(alhlbcp)*(qc_env - qc_old)*(1.0 - CLCN) &
                            +        fQi *(alhsbcp)*(qc_env - qc_old)*(1.0 - CLCN)
            
            PDFITERS = n
            if (abs(f_t_env - t_old) < 1.0E-6) then
               t_env = f_t_env
               exit
            endif
            
            if (n > 1) then
               denom = (f_t_env - t_old) - (t_env_old_p - t_env_old)
               if (abs(denom) > 1.0E-10) then
                  t_env = t_old - (f_t_env - t_old) * (t_old - t_env_old_p) / denom
               else
                  t_env = f_t_env
                  exit ! Prevent division by zero
               endif
            else
               t_env = t_old ! First iteration, use initial guess
            endif
            
            ! Store values for next secant iteration step
            t_env_old_p = t_old      ! Corresponds to TE_old_p
            t_env_old   = f_t_env    ! Corresponds to TE_old (function evaluated at TE_old_p)
            
         end if

      enddo

      ! Calculate double gaussian buoyancy flux post-iteration
      if (PDFSHAPE == 6) then   
          thv      = (t_env / exner) * (1.0 + qv_env*MAPL_H2OMW/MAPL_AIRMW)
          bastoeps = (MAPL_RVAP / MAPL_RGAS) * thv
          WTHV2    = WHL + (MAPL_H2OMW/MAPL_AIRMW)*thv*WQT + (alhxbcp - bastoeps)*WQC
      end if
      
      ! =======================================================================
      ! PHASE 4: Finalization & Mapping back to Absolute Grid Box
      ! Scale the environmental values back down to grid-box absolutes, 
      ! partition into ice/liquid, and update prognostic variables.
      ! =======================================================================
      
      CLLS   = cf_env * (1.0 - CLCN)
      qc_env = qc_env * (1.0 - CLCN)
      
      ! Determine net change in total resolved condensate
      qc_excess = qc_env - (QLLS + QILS)
      
      if (qc_excess < 0.0) then  
         ! Net evaporation: liquid evaporates first, then ice
         dq_liq = max(qc_excess, -QLLS)
         dq_ice = max(qc_excess - dq_liq, -QILS)
      else
         ! Net condensation: partition based on ice fraction
         dq_liq = (1.0 - fQi) * qc_excess
         dq_ice =        fQi  * qc_excess
      end if

      ! Clean up residual clouds if fraction is negligibly small
      if (CLLS < CFMIN) then
         dq_ice = -QILS
         dq_liq = -QLLS
      end if

      ! Update global arrays
      QILS = QILS + dq_ice
      QLLS = QLLS + dq_liq
      QV   = QV   - (dq_ice + dq_liq)

      ! Final temperature update (applies latent heat of vaporization and fusion)
      TE = TE + alhlbcp*(dq_ice + dq_liq) + alhfbcp*(dq_ice)

   end subroutine hystpdf_wbf

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Partitions DQ into ice and liquid. Follows Barahona et al. GMD. 2014
! Updated WBF routine paired with hystpdf_wbf.
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine Bergeron_Partition_WBF ( &
         dt, pl, t_env, qv, q_ice_ls, q_ice_cn, q_liq_ls, q_liq_cn, &
         cld_frac_ls, cld_frac_cn, n_liq, n_ice, dq_tot, f_ice, &
         cnvfrc, srf_type, needs_preexisting )

      ! --- Arguments ---
      real,    intent(in)  :: dt                   ! Time step (s)
      real,    intent(in)  :: pl                   ! Pressure (hPa/mb)
      real,    intent(in)  :: t_env                ! Environmental temperature (K)
      real,    intent(in)  :: qv                   ! Environmental water vapor specific humidity
      real,    intent(in)  :: q_ice_ls, q_ice_cn   ! Environmental (LS) & Convective (CN) Ice mass
      real,    intent(in)  :: q_liq_ls, q_liq_cn   ! Environmental (LS) & Convective (CN) Liquid mass
      real,    intent(in)  :: cld_frac_ls          ! Resolved cloud fraction
      real,    intent(in)  :: cld_frac_cn          ! Convective cloud fraction
      real,    intent(in)  :: n_liq, n_ice         ! Specific number concentrations (kg^-1)
      real,    intent(in)  :: dq_tot               ! Cumulative condensate change in step
      real,    intent(out) :: f_ice                ! Fraction of new condensate that is ice (0.0 to 1.0)
      real,    intent(in)  :: cnvfrc               ! Convective fraction diagnostic (CAPE-derived)
      real,    intent(in)  :: srf_type             ! Surface type flag
      logical, intent(in)  :: needs_preexisting    ! Does deposition strictly require existing ice?

      ! --- Internal Variables ---
      real :: q_tot_ice, q_tot_liq
      real :: t_celsius, dq_rate
      real :: qv_inc, qs_liq, qs_ice, dq_sat_liq, dq_sat_ice
      real :: diff, den_air, den_ice, lh_corr
      real :: d_crystal, t_eff_inv, aux, dep_rate
      real :: dq_ice_rate, dq_liq_rate

      ! =======================================================================
      ! PHASE 1: Initialization & Temperature Regime Guards
      ! =======================================================================
      f_ice = 0.0

      if (t_env > MAPL_TICE) then
         ! Warm regime: pure liquid
         f_ice = 0.0
         return
      elseif (t_env <= MAPL_TICE + T_HOM) then
         ! Homogeneous freezing regime (T <= -38 C): pure ice
         f_ice = 1.0
         return
      end if

      t_celsius = t_env - MAPL_TICE
      dq_rate   = dq_tot / dt       ! Convert cumulative mass change to a rate

      q_tot_ice = max(q_ice_ls + q_ice_cn, 0.0)
      q_tot_liq = max(q_liq_ls + q_liq_cn, 0.0)

      ! =======================================================================
      ! PHASE 2: Mixed-Phase Regime & Deposition Physics
      ! Calculate how fast water vapor deposits onto existing ice crystals.
      ! =======================================================================
      if (q_tot_ice <= QCMIN) then
         if (needs_preexisting) then
            ! Explicit microphysics handles nucleation; no deposition growth allowed here
            f_ice = 0.0
            return
         else
            ! Fall back to temperature-based diagnostic fraction
            f_ice = ice_fraction(t_env, cnvfrc, srf_type)
            return
         end if
      end if

      ! Calculate saturation thresholds
      qs_liq = GEOS_QsatLQU(t_env, pl*100.0, DQ=dq_sat_liq)
      qs_ice = GEOS_QsatICE(t_env, pl*100.0, DQ=dq_sat_ice)

      ! In-cloud vapor pressure: inside a condensing or liquid-bearing mixed-phase
      ! cloud, droplets buffer vapor at liquid saturation even if grid-mean qv < qs_ice.
      if (q_tot_liq > QCMIN .or. dq_rate > 0.0) then
         qv_inc = qs_liq
      else
         qv_inc = min(qv, qs_liq)
      end if

      ! Diffusivity of water vapor in air (Seinfeld and Pandis 2006)
      diff    = (0.211 * 1013.25 / (pl + 0.1)) * (((t_env + 0.1) / MAPL_TICE)**1.94) * 1e-4
      den_air = (pl * 100.0) / (MAPL_RGAS * t_env)
      den_ice = 1000.0 * (0.9167 - 1.75e-4*t_celsius - 5.0e-7*t_celsius*t_celsius) ! (Pruppacher & Klett 1997)
      lh_corr = 1.0 + dq_sat_ice * (MAPL_ALHS / MAPL_CP)

      ! Estimate ice crystal diameter (assumes a monodisperse size distribution)
      if ((n_ice > 1.0) .and. (q_tot_ice > 1.0e-10)) then
         d_crystal = max((q_tot_ice / (n_ice * den_ice * MAPL_PI))**(0.333), 20.0e-6)
      else
         d_crystal = 20.0e-6
      end if

      ! Deposition time scale inverse (1/Tau)
      t_eff_inv = n_ice * den_air * 2.0 * MAPL_PI * diff * d_crystal / lh_corr

      ! Calculate final deposition rate using analytical integration of the relaxation equation
      dep_rate = 0.0
      if ((t_eff_inv > 0.0) .and. (q_tot_ice > 1.0e-14)) then
         aux      = max(min(dt * t_eff_inv, 20.0), 0.0)
         dep_rate = (qv_inc - qs_ice) * (1.0 - exp(-aux)) / dt
      end if

      ! Ice can sublime, but only up to the amount of existing resolved ice
      dep_rate = max(dep_rate, -q_ice_ls / dt)

      ! =======================================================================
      ! PHASE 3: Condensate Partitioning
      ! Apply the Bergeron-Findeisen process based on the calculated dep_rate
      ! =======================================================================
      dq_ice_rate = 0.0
      dq_liq_rate = 0.0

      if (dq_rate >= 0.0) then
         ! --- NET CONDENSATION ---
         if (dep_rate > 0.0) then
            ! Ice grows by deposition. It can consume the new condensate (dq_rate)
            ! PLUS the evaporation of existing resolved liquid (q_liq_ls/dt).
            dq_ice_rate = min(dep_rate, dq_rate + (q_liq_ls / dt))
            dq_liq_rate = dq_rate - dq_ice_rate
         else
            ! Deposition is negative/zero; PDF allows condensation in subsaturated conditions
            dq_liq_rate = dq_rate
            dq_ice_rate = 0.0
         end if

      else
         ! --- NET EVAPORATION ---
         ! Liquid droplets evaporate much faster than ice crystals sublimate.
         ! Therefore, liquid evaporates first, regardless of the deposition calculation.
         dq_liq_rate = max(dq_rate, -q_liq_ls / dt)
         dq_ice_rate = max(dq_rate - dq_liq_rate, -q_ice_ls / dt)
      end if

      ! Calculate the final diagnostic ice fraction for this iteration
      if (dq_rate /= 0.0) then
         f_ice = max(min(dq_ice_rate / dq_rate, 1.0), 0.0)
      end if

   end subroutine Bergeron_Partition_WBF

    subroutine compute_radar_diagnostics(EXPORT, clock, IM, JM, LM, &
                                         Q, QRAIN, QSNOW, QGRAUPEL, T, PLmb, W, ZLE0, &
                                         RC)
  
        implicit none
  
        ! --- Arguments ---
        type(ESMF_State),    intent(inout) :: EXPORT
        type(ESMF_Clock),    intent(in)    :: clock
        integer,             intent(in)    :: IM, JM, LM
        real,                intent(in)    :: Q(IM,JM,LM), QRAIN(IM,JM,LM), QSNOW(IM,JM,LM)
        real,                intent(in)    :: QGRAUPEL(IM,JM,LM), T(IM,JM,LM), PLmb(IM,JM,LM)
        real,                intent(in)    :: W(IM,JM,LM), ZLE0(IM,JM,LM)
        integer,             intent(out)   :: RC

        ! --- Local Variables ---
        integer :: I, J, L, STATUS
        type(ESMF_Alarm) :: alarm
        logical :: alarm_is_ringing
        real :: rand1, fraction_hail
        
        ! MAPL Export Pointers
        real, pointer :: NACTR(:,:,:)
        real, pointer :: PTR2D(:,:)
        real, pointer :: DBZ(:,:,:)
        real, pointer :: DBZ_MAX(:,:)
        real, pointer :: DBZ_1KM(:,:)
        real, pointer :: DBZ_TOP(:,:)
        real, pointer :: DBZ_M10C(:,:)
        
        ! Temporary arrays
        real, allocatable :: TMP3D(:,:,:)
        real, allocatable :: TMP_NACTR(:,:,:)
        real, allocatable :: DBZ3D(:,:,:)
        
        ! Automatic arrays for 1D columns (Thread-safe for OpenMP)
        real :: qg_col(LM), qh_col(LM), prs_col(LM), dbz_col(LM)

        RC = ESMF_SUCCESS
        STATUS = ESMF_SUCCESS

        ! Compute DBZ radar reflectivity
        call ESMF_ClockGetAlarm(clock, 'DBZ_RunAlarm', alarm, RC=STATUS); VERIFY_(STATUS)
        alarm_is_ringing = ESMF_AlarmIsRinging(alarm, RC=STATUS); VERIFY_(STATUS)
            
        call MAPL_GetPointer(EXPORT,  NACTR,  'NACTR',        RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetPointer(EXPORT,  PTR2D,  'REFL10CM_MAX', RC=STATUS); VERIFY_(STATUS)
    
        ! 1. If the user explicitly requested NACTR export, fill it every time (or whenever needed)
        if (associated(NACTR)) then
            NACTR = 1.e8 * QRAIN**0.8 
        endif

        ! 2. Handle the reflectivity alarm
        if (alarm_is_ringing) then
           call ESMF_AlarmRingerOff(alarm, RC=STATUS); VERIFY_(STATUS)
           
           ! Only compute if the user actually requested the reflectivity output
           if (associated(PTR2D)) then 
               rand1 = 0.0
               
               ALLOCATE(TMP3D(IM,JM,LM))
               TMP3D = 0.0
               
               if (.not. associated(NACTR)) then
                   ALLOCATE ( TMP_NACTR(IM,JM,LM) )
                   TMP_NACTR = 1.e8 * QRAIN**0.8
               endif
               
               DO J=1,JM ; DO I=1,IM
                 if (associated(NACTR)) then
                     call calc_refl10cm(Q(I,J,:), QRAIN(I,J,:), NACTR(I,J,:), QSNOW(I,J,:), QGRAUPEL(I,J,:), &
                        T(I,J,:), 100*PLmb(I,J,:), TMP3D(I,J,:), rand1, 1, LM, I, J) 
                 else
                     call calc_refl10cm(Q(I,J,:), QRAIN(I,J,:), TMP_NACTR(I,J,:), QSNOW(I,J,:), QGRAUPEL(I,J,:), &
                        T(I,J,:), 100*PLmb(I,J,:), TMP3D(I,J,:), rand1, 1, LM, I, J) 
                 endif
               END DO ; END DO
              
               if (.not. associated(NACTR)) DEALLOCATE ( TMP_NACTR )
 
               PTR2D = -9999.0
               DO L=1,LM ; DO J=1,JM ; DO I=1,IM 
                  PTR2D(I,J) = MAX(PTR2D(I,J),TMP3D(I,J,L))
               END DO ; END DO ; END DO
               
               DEALLOCATE(TMP3D)
           endif
        endif

        call MAPL_GetPointer(EXPORT, DBZ     , 'DBZ'     , RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetPointer(EXPORT, DBZ_MAX , 'DBZ_MAX' , RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetPointer(EXPORT, DBZ_1KM , 'DBZ_1KM' , RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetPointer(EXPORT, DBZ_TOP , 'DBZ_TOP' , RC=STATUS); VERIFY_(STATUS)
        call MAPL_GetPointer(EXPORT, DBZ_M10C, 'DBZ_M10C', RC=STATUS); VERIFY_(STATUS)
        
        if ( (associated(DBZ) .OR. &
              associated(DBZ_MAX) .OR. associated(DBZ_1KM) .OR. associated(DBZ_TOP) .OR. associated(DBZ_M10C)) ) then
            
            ALLOCATE(DBZ3D(IM,JM,LM))
              
            !$OMP parallel do default(none) &
            !$OMP shared(IM, JM, LM, W, QGRAUPEL, PLmb, T, Q, QRAIN, QSNOW, DBZ3D, &
            !$OMP        DBZ_VAR_INTERCP, LIQUID_SKIN_SNOW, LIQUID_SKIN_GRAUPEL, LIQUID_SKIN_HAIL) &
            !$OMP private(I, J, L, fraction_hail, qg_col, qh_col, prs_col, dbz_col)
            DO J = 1, JM
                DO I = 1, IM
                    ! 1. Prepare the 1D column data for this specific (I,J) location
                    DO L = 1, LM
                        fraction_hail = MAX(0.0, MIN(1.0, (W(I,J,L) - W_START) / (W_FULL - W_START)))
                        qh_col(L)  = QGRAUPEL(I,J,L) * fraction_hail
                        qg_col(L)  = QGRAUPEL(I,J,L) * (1.0 - fraction_hail)
                        prs_col(L) = 100.0 * PLmb(I,J,L)
                    END DO
                    
                    ! 2. Call the newly refactored 1D column function
                    dbz_col = compute_radar_reflectivity( &
                              PRS = prs_col, &
                              TMK = T(I,J,:), &
                              QVP = Q(I,J,:), &
                              QRAIN = QRAIN(I,J,:), &
                              QSNOW = QSNOW(I,J,:), &
                              QGRAUPEL = qg_col, &
                              QHAIL = qh_col, &
                              disable_variable_intercept_params = (DBZ_VAR_INTERCP == 0), &
                              liqskin_snow = LIQUID_SKIN_SNOW, &
                              liqskin_graupel = LIQUID_SKIN_GRAUPEL, &
                              liqskin_hail = LIQUID_SKIN_HAIL)
                              
                    ! 3. Store the returned column back into the 3D state
                    DO L = 1, LM
                        DBZ3D(I,J,L) = dbz_col(L)
                    END DO
                END DO
            END DO
            
            if (associated(DBZ)) DBZ(:,:,:) = DBZ3D(:,:,:)
            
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
                     if (ZLE0(i,j,l) >= 25000.) cycle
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
                     if (ZLE0(i,j,l) >= 25000.) cycle
                     if (T(i,j,l) <= MAPL_TICE-10.0) then
                         DBZ_M10C(I,J) = DBZ3D(I,J,L)
                         exit
                     endif
                  END DO
               END DO ; END DO
            endif
            
            DEALLOCATE(DBZ3D)
        end if
        
    end subroutine compute_radar_diagnostics

end module GEOSmoist_Process_Library
