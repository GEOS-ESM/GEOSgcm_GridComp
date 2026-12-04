module shoc

! Implementation of the Simplified High Order Closure (SHOC) scheme
! of Bogenschutz and Krueger (2013), J. Adv. Model. Earth Syst, 5, 195-211,
! doi: 10.1002/jame.200118. (further referred to as BK13)
! in a single column form suitable for use in a GCM physics package.
! Alex Belochitski, heavily based on the code of Peter Bogenschutz.
! S Moorthi - optimization, cleanup, improve and customize for gsm
!
! N Arnold - implemented in GEOS
!

 use MAPL_Constants, only: ggr    => MAPL_GRAV,   &
                              cp     => MAPL_CP,     &
                              rgas   => MAPL_RGAS,   &
                              rv     => MAPL_RVAP,   &
                              lcond  => MAPL_ALHL,   &
                              lfus   => MAPL_ALHS,   &
                              pi     => MAPL_PI,     &
                              MAPL_P00,              &
                              MAPL_EPSILON

 use MAPL,              only: MAPL_UNDEF

 use MAPL_SatVaporMod,  only: MAPL_EQsat

 implicit none

 type SHOCPARAMS_TYPE
    integer :: LENOPT
    integer :: BUOYOPT
    real    :: PRNUM
    real    :: LAMBDA
    real    :: TSCALE
    real    :: CKVAL
    real    :: CEFAC
    real    :: CESFAC
    real    :: LENFAC1
    real    :: LENFAC2
    real    :: LENFAC3
    real    :: EISFAC2    ! EIS dependent enhancement of the turbulent length scale (ocean)
    real    :: EISFAC3    ! EIS dependent enhancement of the stability length scale (ocean)
    real    :: QT3_TGEN   ! QT3 generation time scale (< 0: SKEW_TGEN)
    real    :: QT3_TDIS   ! QT3 dissipation time scale (< 0: SKEW_TDIS)
    real    :: PDFA_TGEN  ! PDF_A generation time scale (< 0: SKEW_TGEN)
    real    :: PDFA_TDIS  ! PDF_A dissipation time scale (< 0: SKEW_TDIS)
    real    :: QT2_TAUFA  ! time scale of the diagnostic QT2 (< 0: SKEW_TGEN)
    real    :: MFQTFAC    ! factor on the mass flux contribution to QT2 production
    real    :: KHFAC      ! KH dependent dissipation of QT2, QT3 and PDF_A: 1/TDIS + KHFAC*KH/1e4 (0: off)
    real    :: QT2HI      ! upper limit of the QT std dev (fraction of QT)
    real    :: QT2LO      ! lower limit of the QT std dev (fraction of QT)
    integer :: QT3FIX     ! 1: QT3 is updated once per step (0: the update is applied twice, as before)
    integer :: PRNUMFIX   ! 1: PRNUM is defined on the bottom interface
 endtype SHOCPARAMS_TYPE
 type (SHOCPARAMS_TYPE) :: shocparams

 private

 public run_shoc, update_moments, shocparams

 contains

 subroutine run_shoc( nx, ny, nzm, nz, dtn,                      &  ! in
                 shf, eis, frland, lobukhov, prsl_inv,           &  ! in
                 phii_inv, phil_inv, u_inv, v_inv,               &  ! in
                 omega_inv, tabs_inv, qwv_inv,                   &  ! in
                 qi_inv, qc_inv, qpi_inv,                        &  ! in
                 qpl_inv, cld_sgs_inv, wthv_sec_inv,             &  ! in
                 wthv_mf_inv, tke_mf, dryzpbl,                   &  ! in
!                 awu_mf, awv_mf,                                 &  ! in
                 tke_inv, tkh_inv,                               &  ! inout
                 tkm_inv, isotropy_inv,                          &  ! out
                 tkesbdiss_inv, tkesbbuoy_inv,                   &  ! out
                 tkesbshear_inv,                                 &  ! out
                 smixt_inv, smixt1_inv,                          &  ! out
                 smixt2_inv,smixt3_inv,                          &  ! out
                 bruntmst_inv, ri_inv, prnum_inv,                &  ! out
                 shocparams )


  real, parameter :: lsub = lcond+lfus,         &
                     fac_cond = lcond/cp,       &
                     fac_fus = lfus/cp,         &
                     fac_sub = lsub/cp,         &
                     ggri = 1.0/ggr,            &
                     kapa = rgas/cp,            &
                     gocp = ggr/cp,             &
                     rog = rgas*ggri,           &
                     tkef1=0.5,                 &
                     tkef2=1.0-tkef1,           &
                     tkhmax=1000.0,             &
                     epsv=1./MAPL_EPSILON-1.

  integer, intent(in) :: nx    ! Number of points in the physics window in the x
  integer, intent(in) :: ny    ! and y directions

  integer, intent(in) :: nzm   ! Number of vertical layers
  integer, intent(in) :: nz    ! Number of layer interfaces  (= nzm + 1)
  type(shocparams_type), intent(in) :: shocparams
  real, intent(in   ) :: dtn          ! Physics time step, s
  real, intent(in   ) :: shf(nx,ny)           ! Surface sensible heat flux, W/m2
  real, intent(in   ) :: eis(nx,ny)           ! Estimated inversion strength (K)
  real, intent(in   ) :: frland(nx,ny)        ! Land fraction
  real, intent(in   ) :: lobukhov(nx,ny)      ! Monin-Obukhov length, m
  real, intent(in   ) :: prsl_inv (nx,ny,nzm) ! mean layer presure
  real, intent(in   ) :: phii_inv (nx,ny,nz ) ! interface geopotential height
  real, intent(in   ) :: phil_inv (nx,ny,nzm) ! layer geopotential height
  real, intent(in   ) :: u_inv    (nx,ny,nzm) ! u-wind, m/s
  real, intent(in   ) :: v_inv    (nx,ny,nzm) ! v-wind, m/s
  real, intent(in   ) :: omega_inv(nx,ny,nzm) ! omega, Pa/s
  real, intent(in   ) :: wthv_sec_inv(nx,ny,nzm) ! Buoyancy flux, K*m/s
  real, intent(in   ) :: wthv_mf_inv(nx,ny,nzm) ! Buoyancy flux, K*m/s

  real, intent(in   ) :: tabs_inv   (nx,ny,nzm) ! temperature, K
  real, intent(in   ) :: qwv_inv    (nx,ny,nzm) ! water vapor mixing ratio, kg/kg
  real, intent(in   ) :: qc_inv     (nx,ny,nzm) ! cloud water mixing ratio, kg/kg
  real, intent(in   ) :: qi_inv     (nx,ny,nzm) ! cloud ice   mixing ratio, kg/kg
  real, intent(in   ) :: qpl_inv    (nx,ny,nzm) ! rain mixing ratio, kg/kg
  real, intent(in   ) :: qpi_inv    (nx,ny,nzm) ! snow mixing ratio, kg/kg
  real, intent(in   ) :: cld_sgs_inv(nx,ny,nzm) ! sgs cloud fraction
  real, intent(in   ) :: tke_mf     (nx,ny,nz)  ! MF vertical velocity on edges, m/s
  real, intent(in   ) :: dryzpbl    (nx,ny)     ! Dry mass flux depth
  real, intent(inout) :: tke_inv    (nx,ny,nzm) ! turbulent kinetic energy. m**2/s**2
  real, intent(inout) :: tkh_inv    (nx,ny,nzm) ! eddy scalar diffusivity
  real, intent(  out) :: tkm_inv    (nx,ny,nzm) ! eddy momentum diffusivity
  real, intent(  out) :: isotropy_inv(nx,ny,nzm) ! return to isotropy timescale
  real, intent(inout) :: tkesbdiss_inv(nx,ny,nzm)  ! dissipation

  real, dimension(:,:,:), pointer :: tkesbbuoy_inv  ! buoyancy production
  real, dimension(:,:,:), pointer :: tkesbshear_inv ! shear production

  real, dimension(:,:,:), pointer :: smixt_inv    ! dissipation length scale
  real, dimension(:,:,:), pointer :: smixt1_inv   ! length scale, term 1
  real, dimension(:,:,:), pointer :: smixt2_inv   ! length scale, term 2
  real, dimension(:,:,:), pointer :: smixt3_inv   ! length scale, term 3
  real, dimension(:,:,:), pointer :: bruntmst_inv ! moist Brunt vaisala frequency
!  real, dimension(:,:,:), pointer :: bruntcld_inv ! moist Brunt vaisala frequency
!  real, dimension(:,:,:), pointer :: bruntdry_inv ! Dry Brunt vaisala frequency
!  real, dimension(:,:,:), pointer :: bruntedg_inv ! Brunt vaisala frequency on edges
  real, dimension(:,:,:), pointer :: ri_inv
  real, dimension(:,:,:), pointer :: prnum_inv

! SHOC tunable parameters
  real :: lambda
  real, parameter :: min_tke = 1e-3  ! Minumum TKE value, m**2/s**2
  real, parameter :: max_tke = 10.    ! Maximum TKE value, m**2/s**2

! Limits on eddy length scale, m
  real, parameter :: max_eddy_length_scale  = 2000.
  real, parameter :: min_eddy_length_scale  = 40.

! Maximum "return-to-isotropy" time scale, s
  real, parameter :: max_eddy_dissipation_time_scale = 2000.

! Constants for the TKE dissipation term based on Deardorff (1980)
  real, parameter :: pt19=0.19, pt51=0.51
  real, parameter :: Cs  = 0.15
  real :: Ck, Ce, Ces
  real :: tscale

! Number iterations for TKE solution
  integer, parameter :: nitr=6

! Local variables

  real zl      (nx,ny,nzm)  ! height of the pressure levels above surface, m
  real zi      (nx,ny,nz)   ! height of the interface levels, m
  real adzl    (nx,ny,nzm)  ! layer thickness i.e. zi(k+1)-zi(k) - defined at levels
  real adzi    (nx,ny,nz)   ! level thickness i.e. zl(k)-zl(k-1) - defined at interface
  real ri      (nx,ny,nz)   ! Local Richardson number
  real hl      (nx,ny,nzm)  ! liquid/ice water static energy , K
  real qv      (nx,ny,nzm)  ! water vapor, kg/kg
  real qcl     (nx,ny,nzm)  ! liquid water  (condensate), kg/kg
  real qci     (nx,ny,nzm)  ! ice water  (condensate), kg/kg
  real w       (nx,ny,nzm)  ! z-wind, m/s
  real bet     (nx,ny,nzm)  ! ggr/tv0
  real gamaz   (nx,ny,nzm)  ! ggr/cp*z
  real prsl    (nx,ny,nzm)  ! pressure, Pa
  real u       (nx,ny,nzm)  ! zonal velocity, m/s
  real v       (nx,ny,nzm)  ! meridional velocity, m/s
  real omega   (nx,ny,nzm)  ! pressure velocity, Pa/s
  real tabs    (nx,ny,nzm)  ! absolute temperature, K
  real qwv     (nx,ny,nzm)  ! specific humidity, kg/kg
  real qpl     (nx,ny,nzm)  ! liquid precip
  real qpi     (nx,ny,nzm)  ! ice precip
  real cld_sgs (nx,ny,nzm)  ! cloud fraction
  real tke     (nx,ny,nzm)  ! turbulent kinetic energy, m2/s2
  real tkh     (nx,ny,nzm)  ! diffusivity for heat
  real prnum   (nx,ny,nz)   ! Prandtl number
  real wthv_sec(nx,ny,nzm)  ! Total buoyancy flux
  real wthv_mf(nx,ny,nzm)   ! Buoyancy flux diagnosed from MF
  real tkesbdiss(nx,ny,nzm) ! TKE tendency from dissipation
  real tkesbbuoy(nx,ny,nzm)  ! TKE tendency from buoyancy
  real tkesbshear(nx,ny,nzm) ! TKE tendency from shear

! Eddy length formulation
  real smixt      (nx,ny,nzm)  ! Total length scale, m
  real smixt1     (nx,ny,nzm)  ! Surface length scale, m
  real smixt2     (nx,ny,nzm)  ! Turbulent length scale, m
  real smixt3     (nx,ny,nzm)  ! Stability length scale, m
  real isotropy    (nx,ny,nzm) ! "Return-to-isotropy" eddy dissipation time scale, s
  real brunt       (nx,ny,nzm) ! Moist Brunt-Vaisalla frequency, s^-1

  real, dimension(nx,ny,nzm) :: total_water, brunt2, def2, thv, l_par
  real, dimension(nx,ny,nz)  :: brunt_edge, brunt_dry, brunt_cld

  real lstarn,    depth,    omn,      betdz, betdze,    bbb,        &
       term,      qsatt,    dqsat,    thedz,    conv_var,   &
       tkes,      pval,     pkap,     thlsec,   qwsec,      &
       qwthlsec,  wqwsec,   wthlsec,  dum,      sm,         &
       prespot,   wrk,      wrk1,     wrk2,     wrk3,       &
       tkeavg,    dtqw,     dtqi

  integer i,j,k,km1,ku,kd,ka,kb,kinv,strt,fnsh,cnvl

  real, parameter :: bruntmin = 1e-7
  real, parameter :: vonk = 0.4

! set parameter values
! real, parameter :: Ce  = Ck**3/(0.7*Cs**4)
! real, parameter :: Ces = Ce/0.7*3.0
  lambda   = shocparams%LAMBDA              ! used in return-to-isotropy timescale
  Ck       = shocparams%CKVAL               ! Coeff in the eddy diffusivity - TKE relationship, see Eq. 7 in BK13
  Ce       = shocparams%CEFAC*Ck**3/Cs**4   ! diss ~= Ce * sqrt(tke)
  Ces      = shocparams%CESFAC*Ce           ! Ce surface factor
  tscale   = shocparams%TSCALE              ! time scale set based off of similarity results of BK13, s

! Map GEOS variables to those of SHOC
  do k=1,nz
    do j=1,ny
      do i=1,nx
        kinv = nz-k+1
        zi(i,j,kinv)    = phii_inv(i,j,k)-phii_inv(i,j,nz)
      enddo
    enddo
  enddo

  do k=1,nzm
    do j=1,ny
      do i=1,nx
        kinv = nzm-k+1
        zl(i,j,kinv)       = phil_inv(i,j,k)-phii_inv(i,j,nz)
        tkh(i,j,kinv)      = tkh_inv(i,j,k)
        prsl(i,j,kinv)     = prsl_inv(i,j,k)
        u(i,j,kinv)        = u_inv(i,j,k)
        v(i,j,kinv)        = v_inv(i,j,k)
        omega(i,j,kinv)    = omega_inv(i,j,k)
        tabs(i,j,kinv)     = tabs_inv(i,j,k)
        qwv(i,j,kinv)      = qwv_inv(i,j,k)
        qcl(i,j,kinv)      = qc_inv(i,j,k)
        qci(i,j,kinv)      = qi_inv(i,j,k)
        cld_sgs(i,j,kinv)  = cld_sgs_inv(i,j,k)
        tke(i,j,kinv)      = tke_inv(i,j,k)
        wthv_sec(i,j,kinv) = wthv_sec_inv(i,j,k)
        wthv_mf(i,j,kinv)  = wthv_mf_inv(i,j,k)
      enddo
    enddo
  enddo

  do k=1,nzm
    do j=1,ny
      do i=1,nx
        wrk            = 1.0 / prsl(i,j,k)
        qv(i,j,k)      = max(qwv(i,j,k), 0.0)
        thv(i,j,k)     = tabs(i,j,k) * (1.0+epsv*qv(i,j,k)-qcl(i,j,k)-qci(i,j,k))
        w(i,j,k)       = - rog * omega(i,j,k) * thv(i,j,k) * wrk
        qpl(i,j,k)     = 0.0  ! comment or remove when using with prognostic rain/snow
        qpi(i,j,k)     = 0.0  ! comment or remove when using with prognostic rain/snow
        total_water(i,j,k) = qcl(i,j,k) + qci(i,j,k) + qv(i,j,k)
        prespot        = (MAPL_P00*wrk) ** kapa        ! Exner function
        bet(i,j,k)     = ggr/(tabs(i,j,k)*prespot)     ! Moorthi
        thv(i,j,k)     = thv(i,j,k)*prespot            ! Moorthi
!      
! Lapse rate * height = reference temperature
        gamaz(i,j,k) = gocp * zl(i,j,k)

! Liquid/ice water static energy - ! Note the the units are degrees K
        hl(i,j,k) = tabs(i,j,k) + gamaz(i,j,k) - fac_cond*(qcl(i,j,k)+qpl(i,j,k)) &
                                               - fac_fus *(qci(i,j,k)+qpi(i,j,k))
      enddo
    enddo
  enddo


! Define vertical grid increments for later use in the vertical differentiation

  do k=2,nzm
    km1 = k - 1
    do j=1,ny
      do i=1,nx
        adzi(i,j,k)   = (zl(i,j,k) - zl(i,j,km1))
        adzl(i,j,km1) = (zi(i,j,k) - zi(i,j,km1))   ! from 1 to nzm-1
      enddo
    enddo
  enddo
  do j=1,ny
    do i=1,nx
      adzi(i,j,1)   = (zl(i,j,1)-zi(i,j,1)) !  unused in the code
      adzi(i,j,nz)  = zi(i,j,nz)-zl(i,j,nzm) ! at the top - probably unused
      adzl(i,j,nzm) = adzi(i,j,nzm)
    enddo
  enddo

  call tke_shoc()        ! Integrate prognostic TKE equation forward in time

!=== Assign exports and flip vertical ===!

  tkh_inv(:,:,1:nzm)        = tkh(:,:,nzm:1:-1)
  tkm_inv(:,:,1:nzm)        = min(tkhmax,tkh(:,:,nzm:1:-1)*prnum(:,:,nzm:1:-1))
  isotropy_inv(:,:,1:nzm)   = isotropy(:,:,nzm:1:-1)
  tke_inv(:,:,1:nzm)        = tke(:,:,nzm:1:-1)
  tkesbdiss_inv(:,:,1:nzm)  = tkesbdiss(:,:,nzm:1:-1)

  ! Below exports are optional
  if (associated(tkesbbuoy_inv))  tkesbbuoy_inv(:,:,1:nzm)  = tkesbbuoy(:,:,nzm:1:-1)
  if (associated(tkesbshear_inv)) tkesbshear_inv(:,:,1:nzm) = tkesbshear(:,:,nzm:1:-1)

  if (associated(smixt_inv))    smixt_inv(:,:,1:nzm)    = smixt(:,:,nzm:1:-1)
  if (associated(smixt1_inv))   smixt1_inv(:,:,1:nzm)   = smixt1(:,:,nzm:1:-1)
  if (associated(smixt2_inv))   smixt2_inv(:,:,1:nzm)   = smixt2(:,:,nzm:1:-1)
  if (associated(smixt3_inv))   smixt3_inv(:,:,1:nzm)   = smixt3(:,:,nzm:1:-1)

!  if (associated(bruntedg_inv)) bruntedg_inv(:,:,0:nzm) = brunt_edge(:,:,nz:1:-1)
!  if (associated(bruntdry_inv)) bruntdry_inv(:,:,0:nzm) = brunt_dry(:,:,nz:1:-1)
  if (associated(bruntmst_inv)) bruntmst_inv(:,:,1:nzm) = brunt(:,:,nzm:1:-1)
  if (associated(prnum_inv))    prnum_inv(:,:,0:nz-1)     = prnum(:,:,nz:1:-1)
  if (associated(ri_inv))       ri_inv(:,:,0:nz-1)        = ri(:,:,nz:1:-1)

!========================================!


contains

  subroutine tke_shoc()

! This subroutine solves the TKE equation,
! Heavily based on SAM's tke_full.f90 by Marat Khairoutdinov

    real grd,betdz,betdze,Cek,Cee,lstarn, bbb, omn, omp,qsatt,dqsat, smix,         &
         buoy_sgs,a_prod_sh,a_prod_bu,a_diss,a_prod_bu_debug, buoy_sgs_debug, &
         wrk, wrk1, wtke, wtk2, rdtn, tke_env, lambda_zfac
    integer i,j,k,ku,kd,itr
    real, dimension(nx,ny,nzm) :: tscale1

    rdtn = 1.0 / dtn

    call tke_shear_prod(def2)   ! Calculate shear production of TKE

    call calc_numbers(ri,prnum)     ! returns RI and PRNUM
    if (shocparams%PRNUMFIX /= 0) then   ! calc_numbers only fills the first nzm levels
       if (shocparams%PRNUM.lt.0.) then
          prnum(:,:,nz) = -1.*shocparams%PRNUM
       else
          prnum(:,:,nz) = shocparams%PRNUM
       end if
    end if

    do k=1,nzm
      do j=1,ny
        do i=1,nx
          tke(i,j,k)        = max(min_tke,tke(i,j,k))
          tkesbdiss(i,j,k)  = 0.
          tkesbshear(i,j,k) = 0.
          tkesbbuoy(i,j,k)  = 0.
        enddo
      enddo
    enddo

    call eddy_length()   ! Find turbulent mixing length, brunt-vaisala freq

    do k=1,nzm
      ku = k+1
      kd = k

      Cek = Ce/0.7

      if(k == 1) then
        ku = 2
        kd = 2
        Cek = Ces
      elseif(k == nzm) then
        ku = k
        kd = k
        Cek = Ces
      end if

      do j=1,ny
        do i=1,nx
          grd = adzl(i,j,k)             !  adzl(k) = zi(k+1)-zi(k)

! TKE buoyancy production term. wthv_sec (buoyancy flux) is calculated in Moist GridComp.

          wrk  = 0.5 * (tkh(i,j,ku)+tkh(i,j,kd))

          if (shocparams%BUOYOPT==2) then
            a_prod_bu = (ggr / thv(i,j,k)) * wthv_sec(i,j,k)
          else
            a_prod_bu = -1.*wrk*brunt(i,j,k) + (ggr / thv(i,j,k))*wthv_mf(i,j,k)
          end if

          buoy_sgs = brunt(i,j,k)

!Compute $c_k$ (variable Cee) for the TKE dissipation term following Eq. 11 in Deardorff (1980)
          if (buoy_sgs <= 0.0) then
            smix = grd
          else
            smix = min(grd,max(0.1*grd, 0.76*sqrt(tke(i,j,k)/(buoy_sgs+1.e-10))))
          end if

          Cee = Cek* (pt19 + pt51*smix/grd)

          wrk   = 0.5 * wrk * (prnum(i,j,ku) + prnum(i,j,kd))

          a_prod_sh = min(min(tkhmax,wrk)*def2(i,j,k),0.1)    ! TKE shear production term

! Semi-implicitly integrate TKE equation forward in time
          wtke = tke(i,j,k)
          wtk2 = wtke
          wrk  = (dtn*Cee)/smixt(i,j,k)
          wrk1 = wtke + dtn*(a_prod_sh+a_prod_bu)

          ! Inflate minimum TKE near surface, and include MF TKE component
          wrk2 = min_tke*(1.+9.*exp(-zl(i,j,k)/100.))+0.5*(tke_mf(i,j,nz-k+1)+tke_mf(i,j,nz-k))
          do itr=1,nitr                        ! iterate for implicit solution
            wtke   = min(max(wrk2, wtke), max_tke)
            a_diss = wrk*sqrt(wtke)            ! Coefficient in the TKE dissipation term
            wtke   = wrk1 / (1.+a_diss)
            wtke   = tkef1*wtke + tkef2*wtk2   ! tkef1+tkef2 = 1.0
            wtk2   = wtke
          enddo

          tke(i,j,k) = min(max(wrk2, wtke), max_tke)

          tscale1(i,j,k) = (dtn+dtn) / a_diss        ! See Eq 8 in BK13 (note typo, flipped num/denom)

          a_diss     = (a_diss/dtn)*tke(i,j,k)    ! TKE dissipation term, epsilon

! TKE budget terms
          tkesbdiss(i,j,k)       = -a_diss
          tkesbshear(i,j,k)      = a_prod_sh
          tkesbbuoy(i,j,k)       = a_prod_bu

        end do ! i loop
      end do   ! j loop
    end do     ! k


    ! Below averages TKE from adjacent levels and subtracts TKE diagnosed from EDMF updrafts
    ! to estimate an environmental TKE on edge. Isotropy from adjacent levels is similarly
    ! averaged, and product of edge isotropy and environmental TKE provides diffusivity.
!    wrk = ck
    ! tkh defined 1:nzm (corresponding to edges 1:nzm), isotropy defined 1:nz, brunt_edge defined 1:nz, tscale1 defined 1:nzm 
    do k=2,nzm
      do j=1,ny
        do i=1,nx
          ! Calculate "return-to-isotropy" eddy dissipation time scale, see Eq. 8 in BK13
          ! ignore stability dependence within the lower CBL, to prevent occasional 
          !wrk = 2./(1./tscale1(i,j,k)+1./tscale1(i,j,k-1))
          wrk = 0.5*(tscale1(i,j,k)+tscale1(i,j,k-1))
!          lambda_zfac = 0.5+0.5*tanh((zl(i,j,k)-0.75*dryzpbl(i,j)-100.)/100) 
          lambda_zfac = 0.5+0.5*tanh((zl(i,j,k)-dryzpbl(i,j)-100.)/100) 
          if (brunt_edge(i,j,k) <= 1e-5) then ! .or. zl(i,j,k).lt.0.7*dryzpbl(i,j)) then
             isotropy(i,j,k) = max(30.,min(max_eddy_dissipation_time_scale,wrk))
          else
             isotropy(i,j,k) = max(30.,min(max_eddy_dissipation_time_scale,wrk/(1.0+lambda*lambda_zfac*brunt_edge(i,j,k)*wrk*wrk)))
          endif
!          if (tke(i,j,k).lt.2e-4) isotropy(i,j,k) = 30.

          wrk1 = ck / prnum(i,j,k)

          tkh(i,j,k) = wrk1*isotropy(i,j,k)*0.5*(tke(i,j,k)+tke(i,j,k-1)) 

          tkh(i,j,k) = min(tkh(i,j,k),tkhmax)
        end do ! i
      end do ! j
    end do ! k
    isotropy(:,:,1) = isotropy(:,:,2)

  end subroutine tke_shoc

  subroutine calc_numbers(RI, PRNUM)
    ! Defines Richardson number and Prandtl number on edges
    real, intent(out), dimension(nx,ny,nz) :: RI
    real, intent(out), dimension(nx,ny,nz) :: PRNUM
    
    real, dimension(nx,ny,nzm-1) :: DU

     DU  = (U(:,:,1:nzm-1) - U(:,:,2:nzm))**2 + &    ! shear on edges
           (V(:,:,1:nzm-1) - V(:,:,2:nzm))**2
     DU  = MAX( SQRT(DU) / adzi(:,:,1:nzm-1), 0.005 )

     RI = 0.0
     RI(:,:,2:nz-1) = ggr*( (THV(:,:,2:nzm) - THV(:,:,1:nzm-1)) / adzi(:,:,1:nzm-1) ) &
                      / ( 0.5*( THV(:,:,1:nzm-1)+THV(:,:,2:nzm) ) * (DU**2) )

     if (SHOCPARAMS%PRNUM.lt.0.) then
        where (RI.le.0. .or. tke_mf(:,:,nz:1:-1).gt.1e-4)
          PRNUM = -1.*SHOCPARAMS%PRNUM
        elsewhere
          ! He et al 2019
!             tmp3de = RI*(1.+6.*RI)
!          PRNUM = (0.9+4.*tmp3de*SQRT(1.-SHOCPARAMS%PRNUM*8.*tmp3de/3.))/(1.+4.*tmp3de)
        ! Han and Bretherton 2019
          PRNUM = -1.*SHOCPARAMS%PRNUM+2.1*MIN(10.,RI) ! limit RI to avoid instability
        end where
     else
        PRNUM = SHOCPARAMS%PRNUM
     end if

  end subroutine calc_numbers


  subroutine tke_shear_prod(def2)

! Calculate TKE shear production term

    real, intent(out):: def2(nx,ny,nzm)

    real    rdzw_up, rdzw_dn, wrku(2), wrkv(2), wrkw(2)
    real    txd(nx,ny)
    integer i,j,k,kb,kc

    do k=1,nzm
      do j=1,ny
        do i=1,nx
          def2(i,j,k) = 0.0
        enddo
      enddo
    enddo

    do k=1,nzm

      kb = k-1
      kc = k+1

      if (k == 1) then

        do j=1,ny
          do i=1,nx
            rdzw_up     = 1./adzi(i,j,kc)
            wrku(1)     = (u(i,j,kc)-u(i,j,k))*rdzw_up
            wrkv(1)     = (v(i,j,kc)-v(i,j,k))*rdzw_up
!           wrkw(1)     = (w(i,j,kc)-w(i,j,k))*rdzw_up
            def2(i,j,1) = wrku(1)*wrku(1) + wrkv(1)*wrkv(1) !+ 2*wrkw(1) * wrkw(1)
            txd(i,j)    = rdzw_up
          enddo
        enddo

      elseif (k < nzm ) then
        do j=1,ny
          do i=1,nx
            rdzw_up     = 1./adzi(i,j,kc)
            rdzw_dn     = txd(i,j)
            wrku(1)     = (u(i,j,kc)-u(i,j,k))*rdzw_up
            wrku(2)     = (u(i,j,k)-u(i,j,kb))*rdzw_dn
            wrkv(1)     = (v(i,j,kc)-v(i,j,k))*rdzw_up
            wrkv(2)     = (v(i,j,k)-v(i,j,kb))*rdzw_dn
!           wrkw(1)     = (w(i,j,kc)-w(i,j,k))*rdzw_up
!           wrkw(2)     = (w(i,j,k)-w(i,j,kb))*rdzw_dn

            def2(i,j,k) = 0.5 * (wrku(1)*wrku(1) + wrku(2)*wrku(2)     &
                               + wrkv(1)*wrkv(1) + wrkv(2)*wrkv(2))  ! &
!                              + wrkw(1)*wrkw(1) + wrkw(2)*wrkw(2)
            txd(i,j)    = rdzw_up
          enddo
        enddo
      else
        do j=1,ny
          do i=1,nx
            rdzw_dn     = txd(i,j)
            wrku(2)     = (u(i,j,k)-u(i,j,kb))*rdzw_dn
            wrkv(2)     = (v(i,j,k)-v(i,j,kb))*rdzw_dn
!           wrkw(2)     = (w(i,j,k)-w(i,j,kb))*rdzw_dn
            def2(i,j,k) = wrku(2)*wrku(2) + wrkv(2)*wrkv(2)  !+ 2*wrkw(2) * wrkw(2)
          enddo
        enddo
      endif

    end do     ! k  loop


  end subroutine tke_shear_prod

  subroutine eddy_length()

! This subroutine computes the turbulent length scale

! Local variables
    real    wrk, wrk1, wrk2, wrk3, eisfac
    integer i, j, k, kk, kl, ku, kb, kc
    real :: z_target, z_transition_width, kludge_weight, kludge_factor

    do k=1,nzm
      kb = k-1
      kc = k+1

      do j=1,ny
        do i=1,nx

          if (k == 1) then
            kb = 1
            kc = 2
            thedz = adzi(i,j,kc)
          elseif (k == nzm) then
            kb = nzm-1
            kc = nzm
            thedz = adzi(i,j,k)
          else
            thedz = (adzi(i,j,kc)+adzi(i,j,k)) !  = (z(k+1)-z(k-1))
          endif
          betdz = bet(i,j,k) / thedz

!          brunt_dry(i,j,k) = (thv(i,j,kc)-thv(i,j,kb))*betdz

! Reinitialize the mixing length related arrays to zero
          smixt(i,j,k)    = 1.0   ! shoc_mod module variable smixt
          brunt(i,j,k)    = 0.0

        enddo
      enddo
    enddo

!Calculate length scale outside of cloud, Eq. 10 in BK13 (Eq. 4.12 in Pete's dissertation)
    do k=1,nzm

      kb = k-1
      kc = k+1

      do j=1,ny
        do i=1,nx

!  vars module variable bet (=ggr/tv0) ; grid module variable  adzi

          if (k == 1) then
            kb = 1
            kc = 2
            thedz = adzi(i,j,kc)
          elseif (k == nzm) then
            kb = nzm-1
            kc = nzm
            thedz = adzi(i,j,k)
            betdze = 0.5*(bet(i,j,k)-bet(i,j,kb)) / adzi(i,j,k)
          else
            thedz = (adzi(i,j,kc)+adzi(i,j,k)) !  = (z(k+1)-z(k-1))
            betdze = 0.5*(bet(i,j,k)-bet(i,j,kb)) / adzi(i,j,k)
          endif
          betdz = bet(i,j,k) / thedz


! Compute local Brunt-Vaisalla frequency

          wrk = qcl(i,j,k) + qci(i,j,k)

! ideally we should use fQi or ice_fraction() from MoistGC here
             omn = qcl(i,j,k) / (wrk+1.e-20) ! Ratio of liquid water to total water

! Latent heat of phase transformation based on relative water phase content
! fac_cond = lcond/cp, fac_fus = lfus/cp

             lstarn = fac_cond + (1.-omn)*fac_fus

! Saturation mixing ratio over water/ice wrt temp  based on relative water phase content
!             qsatt =     omn  * qsatw(tabs(i,j,k),prsl(i,j,k))                &
!                   + (1.-omn) * qsati(tabs(i,j,k),prsl(i,j,k))
             qsatt =     omn  * MAPL_EQsat(tabs(i,j,k),prsl(i,j,k),dtqw)     &
                   + (1.-omn) * MAPL_EQsat(tabs(i,j,k),prsl(i,j,k),dtqi,OverIce=.TRUE.)

! Derivative of saturation mixing ratio over water/ice wrt temp. based on relative water phase content
!             dqsat =     omn  * dtqsatw(tabs(i,j,k),prsl(i,j,k))             &
!                   + (1.-omn) * dtqsati(tabs(i,j,k),prsl(i,j,k))
             dqsat =  omn * dtqw + (1.-omn) * dtqi

             bbb = (1. + epsv*qsatt-wrk-qpl(i,j,k)-qpi(i,j,k)                &
                 + 1.61*tabs(i,j,k)*dqsat) / (1.+lstarn*dqsat)

! Calculate Brunt-Vaisalla frequency using centered differences in the vertical

             brunt(i,j,k) = cld_sgs(i,j,k)*betdz*(bbb*(hl(i,j,kc)-hl(i,j,kb))               &
                          + (bbb*lstarn - (1.+lstarn*dqsat)*tabs(i,j,k))     &
                          * (total_water(i,j,kc)-total_water(i,j,kb))        &
                          + (bbb*fac_cond - (1.+fac_cond*dqsat)*tabs(i,j,k))*(qpl(i,j,kc)-qpl(i,j,kb))  &
                          + (bbb*fac_sub  - (1.+fac_sub*dqsat)*tabs(i,j,k))*(qpi(i,j,kc)-qpi(i,j,kb)) )

             if (k.gt.1) then
             bbb = 0.5*(bbb + (1. + epsv*qsatt-wrk-qpl(i,j,k-1)-qpi(i,j,k-1)                &
                 + 1.61*tabs(i,j,k-1)*dqsat) / (1.+lstarn*dqsat) )
             brunt_edge(i,j,k) = 0.5*(cld_sgs(i,j,k)+cld_sgs(i,j,k-1))*betdz*(bbb*(hl(i,j,k)-hl(i,j,k-1))               &
                          + (bbb*lstarn - (1.+lstarn*dqsat)*tabs(i,j,k))     &
                          * (total_water(i,j,k)-total_water(i,j,k-1))        &
                          + (bbb*fac_cond - (1.+fac_cond*dqsat)*tabs(i,j,k))*(qpl(i,j,k)-qpl(i,j,k-1))  &
                          + (bbb*fac_sub  - (1.+fac_sub*dqsat)*tabs(i,j,k))*(qpi(i,j,k)-qpi(i,j,k-1)) )
             end if

! Find outside-of-cloud Brunt-Vaisalla frequency
! Only unsaturated air, rain and snow contribute to virt. pot. temp.
! liquid/ice moist static energy divided by cp?

             bbb = 1. + epsv*qv(i,j,k) - qpl(i,j,k) - qpi(i,j,k)
             brunt(i,j,k) = brunt(i,j,k) + (1.-cld_sgs(i,j,k))*betdz*( bbb*(hl(i,j,kc)-hl(i,j,kb))                        &
                          + epsv*tabs(i,j,k)*(total_water(i,j,kc)-total_water(i,j,kb)) &
                          + (bbb*fac_cond-tabs(i,j,k))*(qpl(i,j,kc)-qpl(i,j,kb))       &
                          + (bbb*fac_sub -tabs(i,j,k))*(qpi(i,j,kc)-qpi(i,j,kb)) )

! Calc outside-of-cloud on edges
             if (k.gt.1) then
             bbb = 0.5*(bbb + 1. + epsv*qv(i,j,k-1) - qpl(i,j,k-1) - qpi(i,j,k-1))
             brunt_edge(i,j,k) = brunt_edge(i,j,k) + (1.-0.5*(cld_sgs(i,j,k)+cld_sgs(i,j,k-1)))*betdz*( bbb*(hl(i,j,k)-hl(i,j,k-1))                        &
                          + epsv*tabs(i,j,k)*(total_water(i,j,k)-total_water(i,j,k-1)) &
                          + (bbb*fac_cond-tabs(i,j,k))*(qpl(i,j,k)-qpl(i,j,k-1))       &
                          + (bbb*fac_sub -tabs(i,j,k))*(qpi(i,j,k)-qpi(i,j,k-1)) )
             end if

! Reduction of mixing length in the stable regions (where B.-V. freq. > 0) is required.
! Here we find regions of Brunt-Vaisalla freq. > 0 for later use.

            if (brunt(i,j,k) < 1e-5 .or. zl(i,j,k).lt.0.75*dryzpbl(i,j)) then
              brunt2(i,j,k) = bruntmin
            else
              brunt2(i,j,k) = brunt(i,j,K)
            endif

          end do

        end do
      end do
      brunt_edge(:,:,1) = brunt_edge(:,:,2)
      brunt_edge(:,:,nz) = brunt_edge(:,:,nzm)
      brunt2(:,:,1) = brunt2(:,:,2)
      brunt2(:,:,nzm) = brunt2(:,:,nzm-1)


      !=========== Length scale calculations ===========
      ! Based on Eq. 10 in BK13 (Eq. 4.12 in Pete's dissertation)
      do k=1,nzm-1
        do j=1,ny
          do i=1,nx

             tkes = sqrt(tke(i,j,k))

             !----------------------------------
             ! calculate parcel mixing length
             !----------------------------------
             kk = k
             wrk = thv(i,j,k)+0.2  ! upward T perturbation
             do while (kk.lt.nzm .and. wrk .gt. thv(i,j,kk) )
               kk = kk+1
             end do
             kk = kk-1

             if (abs(thv(i,j,kk+1)-thv(i,j,kk)).gt.0.01) then
                l_par(i,j,k) = zl(i,j,kk) + max(0.,(wrk-thv(i,j,kk))* &
                               (zl(i,j,kk+1)-zl(i,j,kk)) / (thv(i,j,kk+1)-thv(i,j,kk)))
             else
                l_par(i,j,k) = zl(i,j,kk)
             end if
              
             kk = k
             wrk = thv(i,j,k)-0.2  ! downward T perturbation
             do while (kk .gt. 1 .and. wrk .lt. thv(i,j,kk))
               kk = kk-1
             end do
             if ( kk.eq.1 .and. wrk.lt.thv(i,j,1) ) kk = kk-1
             kk = kk+1
             if (abs(thv(i,j,kk+1)-thv(i,j,kk)).gt.0.01) then
                l_par(i,j,k) = l_par(i,j,k) - zl(i,j,kk) + max(0.,(thv(i,j,kk)-wrk)* &
                               (zl(i,j,kk+1)-zl(i,j,kk))/(thv(i,j,kk+1)-thv(i,j,kk)))
             else
                l_par(i,j,k) = l_par(i,j,k) - zl(i,j,kk)
             end if
             l_par(i,j,k) = max(min(l_par(i,j,k),1500.),25.)  


             if ( shocparams%LENOPT .lt. 4 ) then

                 ! Surface length scale, following Olson et al 2026
                 if (lobukhov(i,j).gt.0.1) then
                    smixt1(i,j,k) = vonk*zl(i,j,k)*shocparams%LENFAC1 / (1.+3.*zl(i,j,k)/lobukhov(i,j))
                 else if (lobukhov(i,j).lt.-0.1) then
                    smixt1(i,j,k) = vonk*zl(i,j,k)*shocparams%LENFAC1 * (1.-10.*zl(i,j,k)/lobukhov(i,j))**0.2
                 else
                    smixt1(i,j,k) = vonk*zl(i,j,k)*shocparams%LENFAC1
                 end if
!                 smixt1(i,j,k) = sqrt(400.*tkes*vonk*zl(i,j,k))*shocparams%LENFAC1  ! original SHOC, includes TKE

                 ! Turbulent length scale
                 smixt2(i,j,k) = sqrt(l_par(i,j,k)*400.*tkes)*shocparams%LENFAC2
                 if (shocparams%EISFAC2 /= 0.) then
                    eisfac = 1.+(1.-FRLAND(i,j))*shocparams%EISFAC2*0.5*(1.+tanh(0.5*(eis(i,j)-6.)))
                    smixt2(i,j,k) = smixt2(i,j,k)*eisfac
                 end if

                 ! Stability length scale
                 ! Smoothly reduce sensitivity to stability within dry CBL or SBL,
                 ! but retain full sensitivity in free atmosphere. This replaces
                 ! the original step-function 'kludge' with a continuous tanh 
                 ! transition to prevent numerical shock at the boundary layer top.
                 ! Determine the dynamically blended threshold height
                 z_target = max(500.0, 0.75 * dryzpbl(i,j))
                 ! Set the vertical window width over which the transition occurs (e.g., 100 meters)
                 z_transition_width = 100.0 
                 ! Calculate a smooth weight: 1.0 well below z_target, 0.0 well above
                 kludge_weight = 0.5 * (1.0 - tanh((zl(i,j,k) - z_target) / z_transition_width))
                 ! Scale the multiplier smoothly from 4.0 down to 1.0
                 kludge_factor = 1.0 + 3.0 * kludge_weight
                 smixt3(i,j,k) = max(0.05,tkes) * kludge_factor * shocparams%LENFAC3 / (sqrt(brunt2(i,j,k)))
                 if (shocparams%EISFAC3 /= 0.) then
                    eisfac = 1.+(1.-FRLAND(i,j))*shocparams%EISFAC3*0.5*(1.+tanh(0.5*(eis(i,j)-6.)))
                    smixt3(i,j,k) = smixt3(i,j,k)*eisfac
                 end if

                 ! Limit component length scales to less than maximum
                 smixt1(i,j,k) = min(max_eddy_length_scale,smixt1(i,j,k))
                 smixt2(i,j,k) = min(max_eddy_length_scale,smixt2(i,j,k))
                 smixt3(i,j,k) = min(max_eddy_length_scale,smixt3(i,j,k))
                    
                 !=== Combine component length scales ===
                 if (shocparams%LENOPT .eq. 1) then  ! JPL blending approach (w/SHOC length scales)
                      wrk1 = SQRT(3./(1./smixt2(i,j,k)**2+1./smixt3(i,j,k)**2))
                      if (zl(i,j,k).lt.300.) then
                         smixt(i,j,k) = wrk1 + (smixt1(i,j,k)-wrk1)*exp(-(zl(i,j,k)/100.))
                      else
                         smixt(i,j,k) = wrk1
                      end if
                 else if (shocparams%LENOPT .eq. 2) then  ! Harmonic mean
                    smixt(i,j,k) = 3./(1./smixt1(i,j,k)+1./smixt2(i,j,k)+1./smixt3(i,j,k))
                 else if (shocparams%LENOPT .eq. 3) then  ! SHOC classic approach
                    smixt(i,j,k) = SQRT(3./(1./smixt1(i,j,k)**2+1./smixt2(i,j,k)**2+1./smixt3(i,j,k)**2))
                 end if
           else if (shocparams%LENOPT .eq. 4) then  ! JPL Length scale (Suselj et al 2012)
              wrk2 = 1.0/(400.*tkes)
              wrk3 = sqrt(brunt2(i,j,k))/(0.7*tkes)
              wrk1 = 1.0/(wrk2+wrk3)
              smixt(i,j,k) = 3.3*shocparams%LENFAC1*(wrk1 + (vonk*zl(i,j,k)-wrk1)*exp(-zl(i,j,k)/(0.1*dryzpbl(i,j))))
              smixt1(i,j,k) = 3.3*shocparams%LENFAC1/wrk2
              smixt2(i,j,k) = 3.3*shocparams%LENFAC1/wrk3
              smixt3(i,j,k) = 3.3*shocparams%LENFAC1*vonk*zl(i,j,k)
           end if

           ! Enforce minimum and maximum length scales, and reduce final
           ! length scale exponentially with height above the dry CBL.
           smixt(i,j,k) = max(min_eddy_length_scale,smixt(i,j,k))
           if (zl(i,j,k).gt.dryzpbl(i,j)) smixt(i,j,k) = smixt(i,j,k)*(0.025+0.975*exp(-(zl(i,j,k)-dryzpbl(i,j))/3000.))
        end do
      end do
    end do
    smixt(:,:,nzm) = smixt(:,:,nzm-1)
    smixt1(:,:,nzm) = smixt1(:,:,nzm-1)
    smixt2(:,:,nzm) = smixt2(:,:,nzm-1)
    smixt3(:,:,nzm) = smixt3(:,:,nzm-1)

  end subroutine eddy_length

 end subroutine run_shoc


 subroutine update_moments( IM, JM, LM, & ! in
                             DT,       &  ! in
                             SH,       &  ! in
                             EVAP,     &  ! in
                             AREA,     &  ! in
                             ZPBL,     &  ! in
                             ZL,       &  ! in
                             ZLE,      &  ! in
                             KH,       &  ! in
                             BRUNT,    &  ! in
                             TKE,      &  ! in
                             ISOTROPY, &  ! in
                             QT,       &  ! in
                             HL,       &  ! in
                             MFFRC,    &  ! in
                             MFQT3,    &  ! in
                             MFHL3,    &  ! in
                             MFW2,     &  ! in
                             MFW3,     &  ! in
                             MFWQT,    &  ! in
                             MFWHL,    &  ! in
                             MFHLQT,   &  ! in
                             WQT_DC,   &  ! in
                             PDF_A,    &  ! inout
                             qt2,      &  ! inout
                             qt3,      &  ! inout
                             hl2,      &  ! out
                             hl3,      &  ! out
                             w2,       &  ! out
                             w3,       &  ! out
                             hlqt,     &  ! out
                           doprogqt2,  &  ! tuning parameters
                           hl2tune,    &
                           qt2tune,    &
                           hlqt2tune,  &
                           skew_tgen,  &
                           skew_tdis,  &
                           qt2_tdis,  &
                           free_atm_qt2 )


    integer, intent(in   ) :: IM, JM, LM       ! dimensions
    real,    intent(in   ) :: DT               ! timestep [s]
    real,    intent(in   ) :: SH   (IM,JM)     ! surface sensible heat flux
    real,    intent(in   ) :: EVAP (IM,JM)     ! surface evaporation
    real,    intent(in   ) :: AREA (IM,JM)     ! grid box area [m2]
    real,    intent(in   ) :: ZPBL (IM,JM)     ! grid box area [m2]
    real,    intent(in   ) :: ZL   (IM,JM,LM)  ! heights [m]
    real,    intent(in   ) :: ZLE  (IM,JM,0:LM)  ! edge heights [m]
    real,    intent(in   ) :: KH   (IM,JM,0:LM)  ! diffusivity
    real,    intent(in   ) :: BRUNT(IM,JM,LM)  ! Brunt-Vaisala frequency
    real,    intent(in   ) :: TKE  (IM,JM,LM)  ! turbulent kinetic energy
    real,    intent(in   ) :: ISOTROPY(IM,JM,0:LM)  ! isotropy timescale
    real,    intent(in   ) :: QT   (IM,JM,LM)  ! total water
    real,    intent(in   ) :: HL   (IM,JM,LM)  ! liquid water static energy
    real,    intent(in   ) :: MFFRC(IM,JM,LM)  ! mass flux area fraction
    real,    intent(in   ) :: MFQT3(IM,JM,LM)  !
    real,    intent(in   ) :: MFHL3(IM,JM,LM)  !
    real,    intent(in   ) :: MFW2 (IM,JM,LM)  !
    real,    intent(in   ) :: MFW3 (IM,JM,LM)  !
    real,    intent(in   ) :: MFWQT(IM,JM,0:LM)  !
    real,    intent(in   ) :: MFWHL(IM,JM,0:LM)  !
    real,    intent(in   ) :: MFHLQT(IM,JM,LM) !
    real,    intent(in   ) :: WQT_DC(IM,JM,0:LM)  !
    real,    intent(inout) :: PDF_A(IM,JM,LM)  ! first plume area fraction
    real,    intent(inout) :: qt2  (IM,JM,LM)  ! total water variance
    real,    intent(inout) :: qt3  (IM,JM,LM)  ! third moment of total water
    real,    intent(  out) :: hl2  (IM,JM,LM)  ! liquid water static energy variance
    real,    intent(  out) :: hl3  (IM,JM,LM)  ! third moment static energy
    real,    intent(  out) :: w2   (IM,JM,LM)  ! vertical velocity variance
    real,    intent(  out) :: w3   (IM,JM,LM)  ! third moment vertical velocity
    real,    intent(  out) :: hlqt (IM,JM,LM)  ! total water, static energy covariance

    real,    intent(in   ) :: HL2TUNE,     &   ! tuning parameters
                              HLQT2TUNE,   &
                              QT2TUNE,     &
                              SKEW_TGEN,   &
                              SKEW_TDIS,   &
                              QT2_TDIS

    real,    intent(in   ) :: FREE_ATM_QT2 (IM,JM)   ! free-atmosphere QT std-dev target (fraction of QT), may vary with regime

    integer, intent(in   ) :: DOPROGQT2   ! prognostic QT2 switch

    real, parameter :: HL2MIN = 0.0005
    real, parameter :: HL2MAX = 0.25

    ! Local variables
    integer :: k, kd, ku
    real, dimension(IM,JM) :: wrk1, wrk2, wrk3
    real, dimension(IM,JM) :: sm, onemmf
    real :: t3gen, t3dis, pagen, padis, t2fa
    real, dimension(IM,JM,0:LM) :: qt2prod_edge, &
                                   hl2_edge, &
                                   hlqt_edge,&
                                   qtgrad


    ! time scales of the second and third moments (defaults: the single SKEW_TGEN / SKEW_TDIS pair)
    t3gen = SKEW_TGEN ; if (shocparams%QT3_TGEN  > 0.) t3gen = shocparams%QT3_TGEN
    t3dis = SKEW_TDIS ; if (shocparams%QT3_TDIS  > 0.) t3dis = shocparams%QT3_TDIS
    pagen = SKEW_TGEN ; if (shocparams%PDFA_TGEN > 0.) pagen = shocparams%PDFA_TGEN
    padis = SKEW_TDIS ; if (shocparams%PDFA_TDIS > 0.) padis = shocparams%PDFA_TDIS
    t2fa  = SKEW_TGEN ; if (shocparams%QT2_TAUFA > 0.) t2fa  = shocparams%QT2_TAUFA

    ! Initial calculations on edges
    do k=1,LM-1
        wrk1 = 1.0 / (ZL(:,:,k)-ZL(:,:,k+1))
        wrk3 = KH(:,:,k) * wrk1

        sm   = 0.5*ISOTROPY(:,:,k)*wrk1*wrk3 !Tau*Kh/dz^2

        ! SGS vertical flux liquid/ice water static energy. Eq 1 in BK13
        wrk1            = HL(:,:,k) - HL(:,:,k+1)

        ! Second moment of liquid/ice water static energy. Eq 4 in BK13
        hl2_edge(:,:,k) = HL2TUNE * 0.5*ISOTROPY(:,:,k) * (wrk3*wrk1-MFWHL(:,:,k)) &
                          * min(0.01,wrk1/(ZL(:,:,k)-ZL(:,:,k+1))) ! limit gradient to 1K/100m

        ! Total water gradient
        ! Here we limit very large negative gradients to 15%/100m
        ! to avoid excessive QT2 production in stratocumulus layers.
        wrk2 = (QT(:,:,k) - QT(:,:,k+1))
        qtgrad(:,:,k)   = max(-0.0015*qt(:,:,k+1),wrk2 / (ZL(:,:,k)-ZL(:,:,k+1))) 

        ! Mean gradient production of total water variance, with and without MF contribution
        qt2prod_edge(:,:,k) = (KH(:,:,k)*qtgrad(:,:,k)-shocparams%MFQTFAC*MFWQT(:,:,k)-0.*WQT_DC(:,:,k))*qtgrad(:,:,k)

        ! Covariance of total water mixing ratio and liquid/ice water static energy.  Eq 5 in BK13
        hlqt_edge(:,:,k) = HLQT2TUNE * sm * wrk1 * wrk2
    end do

    ! set lower boundary conditions
    hl2_edge(:,:,LM)  = hl2_edge(:,:,LM-1)
    qt2prod_edge(:,:,LM)  = qt2prod_edge(:,:,LM-1)
    hlqt_edge(:,:,LM) = hlqt_edge(:,:,LM-1)


    ! value to relax QT2 above PBL, based on grid area
    wrk3 = FREE_ATM_QT2*SQRT(SQRT(AREA/1.e10))

    ! Full level calculations
    do k=1,LM
        kd = k-1
        ku = k
        if (k==1) kd = k

        onemmf = 1.0 - MFFRC(:,:,k)

        w2(:,:,k) = 1./(1./(0.667*TKE(:,:,k))+100./zl(:,:,k))
        
        hl2(:,:,k) = 0.5*( hl2_edge(:,:,kd) + hl2_edge(:,:,ku) )

        wrk1 = 0.5*(qt2prod_edge(:,:,kd)+qt2prod_edge(:,:,ku))
        if (DOPROGQT2 /= 0) then
           ! Above the PBL, relax prognostic QT std dev to a specified fraction
           ! of the mean total water.
           where (zl(:,:,k).gt.zpbl+500. .and. mffrc(:,:,k).lt.1e-4)
              wrk2 = (wrk3*qt(:,:,k))**2
           elsewhere
              wrk2 = 0.
           end where
           if (shocparams%KHFAC > 0.) then
              qt2(:,:,k) = (qt2(:,:,k)+(wrk1+wrk2/QT2_TDIS)*DT) / (1. + DT*(1./QT2_TDIS+shocparams%KHFAC*KH(:,:,k)/1.e4))
           else
              qt2(:,:,k) = (qt2(:,:,k)+(wrk1+wrk2/QT2_TDIS)*DT) / (1. + DT/QT2_TDIS)
           end if
        else
           qt2(:,:,k) = QT2TUNE*t2fa*wrk1
        end if

        hlqt(:,:,k) = onemmf*0.5*( hlqt_edge(:,:,kd) + hlqt_edge(:,:,ku) ) + MFHLQT(:,:,k)

        ! Restrict QT variance (default 2-25% of total water)
        qt2(:,:,k) = max(min(qt2(:,:,k),(shocparams%QT2HI*QT(:,:,k))**2),(shocparams%QT2LO*QT(:,:,k))**2)
        ! Restrict HL variance
        hl2(:,:,k) = max(min(hl2(:,:,k),HL2MAX),HL2MIN)

        ! Ensure realizibility
        hlqt(:,:,k) = sign( min( abs(hlqt(:,:,k)), sqrt(hl2(:,:,k)*qt2(:,:,k)) ), hlqt(:,:,k) )

    end do
       
    ! Update PDF_A and third moments
    if (DOPROGQT2 /= 0) then
       if (padis.gt.0.) then
         if (shocparams%KHFAC > 0.) then
           pdf_a = (pdf_a+mffrc*DT/pagen)/(1.+DT*(1./padis+shocparams%KHFAC*KH(:,:,1:LM)/1.e4))
         else
           pdf_a = (pdf_a+mffrc*DT/pagen)/(1.+DT/padis)
         end if
       else
         pdf_a = pdf_a/(1.-DT/padis)
       end if
       where (mffrc.gt.pdf_a)
         pdf_a = mffrc
       end where
       if (shocparams%KHFAC > 0.) then
         qt3 = ( qt3 + max(MFQT3,0.)*DT/t3gen ) / ( 1. + DT*(1./t3dis+shocparams%KHFAC*KH(:,:,1:LM)/1.e4) )
       else
         qt3 = ( qt3 + max(MFQT3,0.)*DT/t3gen ) / ( 1. + DT/t3dis )
       end if
    else
       pdf_a = mffrc
       qt3 = max(MFQT3,0.) 
    end if
    pdf_a = min(0.5,max(0.,pdf_a))

    if (shocparams%QT3FIX /= 0) then
       qt3 = min(qt3,10.*qt2**1.5)
    else
       qt3 = min(( qt3 + max(MFQT3,0.)*DT/t3gen ) / ( 1. + DT/t3dis ),10.*qt2**1.5)
    end if
    hl3 = max(MFHL3,-10.*hl2**1.5)
    w3  = MFW3

 end subroutine update_moments

end module shoc
