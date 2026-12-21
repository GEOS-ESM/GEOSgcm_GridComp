import dace
from ndsl import NDSLRuntime, OptimizationConfig, QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.dsl.gt4py import BACKWARD, FORWARD, PARALLEL, K, computation, erfc, exp, float32, int32, int64, interval, isnan, log, sqrt, tanh, erf
from ndsl.dsl.typing import Bool, BoolFieldIJ, Float, FloatField, FloatFieldIJ, IntField, IntFieldIJ, Int

from pyTurbulence.SHOCMF.config import SHOCMFConfiguration
from pyTurbulence.SHOCMF.locals import EDMFLocals
from pyTurbulence.SHOCMF.state import SHOCMFState
from pyTurbulence.SHOCMF.shocmf_functions import condensation_edmfA, condensation_edmf
import pyTurbulence.constants as constants
from pyTurbulence.field_types import (
    FloatField_UpdraftProperties,
    IntField_UpdraftProperties,
)
from pyTurbulence.SHOCMF.types import IntFieldIJ_Seed, THE_SEED_SIZE
from pyMoist.saturation_tables.tables.liquid_exact import liquid_exact
from pyMoist.saturation_tables.tables.ice_exact import ice_exact
from pyMoist.saturation_tables.formulation import SaturationFormulation
from pyMoist.saturation_tables.tables.constants import IceExactConstants, LiquidExactConstants
from pyMoist.saturation_tables import GlobalTable_saturation_tables, get_saturation_vapor_pressure_table
from pyMoist.saturation_tables.saturation_specific_humidity_functions import saturation_specific_humidity


# NOTE: Add stencil for computing calc_avg_diag

#    calc_avg_diag = (associated(dry_w3)   .or. associated(moist_w3)   .or. &
#                     associated(dry_qt3)  .or. associated(moist_qt3)  .or. &
#                     associated(dry_thl3) .or. associated(moist_thl3) .or. &
#                     associated(dry_u3)   .or. associated(moist_u3)   .or. &
#                     associated(dry_v3)   .or. associated(moist_v3)   .or. &
#                     associated(moist_qc3) )
#
#    if (calc_avg_diag) then
#       if (associated(dry_w3))     dry_w3     = mapl_undef
#       if (associated(moist_w3))   moist_w3   = mapl_undef
#       if (associated(dry_qt3))    dry_qt3    = mapl_undef
#       if (associated(moist_qt3))  moist_qt3  = mapl_undef
#       if (associated(dry_thl3))   dry_thl3   = mapl_undef
#       if (associated(moist_thl3)) moist_thl3 = mapl_undef
#       if (associated(dry_u3))     dry_u3     = mapl_undef
#       if (associated(moist_u3))   moist_u3   = mapl_undef
#       if (associated(dry_v3))     dry_v3     = mapl_undef
#       if (associated(moist_v3))  moist_v3    = mapl_undef
#       if (associated(moist_qc3))  moist_qc3  = mapl_undef
#    end if

def initialize_edmf_outputs_k_interface(
    dry_a3: FloatField,
    moist_a3: FloatField,
    aw3: FloatField,
    aws3: FloatField,
    awqv3: FloatField,
    awql3: FloatField,
    awqi3: FloatField,
    awu3: FloatField,
    awv3: FloatField,
    mfwqt: FloatField,
    mfwhl: FloatField,
    mftke: FloatField,
    edmfmf: FloatField,
    ae3: FloatField,
):
    with computation(PARALLEL), interval(...):
        dry_a3 = 0.0
        moist_a3 = 0.0
        aw3 = 0.0
        aws3 = 0.0
        awqv3 = 0.0
        awql3 = 0.0
        awqi3 = 0.0
        awu3 = 0.0
        awv3 = 0.0
        mfwqt = 0.0
        mfwhl = 0.0
        mftke = 0.0
        edmfmf = 0.0
        ae3 = 1.0


def initialize_edmf_outputs_k_dim(
    buoyf: FloatField,
    mfw2: FloatField,
    mfw3: FloatField,
    mfqt3: FloatField,
    mfhl3: FloatField,
    mfhlqt: FloatField,
    dqrdt: FloatField,
    dqsdt: FloatField,
):
    with computation(PARALLEL), interval(...):
        buoyf = 0.0
        mfw2 = 0.0
        mfw3 = 0.0
        mfqt3 = 0.0
        mfhl3 = 0.0
        mfhlqt = 0.0
        dqrdt = 0.0
        dqsdt = 0.0

def setup_inputs(
    pblh2: FloatFieldIJ,
    thv3: FloatField,
    tke3: FloatField,
    wqt2: FloatFieldIJ,
    wthl2: FloatFieldIJ,
    zlo3: FloatField,
    zw3: FloatField,
    entx: FloatField,
    pblh: FloatFieldIJ,
    tmp_solver: FloatFieldIJ,
    wqt: FloatFieldIJ,
    wthl: FloatFieldIJ,
    wthv: FloatFieldIJ,
):
    from __externals__ import k_end

    with computation(PARALLEL), interval(...):
        # NOTE: Need to revisit this
        # if (associated(entx) then entx = constants.MAPL_UNDEF
        entx = constants.MAPL_UNDEF

    with computation(FORWARD), interval(0,1):

        wthl=wthl2/constants.cp
        wqt=wqt2
        pblh=pblh2
        pblh=max(pblh,constants.pblhmin)
        wthv=wthl+constants.MAPL_EPSILON*thv3.at(K=k_end)*wqt

        tmp_solver = 0.
        tmp2 = 0.
        k_idx = k_end

        while zlo3.at(K=k_idx)<100. and k_idx>1:
            tmp2 = tmp2 + (zw3.at(K=k_idx-1)-zw3.at(K=k_idx))
            tmp_solver = tmp_solver+tke3.at(K=k_idx)*(zw3.at(K=k_idx-1)-zw3.at(K=k_idx))
            k_idx = k_idx-1

        tmp_solver = tmp_solver/tmp2  

def initialize_updraft_properties(
    wthv: FloatFieldIJ,
    tmp_solver: FloatFieldIJ,
    phis: FloatFieldIJ,
    nup2: IntFieldIJ,
    UPW: FloatField_UpdraftProperties,
    UPTHL: FloatField_UpdraftProperties,
    UPTHV: FloatField_UpdraftProperties,
    UPQT: FloatField_UpdraftProperties,
    UPA: FloatField_UpdraftProperties,
    UPU: FloatField_UpdraftProperties,
    UPV: FloatField_UpdraftProperties,
    UPQI: FloatField_UpdraftProperties,
    UPQL: FloatField_UpdraftProperties,
):
    from __externals__ import NUP

    with computation(FORWARD), interval(0, 1):
        if wthv > 0.0 and tmp_solver > 0.05 and phis < 3e4:
            nup2 = NUP

    with computation(PARALLEL), interval(...):
        if wthv > 0.0 and tmp_solver > 0.05 and phis < 3e4:
            idx = 0
            while idx < nup2:
                UPW[0,0,0][idx] = 0.0
                UPTHL[0,0,0][idx] = 0.0
                UPTHV[0,0,0][idx] = 0.0
                UPQT[0,0,0][idx] = 0.0
                UPA[0,0,0][idx] = 0.0
                UPU[0,0,0][idx] = 0.0
                UPV[0,0,0][idx] = 0.0
                UPQI[0,0,0][idx] = 0.0
                UPQL[0,0,0][idx] = 0.0
                idx = idx + 1


def estimate_scale_height(
    wthv: FloatFieldIJ,
    tmp_solver: FloatFieldIJ,
    phis: FloatFieldIJ,
    ENT: FloatField_UpdraftProperties,
    QR: FloatField,
    QS: FloatField,
    pw3: FloatField,
    t3: FloatField,
    wqt: FloatFieldIJ,
    qv3: FloatField,
    zlo3: FloatField,
    L0: FloatFieldIJ,
    pmid: FloatField,
    esx: GlobalTable_saturation_tables,
    ztop: FloatFieldIJ,
    zw3: FloatField,
    z: FloatField,
):
    from __externals__ import ET, L0_EDMF, L0fac, k_end

    with computation(FORWARD), interval(...):
        stop_loop: BoolFieldIJ = False
        if wthv > 0.0 and tmp_solver>0.05 and phis < 3e4:
            idx = 0
            while idx < 10:
                ENT[0,0,0][idx] = 0.0
                idx = idx+1

            QR = 0.0
            QS = 0.0

            if ET == 2:
                pmid = 0.5*(pw3+pw3[0,0,1])
                z = zlo3-zw3.at(K=k_end+1)
                wstar: FloatFieldIJ=max(0.1,(constants.MAPL_GRAV*wthv*1e3/t3.at(K=k_end))**(1./3.)) 
                qstar: FloatFieldIJ=max(0.,wqt)/wstar
                thstar: FloatFieldIJ=max(0.,wthv)/wstar

                sigmaQT: FloatFieldIJ=2.0*qstar
                sigmaTH: FloatFieldIJ=2.0*thstar

                tep: FloatFieldIJ  = t3.at(K=k_end)+max(0.1,sigmaTH) 
                qp: FloatFieldIJ   = qv3.at(K=k_end)+sigmaQT

    with computation(FORWARD), interval(0,1):
        if wthv > 0.0 and tmp_solver>0.05 and phis < 3e4:
            if ET == 2:
                t1: FloatFieldIJ   = t3.at(K=k_end)
                z1: FloatFieldIJ   = z.at(K=k_end)
                ztop: FloatFieldIJ = z.at(K=k_end)

            else: 
                L0 = L0_EDMF

    with computation(BACKWARD), interval(1,-1):
        if wthv > 0.0 and tmp_solver>0.05 and phis < 3e4:
            if ET == 2 and stop_loop == False:
                z2: FloatFieldIJ = z
                t2: FloatFieldIJ = t3
                pp: FloatFieldIJ = pmid

                tep   = tep - constants.MAPL_GRAV*( z2-z1 )/constants.MAPL_CP
                qp    = qp  + (0.7/1000.)*(z2-z1)*(qv3-qp)  
                tep   = tep + (0.7/1000.)*(z2-z1)*(t3-tep)

                qsp, dqsp = saturation_specific_humidity(tep , pp , esx)

                dqp   = max( qp - qsp, 0. )/(1.+(constants.MAPL_ALHL/constants.MAPL_CP)*dqsp )
                qp    = qp - dqp
                tep   = tep  + constants.MAPL_ALHL * dqp/constants.MAPL_CP

                if ( t2*(1.+constants.MAPL_VIREPS*qv3) >= tep*(1.+constants.MAPL_VIREPS*qp)+0.2 ):
                    ztop = 0.5*(z2+z1)
                    stop_loop = True

                if stop_loop == False:
                    z1 = z2
                    t1 = t2

    with computation(FORWARD), interval(0,1):
        if wthv > 0.0 and tmp_solver>0.05 and phis < 3e4:
            if ET == 2:
                L0 = max(min(ztop,2500.),500.) / L0fac

                #NOTE: Need to fix this
                #if (associated(mfdepth)) mfdepth(IH,JH) = ztop
    
    

def flip_variables_k_dim(
    wthv: FloatFieldIJ,
    tmp: FloatFieldIJ,
    phis: FloatFieldIJ,
    ztop: FloatFieldIJ,
    zlo3: FloatField,
    zw3: FloatField,
    zlo: FloatField,
    u3: FloatField,
    u: FloatField,
    v3: FloatField,
    v: FloatField,
    thl3: FloatField,
    thl: FloatField,
    thv3: FloatField,
    thv: FloatField,
    qv3: FloatField,
    qv: FloatField,
    ql3: FloatField,
    ql: FloatField,
    qi3: FloatField,
    qi: FloatField,
    qt: FloatField,
    dp: FloatField,
    pw3: FloatField,
):
    from __externals__ import k_end

    with computation(PARALLEL), interval(...):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                k_inv=k_end-K
                zlo=zlo3.at(K=k_inv)-zw3.at(K=k_end+1)
                u=u3.at(K=k_inv)
                v=v3.at(K=k_inv)
                thl=thl3.at(K=k_inv)
                thv=thv3.at(K=k_inv)
                qv=qv3.at(K=k_inv)
                ql=ql3.at(K=k_inv)
                qi=qi3.at(K=k_inv)

    with computation(FORWARD), interval(...):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                qt  = qv+ql+qi
                k_inv = k_end-K+1
                dp = pw3.at(K=k_inv)-pw3.at(K=k_inv-1)


def flip_variables_k_interface(
    wthv: FloatFieldIJ,
    tmp: FloatFieldIJ,
    phis: FloatFieldIJ,
    ztop: FloatFieldIJ,
    u3: FloatField,
    u: FloatField,
    v3: FloatField,
    v: FloatField,
    thl3: FloatField,
    thl: FloatField,
    qv3: FloatField,
    qv: FloatField,
    ql3: FloatField,
    ql: FloatField,
    qi3: FloatField,
    qi: FloatField,
    ui: FloatField,
    vi: FloatField,
    thli: FloatField,
    qvi: FloatField,
    qli: FloatField,
    qii: FloatField,
    qti: FloatField,
    rhoe: FloatField,
    zw3: FloatField,
    zw: FloatField,
    p: FloatField,
    rhoe3: FloatField,
    pw3: FloatField,
):
    from __externals__ import k_end, DISCRETE

    with computation(FORWARD), interval(...):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                k_inv=k_end-K+1
                if DISCRETE == 0:
                    ui   = 0.5*( u3.at(K=k_inv)   + u3.at(K=k_inv-1) )
                    vi   = 0.5*( v3.at(K=k_inv)   + v3.at(K=k_inv-1) )
                    thli = 0.5*( thl3.at(K=k_inv) + thl3.at(K=k_inv-1) )
                    qvi  = 0.5*( qv3.at(K=k_inv)  + qv3.at(K=k_inv-1) )
                    qli = 0.5*( ql3.at(K=k_inv)  + ql3.at(K=k_inv-1) )
                    qii  = 0.5*( qi3.at(K=k_inv)  + qi3.at(K=k_inv-1) )
                else:
                    ui   = u3.at(K=k_inv-1)
                    vi   = v3.at(K=k_inv-1)
                    thli = thl3.at(K=k_inv-1)
                    qvi = qv3.at(K=k_inv-1)
                    qli  = ql3.at(K=k_inv-1)
                    qii  = qi3.at(K=k_inv-1)

    with computation(FORWARD), interval(-1,None):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                ui[0,0,1]     = u
                vi[0,0,1]    = v
                thli[0,0,1]   = thl
                qvi[0,0,1]    = qv
                qli[0,0,1]    = ql
                qii[0,0,1]    = qi

    with computation(PARALLEL), interval(0,1):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                ui   = u
                vi   = v
                thli = thl
                qvi  = qv
                qli  = ql
                qii  = qi

    with computation(FORWARD), interval(...):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                qti = qvi+qli+qii
                qti[0,0,1] = qvi[0,0,1]+qli[0,0,1]+qii[0,0,1]

    with computation(FORWARD), interval(...):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                k_inv=k_end-K+1
                rhoe = rhoe3.at(K=k_inv)
                zw  = zw3.at(K=k_inv)-zw3.at(K=k_end+1)
                p   = pw3.at(K=k_inv)

    with computation(FORWARD), interval(-1,None):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                k_inv=k_end-K+1
                rhoe[0,0,1] = rhoe3.at(K=k_inv-1)
                zw[0,0,1]  = zw3.at(K=k_inv-1)-zw3.at(K=k_end+1)
                p[0,0,1]= pw3.at(K=k_inv-1)


def compute_entrainment(
    nup2: IntFieldIJ,
    L0: FloatFieldIJ,
    zw: FloatField,
    thl: FloatField,
    wthv: FloatFieldIJ,
    tmp_solver: FloatFieldIJ,
    phis: FloatFieldIJ,
    ztop: FloatFieldIJ,
    the_seed: IntFieldIJ_Seed,
    ENTi: IntField_UpdraftProperties,
    ENTf: FloatField_UpdraftProperties,
    ENT: FloatField_UpdraftProperties,
):
    from __externals__ import ENTRAIN, ENT0, STOCHFRAC

    # Poisson sampling is deferred; ENTi is supplied by the caller for now.
    with computation(FORWARD), interval(0, 1):
        if wthv > 0.0 and tmp_solver > 0.05 and phis < 3e4:
            if ztop > 100.0:
                thl100 = 100.0 * thl
                thl100_next = 100.0 * thl[0, 0, 1]
                seed1: Int = int32(
                    1_000_000 * (thl100 - int32(thl100))
                )
                seed2: Int = int32(
                    1_000_000 * (thl100_next - int32(thl100_next))
                )
                if seed1 == 0:
                    seed1 = 5
                if seed2 == 0:
                    seed2 = -5
                the_seed[0, 0][0] = seed1
                the_seed[0, 0][1] = seed2

    # poisson(ENTf, ENTi, the_seed[0, 0])

    with computation(PARALLEL), interval(...):
        if wthv > 0.0 and tmp_solver > 0.05 and phis < 3e4:
            if ztop > 100.0:
                dz = zw[0, 0, 1] - zw
                idx = 0
                while idx < nup2:
                    ENTf[0, 0, 0][idx] = dz / L0

                    if L0 > 0.0:
                        if ENTRAIN == 0 or ENTRAIN == 4:
                            ENT[0, 0, 0][idx] = (
                                (1.0 - STOCHFRAC) * ENT0 / L0
                                + STOCHFRAC
                                * float32(ENTi[0, 0, 0][idx])
                                * ENT0
                                / dz
                            )
                            if zw[0,0,1] > 2500.0:
                                ENT[0, 0, 0][idx] = ENT[0, 0, 0][idx] * (
                                    1.0 + (zw[0,0,1] - 2500.0) / 500.0
                                )
                    else:
                        ENT[0, 0, 0][idx] = 0.0

                    idx = idx + 1

def surface_conditions(
    wmin: FloatFieldIJ,
    wmax: FloatFieldIJ,
    p: FloatField,
    exfh: FloatField,
    exf: FloatField,
    wthv: FloatFieldIJ,
    pblh: FloatFieldIJ,
    tmp: FloatFieldIJ,
    phis: FloatFieldIJ,
    ztop: FloatFieldIJ,
    wqt: FloatFieldIJ,
    wthl: FloatFieldIJ,
    sigmaW: FloatFieldIJ,
    sigmaQT: FloatFieldIJ,
    sigmaTH: FloatFieldIJ,
):
    from __externals__ import AlphaW, AlphaQT, AlphaTH, pwmin, pwmax

    with computation(PARALLEL), interval(...):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                exfh=(p/constants.MAPL_P00)**constants.MAPL_KAPPA
                exf=(0.5*(p[0,0,1]+p)/constants.MAPL_P00)**constants.MAPL_KAPPA

    with computation(FORWARD), interval(-1,None):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                exfh[0,0,1]=(p[0,0,1]/constants.MAPL_P00)**constants.MAPL_KAPPA
            
    with computation(FORWARD), interval(0,1):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                wstar: FloatFieldIJ=max(constants.wstarmin,(constants.MAPL_GRAV*wthv*pblh/300.)**(1./3.))
                qstar: FloatFieldIJ=max(0.,wqt)/wstar
                thstar: FloatFieldIJ=max(0.,wthl)/wstar

                sigmaW=AlphaW*wstar
                sigmaQT=AlphaQT*qstar
                sigmaTH=AlphaTH*thstar

                wmin=sigmaW*pwmin
                wmax=sigmaW*pwmax

def identify_inversions(
    wthv: FloatFieldIJ,
    tmp: FloatFieldIJ,
    tmp2: FloatFieldIJ,
    phis: FloatFieldIJ,
    ztop: FloatFieldIJ,
    zlo: FloatField,
    t3: FloatField,
    thv: FloatField,
    wcfac: FloatField,
):
    from __externals__ import k_end, k_start, WCTHRESH

    with computation(FORWARD), interval(0,1):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                stop_loop: BoolFieldIJ = False
                tmp2 = 0.
                kidx: IntFieldIJ = k_start

    with computation(PARALLEL), interval(...):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                wcfac = 0.

    with computation(FORWARD), interval(0,1):
         if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                while zlo.at(K=kidx) < 1500. and stop_loop==False:
                    if t3.at(K=k_end-kidx-1) > t3.at(K=k_end-kidx):
                        tmp2 = thv.at(K=kidx)  
                        stop_loop=True
                    kidx = kidx+1
                    ktmp: IntFieldIJ = kidx

    with computation(FORWARD), interval(...):
         if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                if tmp2 != 0.:
                    while zlo.at(K=ktmp-1) < zlo.at(K=kidx-1)+1e3:
                        ktmp = ktmp+1
                    if K <= kidx-1:
                        wcfac = min(10.,max(0.,thv.at(K=ktmp-1)-thv.at(K=kidx-1)-WCTHRESH))*exp(-(zlo.at(K=kidx-1)-zlo)/200. )

def define_surface_properties(
    nup2: IntFieldIJ,
    qt: FloatField,
    sigmaQT: FloatFieldIJ,
    sigmaTH: FloatFieldIJ,
    sigmaW: FloatFieldIJ,
    thv: FloatField,
    u: FloatField,
    v: FloatField,
    wmax: FloatFieldIJ,
    wmin: FloatFieldIJ,
    wthv: FloatFieldIJ,
    UPA: FloatField_UpdraftProperties,
    UPQT: FloatField_UpdraftProperties,
    UPTHV: FloatField_UpdraftProperties,
    UPU: FloatField_UpdraftProperties,
    UPV: FloatField_UpdraftProperties,
    UPW: FloatField_UpdraftProperties,
    tmp: FloatFieldIJ,
    phis: FloatFieldIJ,
    ztop: FloatFieldIJ,
):
    from __externals__ import UPABUOYDEP

    with computation(FORWARD), interval(0,1):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                idx = 1
                while idx <= nup2:
                    wlv: FloatFieldIJ=wmin+(wmax-wmin)/(float32(nup2))*(float32(idx)-1.)
                    wtv: FloatFieldIJ=wmin+(wmax-wmin)/(float32(nup2))*float32(idx)

                    UPW[0,0,0][idx-1]=min(0.5*(wlv+wtv), 5.)

                    if UPABUOYDEP!=0:
                        UPA[0,0,0][idx-1]=(0.5+0.5*tanh((wthv-0.02)/0.09))*(0.5*erf(wtv/(sqrt(2.)*sigmaW))-0.5*erf(wlv/(sqrt(2.)*sigmaW)))
                    else:
                        UPA[0,0,0][idx-1]=(0.5*erf(wtv/(sqrt(2.)*sigmaW))-0.5*erf(wlv/(sqrt(2.)*sigmaW)))

                    UPU[0,0,0][idx-1]=u
                    UPV[0,0,0][idx-1]=v

                    UPQT[0,0,0][idx-1]=qt+0.32*UPW[0,0,0][idx-1]*sigmaQT/sigmaW
                    UPTHV[0,0,0][idx-1]=thv+0.58*UPW[0,0,0][idx-1]*sigmaTH/sigmaW

                    idx = idx+1




def scale_updraft(
    rhoe: FloatField,
    UPA: FloatField_UpdraftProperties,
    UPW: FloatField_UpdraftProperties,
    dp: FloatField,
    nup2: IntFieldIJ,
    wthv: FloatFieldIJ,
    tmp: FloatFieldIJ,
    phis: FloatFieldIJ,
    ztop: FloatFieldIJ,
):
    from __externals__ import dt

    with computation(FORWARD), interval(0,1):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                idx=0
                total: FloatFieldIJ=0
                while idx < nup2:
                    total = total + rhoe*UPA[0,0,0][idx]*UPW[0,0,0][idx]
                    idx = idx+ 1

                mf: FloatFieldIJ = total

    with computation(FORWARD), interval(0,1):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                factor: FloatFieldIJ = dp/(mf*constants.MAPL_GRAV*dt)
                if factor < 1.0:
                    idx=0
                    while idx < nup2:
                        UPW[0,0,0][idx] = UPW[0,0,0][idx]*factor
                        idx = idx + 1


def total_updraft_flux(
    UPW:FloatField_UpdraftProperties,
    UPA: FloatField_UpdraftProperties,
    UPQT:FloatField_UpdraftProperties,
    UPTHV:FloatField_UpdraftProperties,
    nup2:IntFieldIJ,
    wthv:FloatFieldIJ,
    wqt:FloatFieldIJ,
    qt:FloatField,
    thv:FloatField,
    p: FloatField,
    UPQL: FloatField_UpdraftProperties,
    UPQI: FloatField_UpdraftProperties,
    UPTHL:FloatField_UpdraftProperties,
    esx: GlobalTable_saturation_tables,
    tmp: FloatFieldIJ,
    phis: FloatFieldIJ,
    ztop: FloatFieldIJ,
):
    from __externals__ import ICERAMP

    with computation(FORWARD), interval(0,1):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                QTsrfF: FloatFieldIJ = 0.
                THVsrfF: FloatFieldIJ = 0.
                idx=0
                while idx < nup2:
                    QTsrfF  = QTsrfF +UPW[0,0,0][idx]*UPA[0,0,0][idx]*(UPQT[0,0,0][idx]-qt)
                    THVsrfF = THVsrfF+UPW[0,0,0][idx]*UPA[0,0,0][idx]*(UPTHV[0,0,0][idx]-thv)
                    idx = idx+1

    with computation(FORWARD), interval(0,1):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                if THVsrfF > 0.9*wthv and THVsrfF > 0.1:
                    idx=0
                    while idx < nup2:
                        UPTHV[0,0,0][idx]=(UPTHV[0,0,0][idx]-thv)*0.9*wthv/THVsrfF+thv
                        idx = idx + 1

    with computation(FORWARD), interval(0,1):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                if QTsrfF > 0.9*wqt and wqt > 0.:
                    idx=0
                    while idx < nup2:
                        UPQT[0,0,0][idx]=(UPQT[0,0,0][idx]-qt)*0.9*wqt/QTsrfF+qt
                        idx = idx + 1

    with computation(FORWARD), interval(0,1):
        if wthv > 0.0 and tmp>0.05 and phis < 3e4:
            if ztop > 100.0:
                idx = 0
                while idx < nup2:
                    UPTHL[0,0,0][idx],UPQL[0,0,0][idx],UPQI[0,0,0][idx] = condensation_edmfA(UPTHV[0,0,0][idx], UPQT[0,0,0][idx], p,ICERAMP, esx)
                    idx = idx + 1
   

def integrate_updrafts(
    ENT:FloatField_UpdraftProperties,
    UPA: FloatField_UpdraftProperties,
    UPQT: FloatField_UpdraftProperties,
    UPTHL: FloatField_UpdraftProperties,
    UPTHV: FloatField_UpdraftProperties,
    UPU: FloatField_UpdraftProperties,
    UPW: FloatField_UpdraftProperties,
    UPV: FloatField_UpdraftProperties,
    UPQI: FloatField_UpdraftProperties,
    UPQL: FloatField_UpdraftProperties,
    exfh: FloatField,
    nup2: IntFieldIJ,
    qr: FloatField,
    qs: FloatField,
    qt: FloatField,
    thl: FloatField,
    thv: FloatField,
    u: FloatField,
    v: FloatField,
    wcfac: FloatField,
    zw: FloatField,
    p: FloatField,
    esx: GlobalTable_saturation_tables,
):
    from __externals__ import EntUFac, ICERAMP, PRCPCRIT, WB, WA, WC
    with computation(FORWARD), interval(1,2):
        testvar=0.0
        QCn: FloatFieldIJ = 0.0
        THVn: FloatFieldIJ = 0.0
        wf: FloatFieldIJ = 0.0
    with computation(FORWARD), interval(1,3):
        idx = 0
        while idx < nup2:
            if UPW[0,0,-1][idx] > 0.:
                EntExp: FloatFieldIJ  = exp(-ENT[0,0,-1][idx]*(zw[0,0,0]-zw[0,0,-1]))
                EntExpU: FloatFieldIJ = exp(-ENT[0,0,-1][idx]*(zw[0,0,0]-zw[0,0,-1])*EntUFac)

                QTn: FloatFieldIJ  = qt[0,0,-1]*(1-EntExp)+UPQT[0,0,-1][idx]*EntExp
                THLn: FloatFieldIJ = thl[0,0,-1]*(1-EntExp)+UPTHL[0,0,-1][idx]*EntExp
                Un: FloatFieldIJ   = u[0,0,-1]*(1-EntExpU)+UPU[0,0,-1][idx]*EntExpU
                Vn: FloatFieldIJ   = v[0,0,-1]*(1-EntExpU)+UPV[0,0,-1][idx]*EntExpU

                THVn,QCn,wf=condensation_edmf(QTn,THLn,p,ICERAMP,esx)

                if PRCPCRIT > 0.:
                    QP: FloatFieldIJ = max(0.,QCn-PRCPCRIT)
                    QCn = QCn - QP
                    UPW[0,0,0][idx] = QCn
                    QTn = QTn - QP
                    THLn = THLn + (constants.MAPL_ALHL*wf+(1.-wf)*constants.MAPL_ALHS)/constants.MAPL_CP*QP/exfh[0,0,0]
                    qr[0,0,-1] = qr[0,0,-1] + UPA[0,0,0][idx]*QP*wf
                    qs[0,0,-1] = qs[0,0,-1] + UPA[0,0,0][idx]*QP*(1.-wf)
                   

                B: FloatFieldIJ=constants.MAPL_GRAV*(0.5*(THVn+UPTHV[0,0,-1][idx])/thv[0,0,-1]-1.)
                WP: FloatFieldIJ=WB*ENT[0,0,-1][idx]+WC*wcfac[0,0,-1]
                if WP==0.:
                    Wn2: FloatFieldIJ=UPW[0,0,-1][idx]**2+2.*WA*B*(zw[0,0,0]-zw[0,0,-1])
                else:
                    EntW: FloatFieldIJ=exp(-2.*WP*(zw[0,0,0]-zw[0,0,-1]))
                    Wn2: FloatFieldIJ=EntW*UPW[0,0,-1][idx]**2+(1.-EntW)*WA*B/WP

                if Wn2>0.:
                    #UPW[0,0,0][idx]=sqrt(Wn2)
                    UPTHV[0,0,0][idx]=THVn
                    UPTHL[0,0,0][idx]=THLn
                    UPQT[0,0,0][idx]=QTn
                    UPQL[0,0,0][idx]=QCn*wf
                    UPQI[0,0,0][idx]=QCn*(1.-wf)
                    UPU[0,0,0][idx]=Un
                    UPV[0,0,0][idx]=Vn
                    UPA[0,0,0][idx]=UPA[0,0,-1][idx]
                else:
                    #UPW[0,0,0][idx] = 0.
                    UPA[0,0,0][idx] = 0.

            idx = idx + 1
    

def update_entx(
    nup2: IntFieldIJ,
    UPA: FloatField_UpdraftProperties,
    entx: FloatField,
    ENT: FloatField_UpdraftProperties,
    total: FloatField,
    total1: FloatField,
):
    from __externals__ import k_end
    with computation(PARALLEL), interval(...):
        idx = 0
        while idx < nup2:
            total1 = total1 + UPA[0, 0, 1][idx]
            total = total + (UPA[0, 0, 1][idx] * ENT[0, 0, 0][idx])
            idx = idx + 1

    with computation(BACKWARD), interval(...):
        kidx = k_end-K
        if total1.at(K=kidx) > 0.0:
            entx = total.at(K=kidx) / total1.at(K=kidx)


def check_mass_flux(
    nup2: IntFieldIJ,
    rhoe: FloatField,
    UPA: FloatField_UpdraftProperties,
    UPW: FloatField_UpdraftProperties,
    dp: FloatField,
    qr: FloatField,
    qs: FloatField,
):
    from __externals__ import MFLIMFAC, dt
    
    with computation(FORWARD), interval(...):
        factor: FloatFieldIJ = 1.0
        idx = 0
        mf: FloatFieldIJ = 0
        while idx < nup2:
            mf = mf + (rhoe[0,0,1]*UPA[0,0,1][idx]*UPW[0,0,1][idx])

            if (mf > MFLIMFAC*dp/(constants.MAPL_GRAV*dt)):
                factor = min(factor,MFLIMFAC*dp/(mf*constants.MAPL_GRAV*dt) )

            idx = idx + 1

        UPA = factor*UPA
        qr  = factor*qr
        qs  = factor*qs

def rescale_updraft_properties(
    UPA: FloatField_UpdraftProperties,
    UPW: FloatField_UpdraftProperties,
    nup2: IntFieldIJ,
    qr: FloatField,
    qs: FloatField,
    dqrdt: FloatField,
    dqsdt: FloatField,
    rhoe:FloatField,
    TKE3: FloatField,
    zw: FloatField,
    edmfmf: FloatField,
):
    # NOTE: This stencil validates but needs revisiting
    from __externals__ import k_end, dt
    
    with computation(FORWARD), interval(...):
        factor_out = 0.0

    with computation(FORWARD), interval(...):
        prev_factor = factor_out[0, 0, -1]

        idx = 0
        total: FloatFieldIJ = 0.0
        total_upw: FloatFieldIJ = 0.0
        total3 = 0.0

        while idx < nup2:
            upw_prev = UPW[0, 0, 0][idx]
            upw_curr = UPW[0, 0, 1][idx]

            total_upw = total_upw + upw_prev
            total = total + (
                UPA[0, 0, 0][idx] * upw_prev * upw_prev
                + UPA[0, 0, 1][idx] * upw_curr * upw_curr
            )
            total3 = total3 + UPA[0,0,1][idx]*UPW[0,0,1][idx]
            idx = idx + 1

        tmp = 0.25 * total

        if zw < 200.0 and total_upw > 0.0:
            tmp2 = TKE3.at(K=k_end-K)
            factor_out = min(prev_factor, 0.5 * tmp2 / tmp)
        else:
            factor_out = prev_factor

        if factor_out < 1.:
            #UPA = factor_out*UPA
            qr     = factor_out*qr
            qs     = factor_out*qs

    with computation(BACKWARD), interval(...):
        kidx = k_end-K
        edmfmf = rhoe.at(K=kidx+1)*total3.at(K=kidx)

    with computation(PARALLEL), interval(...):
        kidx = k_end-K
        dqrdt = qr.at(K=kidx)/dt
        dqsdt = qs.at(K=kidx)/dt

def write_updraft_properties(
    dry_a: FloatField,
    moist_a: FloatField,
    nup2: IntFieldIJ,
    UPQL: FloatField_UpdraftProperties,
    UPQI:FloatField_UpdraftProperties,
    UPA: FloatField_UpdraftProperties,
):
    
    with computation(PARALLEL), interval(...):
        dry_a     = 0.
        moist_a   = 0.

    with computation(PARALLEL), interval(...):
        idx = 0
        while idx < nup2: 
            if UPQL[0,0,0][idx]>0. or UPQI[0,0,0][idx]>0.:
                moist_a = moist_a+UPA[0,0,0][idx]
            else:
                dry_a = dry_a+UPA[0,0,0][idx]
            idx = idx + 1
   

def compute_vars_for_solver(
    s_aw: FloatField,
    s_aws: FloatField,
    s_awqv: FloatField,
    s_awql: FloatField,
    s_awqi: FloatField,
    s_awu: FloatField,
    s_awv: FloatField,
    s_buoyf: FloatField,
    s_aqt2: FloatField,
    s_awqt: FloatField,
    s_aw2: FloatField,
    s_aw3: FloatField,
    s_aqt3: FloatField,
    s_ahl3: FloatField,
    s_ahl2: FloatField,
    s_awhl: FloatField,
    s_ahlqt: FloatField,
    nup2: IntFieldIJ,
    UPA: FloatField_UpdraftProperties,
    UPQT: FloatField_UpdraftProperties,
    QTI: FloatField,
    QTE: FloatField,
    UPW: FloatField_UpdraftProperties,
    exfh: FloatField,
    UPTHL: FloatField_UpdraftProperties,
    THLI: FloatField,
    zw: FloatField,
    phis: FloatFieldIJ,
    QLI: FloatField,
    QII: FloatField,
    UPQL: FloatField_UpdraftProperties,
    UPQI: FloatField_UpdraftProperties,
    UPU: FloatField_UpdraftProperties,
    UPV: FloatField_UpdraftProperties,
    UI: FloatField,
    VI: FloatField,
    QVI: FloatField,
    mftke: FloatField,
    UPTHV: FloatField_UpdraftProperties,
    THV: FloatField,
    exf: FloatField,
):
    from __externals__ import IMPLICIT, k_end, k_start

    with computation(PARALLEL), interval(...):
        s_aw   = 0.
        s_aws  = 0.
        s_awqv = 0.
        s_awql = 0.
        s_awqi = 0.
        s_awu  = 0.
        s_awv  = 0.

        s_buoyf = 0.
        s_aqt2  = 0.
        s_awqt  = 0.
        s_aw2   = 0.
        s_aw3   = 0.
        s_aqt3  = 0.
        s_ahl3  = 0.
        s_ahl2  = 0.
        s_awhl  = 0.
        s_ahlqt = 0.

    with computation(PARALLEL), interval(...):
        sum1 = 0.0
        sum2 = 0.0

    with computation(PARALLEL), interval(...):
        idx = 0
        while idx < nup2:
            sum1 = sum1 + (UPA[0,0,0][idx]*UPQT[0,0,0][idx])
            sum2 = sum2 + UPA[0,0,0][idx]
            idx = idx + 1
    
    with computation(FORWARD), interval(...):
        QTE[0,0,0] = (QTI - sum1)/(1.0-sum2)

    with computation(FORWARD), interval(-1,None):
        QTE[0,0,1] = (QTI[0,0,1] - sum1)/(1.0-sum2)

    with computation(PARALLEL), interval(...):
        s_aqt3 = (1.0 - sum2)*(QTE-QTI)**3 

    with computation(FORWARD), interval(-1,None):
        s_aqt3[0,0,1] = (1.0 - sum2)*(QTE[0,0,1]-QTI[0,0,1])**3 

    with computation(PARALLEL), interval(...):
        idx = 0
        while idx < nup2:
            s_aw=s_aw+UPA[0,0,0][idx]*UPW[0,0,0][idx]
            s_aw2=s_aw2+UPA[0,0,0][idx]*UPW[0,0,0][idx]*UPW[0,0,0][idx]
            s_aw3=s_aw3+UPA[0,0,0][idx]*UPW[0,0,0][idx]*UPW[0,0,0][idx]*UPW[0,0,0][idx]
            s_aqt2=s_aqt2+UPA[0,0,0][idx]*(UPQT[0,0,0][idx]-QTI)*(UPQT[0,0,0][idx]-QTI)
            s_aqt3=s_aqt3+UPA[0,0,0][idx]*(UPQT[0,0,0][idx]-QTI)**3
            s_ahlqt=s_ahlqt+exfh*UPA[0,0,0][idx]*(UPQT[0,0,0][idx]-QTI)*(UPTHL[0,0,0][idx]-THLI)

            if IMPLICIT == 1:
                tmp = constants.MAPL_CP*exfh*UPTHL[0,0,0][idx] + constants.MAPL_GRAV*zw + phis + constants.MAPL_ALHL*UPQL[0,0,0][idx] + UPQI[0,0,0][idx]*constants.MAPL_ALHS
            else:
                tmp = constants.MAPL_CP*exfh*( UPTHL[0,0,0][idx] - THLI ) + constants.MAPL_ALHL*( UPQL[0,0,0][idx] - QLI ) + constants.MAPL_ALHS*( UPQI[0,0,0][idx] - QII )
            
            ltm=exfh*(UPTHL[0,0,0][idx]-THLI)
            s_aws  = s_aws+UPA[0,0,0][idx]*UPW[0,0,0][idx]*tmp
            s_ahl2 = s_ahl2+UPA[0,0,0][idx]*ltm*ltm
            s_ahl3 = s_ahl3+UPA[0,0,0][idx]*ltm*ltm*ltm
            s_awhl = s_awhl+UPA[0,0,0][idx]*UPW[0,0,0][idx]*ltm

            if IMPLICIT == 1:
                s_awu  = s_awu  + UPA[0,0,0][idx]*UPW[0,0,0][idx]*UPU[0,0,0][idx]
                s_awv  = s_awv  + UPA[0,0,0][idx]*UPW[0,0,0][idx]*UPV[0,0,0][idx]
                s_awqv = s_awqv + UPA[0,0,0][idx]*UPW[0,0,0][idx]*(UPQT[0,0,0][idx] - UPQI[0,0,0][idx] - UPQL[0,0,0][idx])
                s_awql = s_awql + UPA[0,0,0][idx]*UPW[0,0,0][idx]*UPQL[0,0,0][idx]
                s_awqi = s_awqi + UPA[0,0,0][idx]*UPW[0,0,0][idx]*UPQI[0,0,0][idx]
            else:
                s_awu  = s_awu + UPA[0,0,0][idx]*UPW[0,0,0][idx]*(UPU[0,0,0][idx] - UI)
                s_awv  = s_awv + UPA[0,0,0][idx]*UPW[0,0,0][idx]*(UPV[0,0,0][idx] - VI)
                s_awqv = s_awqv + UPA[0,0,0][idx]*UPW[0,0,0][idx]*(UPQT[0,0,0][idx] - UPQI[0,0,0][idx] - UPQL[0,0,0][idx] - QVI)
                s_awql = s_awql + UPA[0,0,0][idx]*UPW[0,0,0][idx]*(UPQL[0,0,0][idx] - QLI)
                s_awqi = s_awqi + UPA[0,0,0][idx]*UPW[0,0,0][idx]*(UPQI[0,0,0][idx] - QII)

            s_awqt  = s_awqt  + UPA[0,0,0][idx]*UPW[0,0,0][idx]*(UPQT[0,0,0][idx] - QTI)
            idx = idx + 1

    with computation(FORWARD), interval(...):
        idx = 0
        while idx < nup2:
            kidx = k_end+k_start-K
            mftke[0,0,1] = mftke[0,0,1] + UPA.at(K=kidx, ddim=[idx])*0.5*UPW.at(K=kidx, ddim=[idx])*UPW.at(K=kidx, ddim=[idx])
            idx = idx + 1
                
    with computation(FORWARD), interval(...):
        idx = 0
        while idx < nup2:
            mfthvt: FloatFieldIJ=0.5*(UPA[0,0,0][idx]*UPW[0,0,0][idx]*UPTHV[0,0,0][idx]+UPA[0,0,1][idx]*UPW[0,0,1][idx]*UPTHV[0,0,1][idx])
            mft: FloatFieldIJ=0.5*(UPA[0,0,0][idx]*UPW[0,0,0][idx]+UPA[0,0,1][idx]*UPW[0,0,1][idx])

            s_buoyf=s_buoyf+(mfthvt-mft*THV)*exf
            idx = idx + 1


def flip_outputs(
    dry_a: FloatField,
    moist_a: FloatField,
    dry_a3: FloatField,
    moist_a3: FloatField,
):
    from __externals__ import k_end

    with computation(PARALLEL), interval(...):
        kinv = k_end - K
        dry_a3 = dry_a.at(K=kinv)
        moist_a3 = moist_a.at(K=kinv)

        # NOTE: Add `if associated` code here
        # if (associated(dry_w3))     dry_w3(IH,JH,KTS-1:KTE)     = dry_w(KTE:KTS-1:-1)
        # if (associated(moist_w3))   moist_w3(IH,JH,KTS-1:KTE)   = moist_w(KTE:KTS-1:-1)
        # if (associated(dry_qt3))    dry_qt3(IH,JH,KTS-1:KTE)    = dry_qt(KTE:KTS-1:-1)
        # if (associated(moist_qt3))  moist_qt3(IH,JH,KTS-1:KTE)  = moist_qt(KTE:KTS-1:-1)
        # if (associated(dry_thl3))   dry_thl3(IH,JH,KTS-1:KTE)   = dry_thl(KTE:KTS-1:-1)
        # if (associated(moist_thl3)) moist_thl3(IH,JH,KTS-1:KTE) = moist_thl(KTE:KTS-1:-1)
        # if (associated(dry_u3))     dry_u3(IH,JH,KTS-1:KTE)     = dry_u(KTE:KTS-1:-1)
        # if (associated(moist_u3))   moist_u3(IH,JH,KTS-1:KTE)   = moist_u(KTE:KTS-1:-1)
        # if (associated(dry_v3))     dry_v3(IH,JH,KTS-1:KTE)     = dry_v(KTE:KTS-1:-1)
        # if (associated(moist_v3))   moist_v3(IH,JH,KTS-1:KTE)   = moist_v(KTE:KTS-1:-1)
        # if (associated(moist_qc3))  moist_qc3(IH,JH,KTS-1:KTE)  = moist_qc(KTE:KTS-1:-1)

def flip_outputs_for_solver(
    s_aw: FloatField,
    s_aws: FloatField,
    s_awqv: FloatField,
    s_awql: FloatField,
    s_awqi: FloatField,
    s_awu: FloatField,
    s_awv: FloatField,
    s_awhl: FloatField,
    s_awqt: FloatField,
    dry_a: FloatField,
    moist_a: FloatField,
    wthv: FloatFieldIJ,
    ztop: FloatFieldIJ,
    phis: FloatFieldIJ,
    tmp_solver: FloatFieldIJ,
    aw3: FloatField,
    aws3: FloatField,
    awqv3: FloatField,
    awql3: FloatField,
    awqi3: FloatField,
    awu3: FloatField,
    awv3: FloatField,
    ae3: FloatField,
    mfwhl: FloatField,
    mfwqt: FloatField,
):
    from __externals__ import k_end

    with computation(PARALLEL), interval(0,-1):
        if wthv > 0.0 and tmp_solver>0.05 and phis < 3e4:
            if ztop > 100.0:
                kinv = k_end - K
                aw3 = s_aw.at(K=kinv)
                aws3 = s_aws.at(K=kinv)
                awqv3 = s_awqv.at(K=kinv)
                awql3 = s_awql.at(K=kinv)
                awqi3 = s_awqi.at(K=kinv)
                awu3 = s_awu.at(K=kinv)
                awv3 = s_awv.at(K=kinv)
                ae3 = 1.0 - dry_a.at(K=kinv) - moist_a.at(K=kinv)
                mfwhl = s_awhl.at(K=kinv)
                mfwqt = s_awqt.at(K=kinv)

    with computation(FORWARD), interval(0,1):
        if wthv > 0.0 and tmp_solver>0.05 and phis < 3e4:
            if ztop > 100.0:
                s_awqv = 0.0
                s_awql = 0.0
                s_awqi = 0.0


def compute_edmf_diagnostics(
    s_buoyf: FloatField,
    s_aw2: FloatField,
    s_aw3: FloatField,
    s_ahlqt: FloatField,
    moist_a: FloatField,
    s_aqt3: FloatField,
    s_ahl3: FloatField,
    buoyf: FloatField,
    mfw2: FloatField,
    mfw3: FloatField,
    mfhlqt: FloatField,
    mfqt3: FloatField,
    mfhl3: FloatField,
    wthv: FloatFieldIJ,
    tmp_solver: FloatFieldIJ,
    ztop: FloatFieldIJ,
    phis: FloatFieldIJ,
):
    from __externals__ import k_end

    with computation(PARALLEL), interval(...):
        if wthv > 0.0 and tmp_solver > 0.05 and phis < 3e4:
            if ztop > 100.0:
                kinv = k_end - K
                buoyf = s_buoyf.at(K=kinv)
                mfw2 = 0.5 * (s_aw2.at(K=kinv) + s_aw2.at(K=kinv+1))
                mfw3 = 0.5 * (s_aw3.at(K=kinv) + s_aw3.at(K=kinv+1))
                mfhlqt = 0.5 * (s_ahlqt.at(K=kinv) + s_ahlqt.at(K=kinv+1))

                moist_area = 0.0
                k_idx = 0
                while k_idx <= kinv:
                    moist_area = moist_area + moist_a.at(K=k_idx+1)
                    k_idx = k_idx + 1

                if moist_area <= 1e-4:
                    mfqt3 = 0.0
                    mfhl3 = 0.0
                else:
                    mfqt3 = 0.5 * (s_aqt3.at(K=kinv) + s_aqt3.at(K=kinv+1))
                    mfhl3 = 0.5 * (s_ahl3.at(K=kinv) + s_ahl3.at(K=kinv+1))


def mask_and_flip_edmf_plumes(
    nup2: IntFieldIJ,
    UPA: FloatField_UpdraftProperties,
    UPW: FloatField_UpdraftProperties,
    UPTHL: FloatField_UpdraftProperties,
    UPQT: FloatField_UpdraftProperties,
    # EDMF_PLUMES_W: FloatField_UpdraftProperties,
    # EDMF_PLUMES_THL: FloatField_UpdraftProperties,
    # EDMF_PLUMES_QT: FloatField_UpdraftProperties,
    wthv: FloatFieldIJ,
    tmp_solver: FloatFieldIJ,
    ztop: FloatFieldIJ,
    phis: FloatFieldIJ,
):
    from __externals__ import k_end

    with computation(PARALLEL), interval(...):
        if wthv > 0.0 and tmp_solver > 0.05 and phis < 3e4:
            if ztop > 100.0:
                idx = 0
                while idx < nup2:
                    if UPA[0,0,0][idx] == 0.0:
                        UPW[0,0,0][idx] = constants.MAPL_UNDEF
                        UPTHL[0,0,0][idx] = constants.MAPL_UNDEF
                        UPQT[0,0,0][idx] = constants.MAPL_UNDEF
                    idx = idx + 1

    # with computation(PARALLEL), interval(...):
    #     if wthv > 0.0 and tmp_solver > 0.05 and phis < 3e4:
    #         if ztop > 100.0:
    #             kinv = k_end - K
    #             idx = 0
    #             while idx < nup2:
    #                 EDMF_PLUMES_W[0,0,0][idx] = UPW.at(K=kinv, ddim=[idx])
    #                 EDMF_PLUMES_THL[0,0,0][idx] = UPTHL.at(K=kinv, ddim=[idx])
    #                 EDMF_PLUMES_QT[0,0,0][idx] = UPQT.at(K=kinv, ddim=[idx])
    #                 idx = idx + 1


def compute_explicit_state_update(
    pw3: FloatField,
    rhoe3: FloatField,
    aws3: FloatField,
    awqv3: FloatField,
    awql3: FloatField,
    awqi3: FloatField,
    awu3: FloatField,
    awv3: FloatField,
    dmi: FloatField,
    YS: FloatField,
    YQV: FloatField,
    YQL: FloatField,
    YQI: FloatField,
    YU: FloatField,
    YV: FloatField,
):
    from __externals__ import dt, k_end

    with computation(PARALLEL), interval(0, -1):
        dmi = constants.MAPL_GRAV * dt / (
            pw3[0,0,1] - pw3
        )
        YS = (
            rhoe3[0,0,1] * aws3[0,0,1]
            - rhoe3 * aws3
        )
        YQV = (
            rhoe3[0,0,1] * awqv3[0,0,1]
            - rhoe3 * awqv3
        )
        YQL = (
            rhoe3[0,0,1] * awql3[0,0,1]
            - rhoe3 * awql3
        )
        YQI = (
            rhoe3[0,0,1] * awqi3[0,0,1]
            - rhoe3 * awqi3
        )
        YU = (
            rhoe3[0,0,1] * awu3[0,0,1]
            - rhoe3 * awu3
        )
        YV = (
            rhoe3[0,0,1] * awv3[0,0,1]
            - rhoe3 * awv3
        )

    with computation(FORWARD), interval(-1, None):
        dmi = constants.MAPL_GRAV * dt / (
            pw3[0,0,1] - pw3
        )
        YS = -rhoe3 * aws3
        YQV = -rhoe3 * awqv3
        YQL = -rhoe3 * awql3
        YQI = -rhoe3 * awqi3
        YU = -rhoe3 * awu3
        YV = -rhoe3 * awv3


def adjust_solver_tendencies(
    dmi: FloatField,
    YS: FloatField,
    YQV: FloatField,
    YQL: FloatField,
    YQI: FloatField,
    YU: FloatField,
    YV: FloatField,
):
    with computation(PARALLEL), interval(...):
        if YQI < 0.0 and YQL > 0.0:
            tmp3d = min(YQL, -YQI)
            YQL = YQL - tmp3d
            YQI = YQI + tmp3d
            YS = YS + tmp3d * constants.MAPL_ALHF

        if YQI < 0.0:
            YQV = YQV + YQI
            YS = YS - YQI * constants.MAPL_ALHS
            YQI = 0.0

        if YQL < 0.0:
            YQV = YQV + YQL
            YS = YS - YQL * constants.MAPL_ALHL
            YQL = 0.0

        YS = dmi * YS
        YQV = dmi * YQV
        YQL = dmi * YQL
        YQI = dmi * YQI
        YU = dmi * YU
        YV = dmi * YV


class RUN_EDMF(NDSLRuntime):
    def __init__(
        self,
        stencil_factory: StencilFactory,
        quantity_factory: QuantityFactory,
        config: SHOCMFConfiguration,
        state: SHOCMFState,
        formulation: SaturationFormulation = SaturationFormulation.Staars,
    ) -> None:
        """
        RUN_EDMF

        Arguments:
            stencil_factory (StencilFactory): Factory for creating stencil computations.
            quantity_factory (QuantityFactory): Factory for creating quantities.
            config (dataclass): Data class containing configuration dependent
            constants.
        """
        super().__init__(stencil_factory)

        self._config = config
        quantity_factory.add_data_dimensions(
            {
                "number_of_properties": int(config.NUP),
                "the_seed_size": THE_SEED_SIZE,
            }
        )
        self._edmf_locals = EDMFLocals.make(self, quantity_factory)
        self.stencil_factory = stencil_factory
        self.quantity_factory = quantity_factory

        self._state = state

        self._initialize_edmf_outputs_k_interface = self.stencil_factory.from_dims_halo(
            func=initialize_edmf_outputs_k_interface,
            compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        )
        self._initialize_edmf_outputs_k_dim = self.stencil_factory.from_dims_halo(
            func=initialize_edmf_outputs_k_dim,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._setup_inputs = self.stencil_factory.from_dims_halo(
            func=setup_inputs,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._initialize_updraft_properties = self.stencil_factory.from_dims_halo(
            func=initialize_updraft_properties,
            compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
            externals={"NUP": config.NUP},
        )

        self._estimate_scale_height = self.stencil_factory.from_dims_halo(
            func=estimate_scale_height,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "ET": config.ET,
                "L0_EDMF": config.L0_EDMF,
                "L0fac": config.L0fac,
            },
        )


        self._flip_variables_k_dim = self.stencil_factory.from_dims_halo(
            func=flip_variables_k_dim,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._flip_variables_k_interface = self.stencil_factory.from_dims_halo(
            func=flip_variables_k_interface,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"DISCRETE": config.DISCRETE},
        )

        self._compute_entrainment = self.stencil_factory.from_dims_halo(
            func=compute_entrainment,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "ENTRAIN": config.ENTRAIN,
                "ENT0": config.ENT0,
                "STOCHFRAC": config.STOCHFRAC,
            },
        )

        self._surface_conditions = self.stencil_factory.from_dims_halo(
            func=surface_conditions,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"AlphaW":config.AlphaW, "AlphaQT":config.AlphaQT, "AlphaTH": config.AlphaTH, "pwmin": config.pwmin, "pwmax":config.pwmax}
        )

        self._identify_inversions = self.stencil_factory.from_dims_halo(
            func=identify_inversions,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"WCTHRESH":config.WCTHRESH}
        )

        self._define_surface_properties = self.stencil_factory.from_dims_halo(
            func=define_surface_properties,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"UPABUOYDEP":config.UPABUOYDEP}
        )

        self._scale_updraft = self.stencil_factory.from_dims_halo(
            func=scale_updraft,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"dt": config.dt},
        )

        self._total_updraft_flux = self.stencil_factory.from_dims_halo(
            func=total_updraft_flux,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"ICERAMP": config.ICERAMP},
        )

        self._integrate_updrafts = self.stencil_factory.from_dims_halo(
            func=integrate_updrafts,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"EntUFac":config.EntUFac, "ICERAMP":config.ICERAMP, "PRCPCRIT":config.PRCPCRIT,"WB":config.WB,"WC":config.WC,"WA":config.WA}
        )

        # self._update_entx = self.stencil_factory.from_dims_halo(
        #     func=update_entx,
        #     compute_dims=[I_DIM, J_DIM, K_DIM],
        # )

        # self._check_mass_flux = self.stencil_factory.from_dims_halo(
        #     func=check_mass_flux,
        #     compute_dims=[I_DIM, J_DIM, K_DIM],
        #     externals={"MFLIMFAC":config.MFLIMFAC}, 
        # )

        # self._rescale_updraft_properties = self.stencil_factory.from_dims_halo(
        #     func=rescale_updraft_properties,
        #     compute_dims=[I_DIM, J_DIM, K_DIM],
        #     externals={"dt":config.dt}, 
        # )

        # self._write_updraft_properties = self.stencil_factory.from_dims_halo(
        #     func=write_updraft_properties,
        #     compute_dims=[I_DIM, J_DIM, K_DIM],
        # )

        # self._compute_vars_for_solver = self.stencil_factory.from_dims_halo(
        #     func=compute_vars_for_solver,
        #     compute_dims=[I_DIM, J_DIM, K_DIM],
        #     externals={"IMPLICIT":config.IMPLICIT},
        # )

        # self._compute_edmf_diagnostics = self.stencil_factory.from_dims_halo(
        #     func=compute_edmf_diagnostics,
        #     compute_dims=[I_DIM, J_DIM, K_DIM],
        # )

        # self._compute_explicit_state_update = self.stencil_factory.from_dims_halo(
        #     func=compute_explicit_state_update,
        #     compute_dims=[I_DIM, J_DIM, K_DIM],
        #     externals={"dt": config.dt},
        # )

        # self._adjust_solver_tendencies = self.stencil_factory.from_dims_halo(
        #     func=adjust_solver_tendencies,
        #     compute_dims=[I_DIM, J_DIM, K_DIM],
        # )

        # self._flip_outputs = self.stencil_factory.from_dims_halo(
        #     func=flip_outputs,
        #     compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        # )

        # self._flip_outputs_for_solver = self.stencil_factory.from_dims_halo(
        #     func=flip_outputs_for_solver,
        #     compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        # )

        # self._mask_and_flip_edmf_plumes = self.stencil_factory.from_dims_halo(
        #     func=mask_and_flip_edmf_plumes,
        #     compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        # )

        saturation_vapor_pressure_table = get_saturation_vapor_pressure_table(self._stencil_factory)
        self._esx = saturation_vapor_pressure_table.esx

        if config.ENTRAIN == 1:
            raise NotImplementedError("ENTRAIN == 1 path in `compute_entrainment` has not been ported yet.")


    def __call__(
            self,
            
            ):
        """
        RUN_EDMF 
        For NDSL-specific questions, email katrina.fandrich@nasa.gov

        ##############################################################################

        Arguments:
            state: SHOCMFState
        """

    
        # Reset locals
        # This should go in stencils

        # NOTE: Add stencil to compute calculate `calc_avg_diag`
        # This is only computed if diagnostic outputs are asked for, otherwise this is not needed.

        self._initialize_edmf_outputs_k_interface(
            dry_a3=self._state.output.dry_a3,
            moist_a3=self._state.output.moist_a3,
            aw3=self._state.output.aw3,
            aws3=self._state.output.aws3,
            awqv3=self._state.output.awqv3,
            awql3=self._state.output.awql3,
            awqi3=self._state.output.awqi3,
            awu3=self._state.output.awu3,
            awv3=self._state.output.awv3,
            mfwqt=self._state.output.mfwqt,
            mfwhl=self._state.output.mfwhl,
            mftke=self._state.output.mftke,
            edmfmf=self._state.output.edmfmf,
            ae3=self._state.output.ae3,
        )

        self._initialize_edmf_outputs_k_dim(
            buoyf=self._state.output.buoyf,
            mfw2=self._state.output.mfw2,
            mfw3=self._state.output.mfw3,
            mfqt3=self._state.output.mfqt3,
            mfhl3=self._state.output.mfhl3,
            mfhlqt=self._state.output.mfhlqt,
            dqrdt=self._state.output.dqrdt,
            dqsdt=self._state.output.dqsdt,
        )

        self._setup_inputs(
            pblh2=self._state.input.ZPBL,
            thv3=self._state.input.THV,
            tke3=self._state.input.TKESHOC,
            wqt2=self._state.input.EVAP,
            wthl2=self._state.input.SH,
            zlo3=self._state.input.Z,
            zw3=self._state.input.ZL0,
            entx=self._edmf_locals.entx,
            pblh=self._edmf_locals.pblh,
            tmp_solver=self._edmf_locals.tmp_solver,
            wqt=self._edmf_locals.wqt,
            wthl=self._edmf_locals.wthl,
            wthv=self._edmf_locals.wthv,
        )

        self._initialize_updraft_properties(
            wthv=self._edmf_locals.wthv,
            tmp_solver=self._edmf_locals.tmp_solver,
            phis=self._state.input.PHIS,
            UPW=self._edmf_locals.UPW,
            UPTHL=self._edmf_locals.UPTHL,
            UPTHV=self._edmf_locals.UPTHV,
            UPQT=self._edmf_locals.UPQT,
            UPA=self._edmf_locals.UPA,
            UPU=self._edmf_locals.UPU,
            UPV=self._edmf_locals.UPV,
            UPQI=self._edmf_locals.UPQI,
            UPQL=self._edmf_locals.UPQL,
            nup2=self._edmf_locals.nup2,
        )

        self._estimate_scale_height(
            wthv=self._edmf_locals.wthv,
            tmp_solver=self._edmf_locals.tmp_solver,
            phis=self._state.input.PHIS,
            ENT=self._edmf_locals.ENT,
            QR=self._edmf_locals.QR,
            QS=self._edmf_locals.QS,
            pw3=self._state.input.PLE,
            t3=self._state.input.T,
            wqt=self._edmf_locals.wqt,
            qv3=self._state.input.Q,
            zlo3=self._state.input.Z,
            L0=self._edmf_locals.L0,
            pmid=self._edmf_locals.pmid,
            esx=self._esx,
            ztop=self._edmf_locals.ztop,
            zw3=self._state.input.ZL0,
            z=self._edmf_locals.Z,
        )

        self._flip_variables_k_dim(
            wthv=self._edmf_locals.wthv,
            tmp=self._edmf_locals.tmp_solver,
            phis=self._state.input.PHIS,
            ztop=self._edmf_locals.ztop,
            zlo3=self._state.input.Z,
            zw3=self._state.input.ZL0,
            zlo=self._edmf_locals.zlo,
            u3=self._state.input.U,
            u=self._edmf_locals.u,
            v3=self._state.input.V,
            v=self._edmf_locals.v,
            thl3=self._state.input.THL,
            thl=self._edmf_locals.thl,
            thv3=self._state.input.THV,
            thv=self._edmf_locals.thv,
            qv3=self._state.input.Q,
            qv=self._edmf_locals.qv,
            ql3=self._state.input.QLTOT,
            ql=self._edmf_locals.ql,
            qi3=self._state.input.QITOT,
            qi=self._edmf_locals.qi,
            qt=self._edmf_locals.qt,
            dp=self._edmf_locals.dp,
            pw3=self._state.input.PLE,
        )

        self._flip_variables_k_interface(
            wthv=self._edmf_locals.wthv,
            tmp=self._edmf_locals.tmp_solver,
            phis=self._state.input.PHIS,
            ztop=self._edmf_locals.ztop,
            u3=self._state.input.U,
            u=self._edmf_locals.u,
            v3=self._state.input.V,
            v=self._edmf_locals.v,
            thl3=self._state.input.THL,
            thl=self._edmf_locals.thl,
            qv3=self._state.input.Q,
            qv=self._edmf_locals.qv,
            ql3=self._state.input.QLTOT,
            ql=self._edmf_locals.ql,
            qi3=self._state.input.QITOT,
            qi=self._edmf_locals.qi,
            ui=self._edmf_locals.ui,
            vi=self._edmf_locals.vi,
            thli=self._edmf_locals.thli,
            qvi=self._edmf_locals.qvi,
            qli=self._edmf_locals.qli,
            qii=self._edmf_locals.qii,
            qti=self._edmf_locals.qti,
            rhoe=self._edmf_locals.rhoe,
            zw3=self._state.input.ZL0,
            zw=self._edmf_locals.zw,
            p=self._edmf_locals.p,
            rhoe3=self._state.input.RHOE,
            pw3=self._state.input.PLE,
        )

        self._compute_entrainment(
            nup2=self._edmf_locals.nup2,
            L0=self._edmf_locals.L0,
            zw=self._edmf_locals.zw,
            thl=self._edmf_locals.thl,
            wthv=self._edmf_locals.wthv,
            tmp_solver=self._edmf_locals.tmp_solver,
            phis=self._state.input.PHIS,
            ztop=self._edmf_locals.ztop,
            the_seed=self._edmf_locals.the_seed,
            ENTi=self._edmf_locals.ENTi,
            ENTf=self._edmf_locals.ENTf,
            ENT=self._edmf_locals.ENT,
        )

        self._surface_conditions(
            wmin=self._edmf_locals.wmin,
            wmax=self._edmf_locals.wmax,
            p=self._edmf_locals.p,
            exfh=self._edmf_locals.exfh,
            exf=self._edmf_locals.exf,
            wthv=self._edmf_locals.wthv,
            pblh=self._edmf_locals.pblh,
            tmp=self._edmf_locals.tmp_solver,
            phis=self._state.input.PHIS,
            ztop=self._edmf_locals.ztop,
            wqt=self._edmf_locals.wqt,
            wthl=self._edmf_locals.wthl,
            sigmaW=self._edmf_locals.sigmaW,
            sigmaQT=self._edmf_locals.sigmaQT,
            sigmaTH=self._edmf_locals.sigmaTH,
        )

        self._identify_inversions(  
            wthv=self._edmf_locals.wthv,
            tmp=self._edmf_locals.tmp_solver,
            tmp2=self._edmf_locals.tmp2,
            phis=self._state.input.PHIS,
            ztop=self._edmf_locals.ztop,
            zlo=self._edmf_locals.zlo,
            t3=self._state.input.T,
            thv=self._edmf_locals.thv,
            wcfac=self._edmf_locals.wcfac,
        )

        self._define_surface_properties(
            nup2=self._edmf_locals.nup2,
            qt=self._edmf_locals.qt,
            sigmaQT=self._edmf_locals.sigmaQT,
            sigmaTH=self._edmf_locals.sigmaTH,
            sigmaW=self._edmf_locals.sigmaW,
            thv=self._edmf_locals.thv,
            u=self._edmf_locals.u,
            v=self._edmf_locals.v,
            wmax=self._edmf_locals.wmax,
            wmin=self._edmf_locals.wmin,
            wthv=self._edmf_locals.wthv,
            UPA=self._edmf_locals.UPA,
            UPQT=self._edmf_locals.UPQT,
            UPTHV=self._edmf_locals.UPTHV,
            UPU=self._edmf_locals.UPU,
            UPV=self._edmf_locals.UPV,
            UPW=self._edmf_locals.UPW,
            tmp=self._edmf_locals.tmp_solver,
            phis=self._state.input.PHIS,
            ztop=self._edmf_locals.ztop,
        )

        self._scale_updraft(
            rhoe=self._edmf_locals.rhoe,
            UPA=self._edmf_locals.UPA,
            UPW=self._edmf_locals.UPW,
            dp=self._edmf_locals.dp,
            nup2=self._edmf_locals.nup2,
            wthv=self._edmf_locals.wthv,
            tmp=self._edmf_locals.tmp_solver,
            phis=self._state.input.PHIS,
            ztop=self._edmf_locals.ztop,
        )

        self._total_updraft_flux(
            UPW=self._edmf_locals.UPW,
            UPA=self._edmf_locals.UPA,
            UPQT=self._edmf_locals.UPQT,
            UPTHV=self._edmf_locals.UPTHV,
            nup2=self._edmf_locals.nup2,
            wthv=self._edmf_locals.wthv,
            wqt=self._edmf_locals.wqt,
            qt=self._edmf_locals.qt,
            thv=self._edmf_locals.thv,
            p=self._edmf_locals.p,
            UPQL=self._edmf_locals.UPQL,
            UPQI=self._edmf_locals.UPQI,
            UPTHL=self._edmf_locals.UPTHL,
            esx=self._esx,
            tmp=self._edmf_locals.tmp_solver,
            phis=self._state.input.PHIS,
            ztop=self._edmf_locals.ztop,
        )

        self._integrate_updrafts(

        )

        #self._update_entx(
            # nup2: IntFieldIJ,
            # UPA: FloatField_UpdraftProperties,
            # entx: FloatField,
            # ENT: FloatField_UpdraftProperties,
            # total: FloatField,
            # total1: FloatField,
        #)

        # self._check_mass_flux(
        #     nup2=,
        #     rhoe=,
        #     UPA=,
        #     UPW=,
        #     dp=,
        #     dt=,
        #     qr=,
        #     qs=,
        # )

        # self._rescale_updraft_properties(
        #     UPA: FloatField_UpdraftProperties,
        #     UPW: FloatField_UpdraftProperties,
        #     nup2: IntFieldIJ,
        #     qr: FloatField,
        #     qs: FloatField,
        #     dqrdt: FloatField,
        #     dqsdt: FloatField,
        #     rhoe:FloatField,
        #     TKE3: FloatField,
        #     zw: FloatField,
        #     edmfmf: FloatField,
        # )

        # self._write_updraft_properties(
        #     dry_a=,
        #     moist_a=,
        #     nup2=,
        #     UPQL=,
        #     UPQI=,
        #     UPA=,
        # )

        # NOTE Add stencil for if calc_avg_diag
        # This section only computes if diagnostic fields are requested. If not, the stencil is skipped.

        #self._compute_vars_for_solver(
        #     s_aw=
        #     s_aws=
        #     s_awqv=
        #     s_awql=
        #     s_awqi=
        #     s_awu: FloatField,
        #     s_awv: FloatField,
        #     s_buoyf: FloatField,
        #     s_aqt2: FloatField,
        #     s_awqt: FloatField,
        #     s_aw2: FloatField,
        #     s_aw3: FloatField,
        #     s_aqt3: FloatField,
        #     s_ahl3: FloatField,
        #     s_ahl2: FloatField,
        #     s_awhl: FloatField,
        #     s_ahlqt: FloatField,
        #     nup2: IntFieldIJ,
        #     UPA: FloatField_UpdraftProperties,
        #     UPQT: FloatField_UpdraftProperties,
        #     QTI: FloatField,
        #     QTE: FloatField,
        #     UPW: FloatField_UpdraftProperties,
        #     exfh: FloatField,
        #     UPTHL: FloatField_UpdraftProperties,
        #     THLI: FloatField,
        #     zw: FloatField,
        #     phis: FloatFieldIJ,
        #     QLI: FloatField,
        #     QII: FloatField,
        #     UPQL: FloatField_UpdraftProperties,
        #     UPQI: FloatField_UpdraftProperties,
        #     UPU: FloatField_UpdraftProperties,
        #     UPV: FloatField_UpdraftProperties,
        #     UI: FloatField,
        #     VI: FloatField,
        #     QVI: FloatField,
        #     mftke: FloatField,
        #     UPTHV: FloatField_UpdraftProperties,
        #     THV: FloatField,
        #     exf: FloatField,
        # )

        # self._flip_outputs(
        #     dry_a=,
        #     moist_a=,
        #     dry_a3=,
        #     moist_a3=
        # )

        # self._flip_outputs_for_solver(
        #     s_aw: FloatField,
        #     s_aws: FloatField,
        #     s_awqv: FloatField,
        #     s_awql: FloatField,
        #     s_awqi: FloatField,
        #     s_awu: FloatField,
        #     s_awv: FloatField,
        #     s_awhl: FloatField,
        #     s_awqt: FloatField,
        #     dry_a: FloatField,
        #     moist_a: FloatField,
        #     wthv: FloatFieldIJ,
        #     ztop: FloatFieldIJ,
        #     phis: FloatFieldIJ,
        #     tmp_solver: FloatFieldIJ,
        #     aw3: FloatField,
        #     aws3: FloatField,
        #     awqv3: FloatField,
        #     awql3: FloatField,
        #     awqi3: FloatField,
        #     awu3: FloatField,
        #     awv3: FloatField,
        #     ae3: FloatField,
        #     mfwhl: FloatField,
        #     mfwqt: FloatField,
        # )

        # self._compute_explicit_state_update(
        #     pw3=,
        #     rhoe3=,
        #     aws3=,
        #     awqv3=,
        #     awql3=,
        #     awqi3=,
        #     awu3=,
        #     awv3=,
        #     dmi=,
        #     YS=,
        #     YQV=,
        #     YQL=,
        #     YQI=,
        #     YU=,
        #     YV=,
        # )

        # self._adjust_solver_tendencies(
        #     dmi=,
        #     YS=,
        #     YQV=,
        #     YQL=,
        #     YQI=,
        #     YU=,
        #     YV=,
        # )



