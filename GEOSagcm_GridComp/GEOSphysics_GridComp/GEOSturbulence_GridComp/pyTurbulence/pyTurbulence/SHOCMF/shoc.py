import pyTurbulence.constants as constants
from ndsl import NDSLRuntime, QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.dsl.gt4py import FORWARD, PARALLEL, K, computation, exp, interval, sqrt, tanh
from ndsl.dsl.typing import Float, FloatField, FloatFieldIJ
from ndsl.stencils.basic_operations import set_value
from pyMoist.saturation_tables import GlobalTable_saturation_tables, get_saturation_vapor_pressure_table
from pyMoist.saturation_tables.saturation_specific_humidity_functions import saturation_specific_humidity_frozen_surface, saturation_specific_humidity_liquid_surface
from pyTurbulence.SHOCMF.config import SHOCMFConfiguration
from pyTurbulence.SHOCMF.locals import SHOCMFLocals
from pyTurbulence.SHOCMF.state import SHOCMFState


def setup_preliminary_inputs(
    ZLE: FloatField,
    ZL0: FloatField,
    QLTOT: FloatField,
    QRTOT: FloatField,
    QL: FloatField,
    QI: FloatField,
    QITOT: FloatField,
    QSTOT: FloatField,
    QGTOT: FloatField,
    QA: FloatField,
    FCLD: FloatField,
    Z: FloatField,
    PLE: FloatField,
    PLO: FloatField,
):
    """
    Setup layer height, pressure, and virtual temperatures.

    Arguments:
        ZLE [FloatField]: Geopotential height [m]
        ZL0 [FloatField]: Edge height above the surface [m]
        QLTOT [FloatField]: Liquid condensate mixing ratio [kg kg-1]
        QRTOT [FloatField]: Suspended rain mixing ratio [kg kg-1]
        QL [FloatField]: ?
        QI [FloatField]: ?
        QITOT [FloatField]: Frozen condensate mixing ratio [kg kg-1]
        QSTOT [FloatField]: Suspended snow mixing ratio [kg kg-1]
        QGTOT [FloatField]: Suspended graupel mixing ratio [kg kg-1]
        QA [FloatField]: ?
        FCLD [FloatField]: Cloud fraction [1]
        Z [FloatField]: Layer height above surface [m]
        PLE [FloatField]: Air pressure [Pa]
        PLO [FloatField]: Layer pressure above surface [Pa]
    """
    from __externals__ import k_end

    with computation(FORWARD), interval(0, 1):
        ZL0 = ZLE - ZLE.at(K=k_end + 1)

    with computation(FORWARD), interval(...):
        ZL0[0, 0, 1] = ZLE[0, 0, 1] - ZLE.at(K=k_end + 1)

    with computation(FORWARD), interval(-1, None):
        ZL0[0, 0, 1] = ZLE - ZLE.at(K=k_end)

    with computation(PARALLEL), interval(...):
        QL = QLTOT + QRTOT
        QI = QITOT + QSTOT + QGTOT
        QA = FCLD
        Z = 0.5 * (ZL0 + ZL0[0, 0, 1])
        PLO = 0.5 * (PLE + PLE[0, 0, 1])


def invert_interface_vars(
    zi: FloatField,
    phii_inv: FloatField,
):
    """
    Map GEOS interface variables to those of SHOC.

    Arguments:
        zi [FloatField]: Height of the interface levels [m]
        phii_inv [FloatField]: Interface geopotential height [m]
    """
    from __externals__ import k_end

    with computation(PARALLEL), interval(...):
        kinv = k_end - K
        zi = phii_inv.at(K=kinv) - phii_inv.at(K=k_end)


def invert_inputs(
    zl: FloatField,
    phil_inv: FloatField,
    phii_inv: FloatField,
    tkh: FloatField,
    tkh_inv: FloatField,
    prsl: FloatField,
    prsl_inv: FloatField,
    u: FloatField,
    v: FloatField,
    u_inv: FloatField,
    v_inv: FloatField,
    omega: FloatField,
    omega_inv: FloatField,
    tabs: FloatField,
    tabs_inv: FloatField,
    qwv: FloatField,
    qwv_inv: FloatField,
    qcl: FloatField,
    qc_inv: FloatField,
    qci: FloatField,
    qi_inv: FloatField,
    cld_sgs: FloatField,
    cld_sgs_inv: FloatField,
    tke: FloatField,
    tke_inv: FloatField,
    wthv_sec: FloatField,
    wthv_sec_inv: FloatField,
    wthv_mf: FloatField,
    wthv_mf_inv: FloatField,
):
    """
    Map GEOS variables to those of SHOC

    Arguments:
        zl [FloatField]: Height of the pressure levels above surface [m]
        phil_inv [FloatField]: Layer geopotential height [m]
        phii_inv [FloatField]: Interface geopotential height [m]
        tkh [FloatField]: Diffusivity for heat [?]
        tkh_inv [FloatField]: Eddy scalar diffusivity [?]
        prsl [FloatField]: Pressure [Pa]
        prsl_inv [FloatField]: Mean layer pressure [Pa]
        u [FloatField]: Zonal velocity [m/s]
        v [FloatField]: Meridional velocity [m/s]
        u_inv [FloatField]: U-wind [m/s]
        v_inv [FloatField]: V-wind [m/s]
        omega [FloatField]: Pressure velocity [Pa/s]
        omega_inv [FloatField]: omega [Pa/s]
        tabs [FloatField]: Absolute temperature [K]
        tabs_inv [FloatField]: tabs [K]
        qwv [FloatField]: Specific humidity [kg/kg]
        qwv_inv [FloatField]: Water vapor mixing ratio [kg/kg]
        qcl [FloatField]: Liquid water (condensate) [kg/kg]
        qc_inv [FloatField]: Cloud water mixing ratio [kg/kg]
        qci [FloatField]: Ice water (condensate) [kg/kg]
        qi_inv [FloatField]: Cloud ice mixing ratio [kg/kg]
        cld_sgs [FloatField]: Cloud fraction [1]
        cld_sgs_inv [FloatField]: Cloud fraction [1]
        tke [FloatField]: Turbulent kinetic energy [m2/s2]
        tke_inv [FloatField]: Turbulent kinetic energy [m2/s2]
        wthv_sec [FloatField]: Total buoyancy flux [?]
        wthv_sec_inv [FloatField]: Total buoyancy flux [?]
        wthv_mf [FloatField]: Buoyancy flux diagnosed from MF [?]
        wthv_mf_inv [FloatField]: Buoyancy flux diagnosed from MF [?]
    """
    from __externals__ import k_end

    with computation(PARALLEL), interval(...):
        tkh_tmp = tkh_inv[0, 0, 1]

    with computation(PARALLEL), interval(...):
        kinv = k_end - K
        zl = phil_inv.at(K=kinv) - phii_inv.at(K=k_end + 1)
        tkh = tkh_tmp.at(K=kinv)
        prsl = prsl_inv.at(K=kinv)
        u = u_inv.at(K=kinv)
        v = v_inv.at(K=kinv)
        omega = omega_inv.at(K=kinv)
        tabs = tabs_inv.at(K=kinv)
        qwv = qwv_inv.at(K=kinv)
        qcl = qc_inv.at(K=kinv)
        qci = qi_inv.at(K=kinv)
        cld_sgs = cld_sgs_inv.at(K=kinv)
        tke = tke_inv.at(K=kinv)
        wthv_sec = wthv_sec_inv.at(K=kinv)
        wthv_mf = wthv_mf_inv.at(K=kinv)


def setup_derived_inputs(
    prsl: FloatField,
    qv: FloatField,
    qwv: FloatField,
    thv: FloatField,
    tabs: FloatField,
    qcl: FloatField,
    qci: FloatField,
    omega: FloatField,
    qpl: FloatField,
    qpi: FloatField,
    total_water: FloatField,
    gamaz: FloatField,
    zl: FloatField,
    hl: FloatField,
    bet: FloatField,
):
    """
    Calculate derived variables.

    Arguments:
        prsl [FloatField]: Pressure [Pa]
        qv [FloatField]: Water vapor [kg/kg]
        qwv [FloatField]: Specific humidity [kg/kg]
        thv [FloatField]: [?]
        tabs [FloatField]: Absolute temperature [K]
        qcl [FloatField]: Liquid water (condensate) [kg/kg]
        qci [FloatField]: Ice water (condensate) [kg/kg]
        omega [FloatField]: Pressure velocity [Pa/s]
        qpl [FloatField]: Liquid precip [?]
        qpi [FloatField]: Ice precip [?]
        total_water [FloatField]: ?
        gamaz [FloatField]: ggr/cp*z [?]
        zl [FloatField]: Height of the pressure levels above surface [m]
        hl [FloatField]: Liquid/ice water static energy [K]
        bet [FloatField]: ggr/tv0 [?]
    """
    with computation(PARALLEL), interval(...):
        wrk = 1.0 / prsl
        qv = max(qwv, 0.0)
        thv = tabs * (1.0 + constants.epsv * qv - qcl - qci)
        qpl = 0.0  # comment or remove when using with prognostic rain/snow
        qpi = 0.0  # comment or remove when using with prognostic rain/snow
        total_water = qcl + qci + qv
        prespot = (constants.MAPL_P00 * wrk) ** constants.kapa
        bet = constants.ggr / (tabs * prespot)
        thv = thv * prespot

        gamaz = constants.gocp * zl

        hl = tabs + gamaz - constants.fac_cond * (qcl + qpl) - constants.fac_fus * (qci + qpi)


def define_vertical_grid_increments(
    adzi: FloatField,
    zl: FloatField,
    adzl: FloatField,
    zi: FloatField,
):
    """
    Define vertical grid increments for later use in the vertical differentiation.

    Arguments:
        adzi [FloatField]: Level thickness (i.e. zl(k)-zl(k-1)) - defined at interface [m]
        zl [FloatField]: Height of the pressure levels above surface [m]
        adzl [FloatField]: Layer thickness (i.e. zi(k+1)-zi(k)) - defined at levels [m]
        zi [FloatField]: Height of the interface levels [m]
    """
    from __externals__ import k_end

    with computation(FORWARD), interval(1, None):
        adzi = zl - zl[0, 0, -1]
        adzl[0, 0, -1] = zi - zi[0, 0, -1]

    with computation(FORWARD), interval(0, 1):
        adzi = zl - zi

    with computation(FORWARD), interval(-1, None):
        adzi[0, 0, 1] = zi[0, 0, 1] - zl.at(K=k_end)
        adzl = adzi


def tke_shear_prod(
    def2: FloatField,
    adzi: FloatField,
    u: FloatField,
    v: FloatField,
):
    """
    Calculate shear production of TKE

    Arguments:
        def2 [FloatField]: ?
        adzi [FloatField]: Level thickness (i.e. zl(k)-zl(k-1)) - defined at interface [m]
        u [FloatField]: Zonal velocity [m/s]
        v [FloatField]: Meridional velocity [m/s]
    """

    with computation(PARALLEL), interval(...):
        def2 = 0.0

    with computation(FORWARD), interval(0, 1):
        rdzw_up = 1.0 / adzi[0, 0, 1]
        wrku1 = (u[0, 0, 1] - u) * rdzw_up
        wrkv1 = (v[0, 0, 1] - v) * rdzw_up
        def2 = wrku1 * wrku1 + wrkv1 * wrkv1
        txd: FloatFieldIJ = rdzw_up

    with computation(FORWARD), interval(1, -1):
        rdzw_up = 1.0 / adzi[0, 0, 1]
        rdzw_dn = txd
        wrku1 = (u[0, 0, 1] - u) * rdzw_up
        wrku2 = (u - u[0, 0, -1]) * rdzw_dn
        wrkv1 = (v[0, 0, 1] - v) * rdzw_up
        wrkv2 = (v - v[0, 0, -1]) * rdzw_dn
        def2 = 0.5 * ((wrku1 * wrku1) + (wrku2 * wrku2) + (wrkv1 * wrkv1) + (wrkv2 * wrkv2))
        txd = rdzw_up

    with computation(FORWARD), interval(-1, None):
        rdzw_dn = txd
        wrku2 = (u - u[0, 0, -1]) * rdzw_dn
        wrkv2 = (v - v[0, 0, -1]) * rdzw_dn
        def2 = (wrku2 * wrku2) + (wrkv2 * wrkv2)


def calc_numbers(
    u: FloatField,
    v: FloatField,
    adzi: FloatField,
    RI: FloatField,
    prnum: FloatField,
    thv: FloatField,
    tke_mf: FloatField,
):
    """
    Defines Richardson number and Prandtl number on edges

    Arguments:
        u [FloatField]: Zonal velocity [m/s]
        v [FloatField]: Meridional velocity [m/s]
        adzi [FloatField]: Level thickness (i.e. zl(k)-zl(k-1)) - defined at interface [m]
        RI [FloatField]: Local Richardson number
        prnum [FloatField]: Prandtl number
        thv [FloatField]: ?
        tke_mf [FloatField]: MF vertical velocity on edges [m/s]
    """
    from __externals__ import PRNUMBER, k_end

    with computation(PARALLEL), interval(0, -1):
        DU = (u - u[0, 0, 1]) ** 2 + (v - v[0, 0, 1]) ** 2
        DU = max(sqrt(DU) / adzi, 0.005)

    with computation(PARALLEL), interval(...):
        RI = 0.0

    with computation(FORWARD), interval(...):
        RI[0, 0, 1] = 0.0

    with computation(FORWARD), interval(0, -1):
        RI[0, 0, 1] = constants.ggr * ((thv[0, 0, 1] - thv) / adzi) / (0.5 * (thv + thv[0, 0, 1]) * (DU**2))

    with computation(FORWARD), interval(...):
        kinv = k_end + 1 - K
        if PRNUMBER < 0.0:
            if RI <= 0.0 or tke_mf.at(K=kinv) > 1e-4:
                prnum = -1.0 * PRNUMBER
                prnum[0, 0, 1] = -1.0 * PRNUMBER
            else:
                prnum = -1.0 * PRNUMBER + 2.1 * min(10.0, RI)
                prnum[0, 0, 1] = -1.0 * PRNUMBER + 2.1 * min(10.0, RI[0, 0, 1])
        else:
            prnum = PRNUMBER
            prnum[0, 0, 1] = PRNUMBER


def reset_tke(
    tke: FloatField,
    tkesbdiss: FloatField,
    tkesbshear: FloatField,
    tkesbbuoy: FloatField,
):
    """
    Reset TKE variables to zero

    Arguments:
        tke [FloatField]: Turbulent kinetic energy [m2/s2]
        tkesbdiss [FloatField]: TKE tendency from dissipation
        tkesbshear [FloatField]: TKE tendency from shear
        tkesbbuoy [FloatField]: TKE tendency from buoyancy
    """
    with computation(PARALLEL), interval(...):
        tke = max(constants.min_tke, tke)
        tkesbdiss = 0.0
        tkesbshear = 0.0
        tkesbbuoy = 0.0


def eddy_length2(
    adzi: FloatField,
    bet: FloatField,
    qcl: FloatField,
    qci: FloatField,
    tabs: FloatField,
    prsl: FloatField,
    qpl: FloatField,
    qpi: FloatField,
    cld_sgs: FloatField,
    hl: FloatField,
    total_water: FloatField,
    brunt: FloatField,
    brunt2: FloatField,
    brunt_edge: FloatField,
    qv: FloatField,
    zl: FloatField,
    dryzpbl: FloatFieldIJ,
    frz: Float,
    lqu: Float,
    ese: GlobalTable_saturation_tables,
    esw: GlobalTable_saturation_tables,
):
    """
    Calculate turbulent length scale: Part I
    Calculate Brunt-Vaisalla Frequency, latent heat of phase transformation, saturation
    mixing ratio over ice/liq, and outside of cloud Brunt-Vaisalla frequency.

    Arguments:
        adzi [FloatField]: Level thickness (i.e. zl(k)-zl(k-1)) - defined at interface [m]
        bet [FloatField]: ggr/tv0 [?]
        qcl [FloatField]: Liquid water (condensate) [kg/kg]
        qci [FloatField]: Ice water (condensate) [kg/kg]
        tabs [FloatField]: Absolute temperature [K]
        prsl [FloatField]: Pressure [Pa]
        qpl [FloatField]: Liquid precip [?]
        qpi [FloatField]: Ice precip [?]
        cld_sgs [FloatField]: Cloud fraction [1]
        hl [FloatField]: Liquid/ice water static energy [K]
        total_water [FloatField]: ?
        brunt [FloatField]: Moist Brunt-Vaisalla frequency [s^-1]
        brunt2 [FloatField]: ?
        brunt_edge [FloatField]: Brunt-Vaisalla frequency on edge ? [s^-1]
        qv [FloatField]: Water vapor [kg/kg]
        zl [FloatField]: Height of the pressure levels above surface [m]
        dryzpbl [FloatFieldIJ]: Dry mass flux depth
        frz [Float]: Saturation table value at -40 C [?]
        lqu [Float]: Saturation table value at 0 C [?]
        ese [GlobalTable_saturation_tables]: Saturation table [?]
        esw [GlobalTable_saturation_tables]: Saturation table [?]
    """
    from __externals__ import k_end

    with computation(PARALLEL), interval(...):
        kb = 0
        kc = 1

    with computation(FORWARD), interval(0, 1):
        thedz = adzi.at(K=kc)

    with computation(PARALLEL), interval(1, -1):
        thedz = adzi[0, 0, 1] + adzi
        betdze = 0.5 * (bet - bet[0, 0, -1]) / adzi

    with computation(PARALLEL), interval(-1, None):
        thedz = adzi
        betdze = 0.5 * (bet - bet.at(K=k_end - 1)) / adzi

    with computation(PARALLEL), interval(...):
        betdz = bet / thedz
        wrk = qcl + qci
        omn = qcl / (wrk + 1.0e-20)
        lstarn = constants.fac_cond + (1.0 - omn) * constants.fac_fus
        qsat_liq, dqsat_liq = saturation_specific_humidity_liquid_surface(esw, lqu, tabs, prsl)
        qsat_ice, dqsat_ice = saturation_specific_humidity_frozen_surface(ese, frz, tabs, prsl)
        qsatt = omn * qsat_liq + (1.0 - omn) * qsat_ice
        dqsat = omn * dqsat_liq + (1.0 - omn) * dqsat_ice
        bbb = (1.0 + constants.epsv * qsatt - wrk - qpl - qpi + 1.61 * tabs * dqsat) / (1.0 + lstarn * dqsat)

    with computation(PARALLEL), interval(...):
        if K == 0:
            kb = 0
            kc = 1
        elif K == k_end:
            kb = k_end - 1
            kc = k_end
        else:
            kb = K - 1
            kc = K + 1

        brunt = (
            cld_sgs
            * betdz
            * (
                bbb * (hl.at(K=kc) - hl.at(K=kb))
                + (bbb * lstarn - (1.0 + lstarn * dqsat) * tabs) * (total_water.at(K=kc) - total_water.at(K=kb))
                + (bbb * constants.fac_cond - (1.0 + constants.fac_cond * dqsat) * tabs) * (qpl.at(K=kc) - qpl.at(K=kb))
                + (bbb * constants.fac_sub - (1.0 + constants.fac_sub * dqsat) * tabs) * (qpi.at(K=kc) - qpi.at(K=kb))
            )
        )

    with computation(PARALLEL), interval(1, None):
        bbb = 0.5 * (bbb + (1.0 + constants.epsv * qsatt - wrk - qpl[0, 0, -1] - qpi[0, 0, -1] + 1.61 * tabs[0, 0, -1] * dqsat) / (1.0 + lstarn * dqsat))
        brunt_edge = (
            0.5
            * (cld_sgs + cld_sgs[0, 0, -1])
            * betdz
            * (
                bbb * (hl - hl[0, 0, -1])
                + (bbb * lstarn - (1.0 + lstarn * dqsat) * tabs) * (total_water - total_water[0, 0, -1])
                + (bbb * constants.fac_cond - (1.0 + constants.fac_cond * dqsat) * tabs) * (qpl - qpl[0, 0, -1])
                + (bbb * constants.fac_sub - (1.0 + constants.fac_sub * dqsat) * tabs) * (qpi - qpi[0, 0, -1])
            )
        )

    with computation(PARALLEL), interval(...):
        bbb = 1.0 + constants.epsv * qv - qpl - qpi
        brunt = brunt + (1.0 - cld_sgs) * betdz * (
            bbb * (hl.at(K=kc) - hl.at(K=kb))
            + constants.epsv * tabs * (total_water.at(K=kc) - total_water.at(K=kb))
            + (bbb * constants.fac_cond - tabs) * (qpl.at(K=kc) - qpl.at(K=kb))
            + (bbb * constants.fac_sub - tabs) * (qpi.at(K=kc) - qpi.at(K=kb))
        )

    with computation(FORWARD), interval(1, None):
        bbb = 0.5 * (bbb + 1.0 + constants.epsv * qv[0, 0, -1] - qpl[0, 0, -1] - qpi[0, 0, -1])
        brunt_edge = brunt_edge + (1.0 - 0.5 * (cld_sgs + cld_sgs[0, 0, -1])) * betdz * (
            bbb * (hl - hl[0, 0, -1])
            + constants.epsv * tabs * (total_water - total_water[0, 0, -1])
            + (bbb * constants.fac_cond - tabs) * (qpl - qpl[0, 0, -1])
            + (bbb * constants.fac_sub - tabs) * (qpi - qpi[0, 0, -1])
        )

    with computation(PARALLEL), interval(...):
        if brunt < 1e-5 or zl < 0.75 * dryzpbl:
            brunt2 = constants.bruntmin
        else:
            brunt2 = brunt

    with computation(FORWARD), interval(0, 1):
        brunt_edge = brunt_edge[0, 0, 1]
        brunt2 = brunt2[0, 0, 1]

    with computation(FORWARD), interval(-1, None):
        brunt_edge[0, 0, 1] = brunt_edge.at(K=k_end)
        brunt2 = brunt2.at(K=k_end - 1)


def eddy_length3(
    tke: FloatField,
    thv: FloatField,
    zl: FloatField,
    dryzpbl: FloatFieldIJ,
    brunt2: FloatField,
    smixt: FloatField,
    smixt1: FloatField,
    smixt2: FloatField,
    smixt3: FloatField,
    lobukhov: FloatFieldIJ,
):
    """
    Calculate turbulent length scale: Part II

    Calculate parcel mixing length, surface length scale,
    turbulent length scale, and stability length scale.

    Arguments:
        tke [FloatField]: Turbulent kinetic energy [m2/s2]
        thv [FloatField]: ?
        zl [FloatField]: Height of the pressure levels above surface [m]
        dryzpbl [FloatFieldIJ]: Dry mass flux depth
        brunt2 [FloatField]: ?
        smixt [FloatField]: Total length scale [m]
        smixt1 [FloatField]: Surface length scale [m]
        smixt2 [FloatField]: Turbulent length scale [m]
        smixt3 [FloatField]: Stability length scale [m]
        lobukhov [FloatFieldIJ]: Monin-Obukhov Length [m]
    """
    from __externals__ import LENFAC1, LENFAC2, LENFAC3, LENOPT, k_end

    with computation(PARALLEL), interval(0, -1):
        tkes = sqrt(tke)
        kk = K
        wrk = thv + 0.2
        while kk < k_end and wrk > thv.at(K=kk):
            kk = kk + 1
        kk = kk - 1

        if abs(thv.at(K=kk + 1) - thv.at(K=kk)) > 0.01:
            l_par = zl.at(K=kk) + max(0.0, (wrk - thv.at(K=kk)) * (zl.at(K=kk + 1) - zl.at(K=kk)) / (thv.at(K=kk + 1) - thv.at(K=kk)))
        else:
            l_par = zl.at(K=kk)

    with computation(PARALLEL), interval(0, -1):
        kk = K
        wrk = thv - 0.2
        while kk > 0 and wrk < thv.at(K=kk):
            kk = kk - 1
        if kk == 0 and wrk < thv.at(K=0):
            kk = kk - 1
        kk = kk + 1

        if abs(thv.at(K=kk + 1) - thv.at(K=kk)) > 0.01:
            l_par = l_par - zl.at(K=kk) + max(0.0, (thv.at(K=kk) - wrk) * (zl.at(K=kk + 1) - zl.at(K=kk)) / (thv.at(K=kk + 1) - thv.at(K=kk)))
        else:
            l_par = l_par - zl.at(K=kk)

    with computation(PARALLEL), interval(0, -1):
        l_par = max(min(l_par, 1500.0), 25.0)

    with computation(PARALLEL), interval(0, -1):
        if LENOPT < 4:
            if lobukhov > 0.1:
                smixt1 = constants.vonk * zl * LENFAC1 / (1.0 + 3.0 * zl / lobukhov)
            elif lobukhov < -0.1:
                smixt1 = constants.vonk * zl * LENFAC1 * (1.0 - 10.0 * zl / lobukhov) ** 0.2
            else:
                smixt1 = constants.vonk * zl * LENFAC1

            smixt2 = sqrt(l_par * 400.0 * tkes) * LENFAC2

            if zl < 0.75 * dryzpbl or zl < 500.0:
                smixt3 = max(0.05, tkes) * 2.0 * LENFAC3 / (sqrt(brunt2))
            else:
                smixt3 = max(0.05, tkes) * LENFAC3 / (sqrt(brunt2))

    with computation(PARALLEL), interval(0, -1):
        if LENOPT < 4:
            smixt1 = max(min(constants.max_eddy_length_scale, smixt1), 0)
            smixt2 = max(min(constants.max_eddy_length_scale, smixt2), 0)
            smixt3 = max(min(constants.max_eddy_length_scale, smixt3), 0)

    with computation(PARALLEL), interval(0, -1):
        if LENOPT == 1:
            wrk1 = sqrt(3.0 / (1.0 / smixt2**2 + 1.0 / smixt3**2))
            if zl < 300.0:
                smixt = wrk1 + (smixt1 - wrk1) * exp(-(zl / 100.0))
            else:
                smixt = wrk1

        elif LENOPT == 2:
            smixt = 3.0 / (1.0 / smixt1 + 1.0 / smixt2 + 1.0 / smixt3)

        elif LENOPT == 3:
            if smixt1 <= 0.0 or smixt2 <= 0.0 or smixt3 <= 0.0:
                smixt = constants.min_eddy_length_scale
            else:
                smixt = sqrt(3.0 / (1.0 / smixt1**2 + 1.0 / smixt2**2 + 1.0 / smixt3**2))

    with computation(PARALLEL), interval(0, -1):
        if LENOPT == 4:
            wrk2 = 1.0 / (400.0 * tkes)
            wrk3 = sqrt(brunt2) / (0.7 * tkes)
            wrk1 = 1.0 / (wrk2 + wrk3)
            smixt = 3.3 * LENFAC1 * (wrk1 + (constants.vonk * zl - wrk1) * exp(-zl / (0.1 * dryzpbl)))
            smixt1 = 3.3 * LENFAC1 / wrk2
            smixt2 = 3.3 * LENFAC1 / wrk3
            smixt3 = 3.3 * LENFAC1 * constants.vonk * zl

    with computation(PARALLEL), interval(0, -1):
        smixt = max(constants.min_eddy_length_scale, smixt)

    with computation(PARALLEL), interval(0, -1):
        if zl > dryzpbl:
            smixt = smixt * (0.025 + 0.975 * exp(-(zl - dryzpbl) / 3000.0))

    with computation(PARALLEL), interval(-1, None):
        smixt = smixt[0, 0, -1]
        smixt1 = smixt1[0, 0, -1]
        smixt2 = smixt2[0, 0, -1]
        smixt3 = smixt3[0, 0, -1]


def solve_tke(
    adzl: FloatField,
    tkh: FloatField,
    wthv_sec: FloatField,
    wthv_mf: FloatField,
    thv: FloatField,
    brunt: FloatField,
    tke: FloatField,
    prnum: FloatField,
    smixt: FloatField,
    def2: FloatField,
    zl: FloatField,
    tke_mf: FloatField,
    tkesbbuoy: FloatField,
    tkesbshear: FloatField,
    tkesbdiss: FloatField,
    tscale1: FloatField,
):
    """
    Finish solving TKE equation

    Arguments:
        adzl [FloatField]: Layer thickness (i.e. zi(k+1)-zi(k)) - defined at levels [m]
        tkh [FloatField]: Diffusivity for heat [?]
        wthv_sec [FloatField]: Total buoyancy flux [?]
        wthv_mf [FloatField]: Buoyancy flux diagnosed from MF [?]
        thv [FloatField]: ?
        brunt [FloatField]: Moist Brunt-Vaisalla frequency [s^-1]
        tke [FloatField]: Turbulent kinetic energy [m2/s2]
        prnum [FloatField]: Prandtl number
        smixt [FloatField]: Total length scale [m]
        def2 [FloatField]: ?
        zl [FloatField]: Height of the pressure levels above surface [m]
        tke_mf [FloatField]: MF vertical velocity on edges [m/s]
        tkesbbuoy [FloatField]: TKE tendency from buoyancy
        tkesbshear [FloatField]: TKE tendency from shear
        tkesbdiss [FloatField]: TKE tendency from dissipation
        tscale1 [FloatField]: ?
    """
    from __externals__ import BUOYOPT, CeFAC, CesFAC, Ck, dtn, k_end

    with computation(PARALLEL), interval(...):
        Ce = CeFAC * Ck**3.0 / constants.Cs**4.0
        Ces = CesFAC * Ce

        if K == 0:
            ku = 1
            kd = 1
            Cek = Ces
        elif K == k_end:
            ku = K
            kd = K
            Cek = Ces
        else:
            Cek = Ce / 0.7
            ku = K + 1
            kd = K

        grd = adzl
        wrk = 0.5 * (tkh.at(K=ku) + tkh.at(K=kd))

        if BUOYOPT == 2:
            a_prod_bu = (constants.ggr / thv) * wthv_sec
        else:
            a_prod_bu = -1.0 * wrk * brunt + (constants.ggr / thv) * wthv_mf

        buoy_sgs = brunt

        if buoy_sgs <= 0.0:
            smix = grd
        else:
            smix = min(grd, max(0.1 * grd, 0.76 * sqrt(tke / (buoy_sgs + 1.0e-10))))

        Cee = Cek * (constants.pt19 + constants.pt51 * smix / grd)

        wrk = 0.5 * wrk * (prnum.at(K=ku) + prnum.at(K=kd))

        a_prod_sh = min(min(constants.tkhmax, wrk) * def2, 0.1)

        wtke = tke
        wtk2 = wtke
        wrk = (dtn * Cee) / smixt
        wrk1 = wtke + dtn * (a_prod_sh + a_prod_bu)

        wrk2 = constants.min_tke * (1.0 + 9.0 * exp(-zl / 100.0)) + 0.5 * (tke_mf.at(K=k_end - K + 1) + tke_mf.at(K=k_end - K))

        itr = 1
        while itr <= constants.nitr:
            wtke = min(max(wrk2, wtke), constants.max_tke)
            a_diss = wrk * sqrt(wtke)
            wtke = wrk1 / (1.0 + a_diss)
            wtke = constants.tkef1 * wtke + constants.tkef2 * wtk2
            wtk2 = wtke
            itr = itr + 1

        tke = min(max(wrk2, wtke), constants.max_tke)
        tscale1 = (dtn + dtn) / a_diss
        a_diss = (a_diss / dtn) * tke

        tkesbdiss = -a_diss
        tkesbshear = a_prod_sh
        tkesbbuoy = a_prod_bu


def environmental_tke(
    tscale1: FloatField,
    zl: FloatField,
    tke: FloatField,
    dryzpbl: FloatFieldIJ,
    brunt_edge: FloatField,
    prnum: FloatField,
    tkh: FloatField,
    isotropy: FloatField,
):
    """
    Average TKE from adjacent levels and subtract TKE diagnosed from EDMF
    updrafts to estimate an environmental TKE on edge.

    Arguments:
        tscale1 [FloatField]: ?
        zl [FloatField]: Height of the pressure levels above surface [m]
        tke [FloatField]: Turbulent kinetic energy [m2/s2]
        dryzpbl [FloatFieldIJ]: Dry mass flux depth
        brunt_edge [FloatField]: Brunt-Vaisalla frequency on edge ? [s^-1]
        prnum [FloatField]: Prandtl number
        tkh [FloatField]: Diffusivity for heat [?]
        isotropy [FloatField]: "Return-to-isotropy" eddy dissipation time scale [s]
    """
    from __externals__ import Ck, shoc_lambda

    with computation(PARALLEL), interval(1, None):
        wrk = 0.5 * (tscale1 + tscale1[0, 0, -1])
        lambda_zfac = 0.5 + 0.5 * tanh((zl - dryzpbl - 100.0) / 100)

        if brunt_edge <= 1e-5:
            isotropy = max(30.0, min(constants.max_eddy_dissipation_time_scale, wrk))
        else:
            isotropy = max(30.0, min(constants.max_eddy_dissipation_time_scale, wrk / max((1.0 + shoc_lambda * lambda_zfac * brunt_edge * wrk * wrk), 1.0e-10)))

        wrk1 = Ck / max(prnum, 1.0e-10)
        tkh_tmp = wrk1 * isotropy * 0.5 * (tke + tke[0, 0, -1])
        tkh = min(tkh_tmp, constants.tkhmax)

    with computation(FORWARD), interval(0, 1):
        isotropy = isotropy[0, 0, 1]


def flip_and_export(
    tkh_inv: FloatField,
    tkm_inv: FloatField,
    isotropy_inv: FloatField,
    tke_inv: FloatField,
    tkesbdiss: FloatField,
    tkh: FloatField,
    prnum: FloatField,
    isotropy: FloatField,
    tke: FloatField,
    tkesbdiss_inv: FloatField,
):
    """
    Assign exports and flip vertical.

    Arguments:
        tkh_inv [FloatField]: Eddy scalar diffusivity [?]
        tkm_inv [FloatField]: Eddy momentum diffusivity [?]
        isotropy_inv [FloatField]: Return to isotropy timescale [s]
        tke_inv [FloatField]: Turbulent kinetic energy [m2/s2]
        tkesbdiss [FloatField]: Dissipation [?]
        tkh [FloatField]: Diffusivity for heat [?]
        prnum [FloatField]: Prandtl number
        isotropy [FloatField]: Return to isotropy timescale [s]
        tke [FloatField]: Turbulent kinetic energy [m2/s2]
        tkesbdiss_inv [FloatField]: TKE tendency from dissipation
    """
    from __externals__ import k_end

    with computation(PARALLEL), interval(...):
        kinv = k_end - K
        tkh_tmp = tkh.at(K=kinv)
        tkm_tmp = min(constants.tkhmax, tkh.at(K=kinv) * prnum.at(K=kinv))
        isotropy_tmp = isotropy.at(K=kinv)
        tke_inv = tke.at(K=kinv)
        tkesbdiss_inv = tkesbdiss.at(K=kinv)

    with computation(FORWARD), interval(...):
        isotropy_inv[0, 0, 1] = isotropy_tmp
        tkm_inv[0, 0, 1] = tkm_tmp
        tkh_inv[0, 0, 1] = tkh_tmp


def flip_output_kinterface(
    input: FloatField,
    output: FloatField,
):
    """
    Assign and flip kinterface diagnostic outputs.

    Arguments:
        input [FloatField]: Kinterface field to flip
        output [FloatField]: Flipped field
    """
    from __externals__ import k_end

    with computation(PARALLEL), interval(...):
        kinv = k_end - K
        output = input.at(K=kinv)


def flip_output(
    input: FloatField,
    output: FloatField,
):
    """
    Assign and flip diagnostic outputs.

    Arguments:
        input [FloatField]: Field to flip
        output [FloatField]: Flipped field
    """
    from __externals__ import k_end

    with computation(PARALLEL), interval(...):
        kinv = k_end - K
        output = input.at(K=kinv)


def update_diffusivity(
    tkh_inv: FloatField,
    KH: FloatField,
):
    """
    Update diffusivity

    Arguments:
        tkh_inv [FloatField]: Eddy scalar diffusivity [?]
        KH [FloatField]: Diffusivity
    """
    with computation(PARALLEL), interval(1, None):
        KH = tkh_inv


def update_tkedissx(
    TKEDISSx: FloatField,
    TKEDISS: FloatField,
):
    """
    Update TKEDISSx

    Arguments:
        TKEDISSx[FloatField]: Dissipation [?]
        TKEDISS [FloatField]: Dissipation [?]
    """
    with computation(PARALLEL), interval(...):
        TKEDISSx = TKEDISS


class RUN_SHOC(NDSLRuntime):
    def __init__(
        self,
        stencil_factory: StencilFactory,
        quantity_factory: QuantityFactory,
        config: SHOCMFConfiguration,
        state: SHOCMFState,
    ) -> None:
        """
        Implementation of the Simplified High Order Closure (SHOC) scheme
        of Bogenschutz and Krueger (2013), J. Adv. Model. Earth Syst, 5, 195-211,
        doi: 10.1002/jame.200118.

        Arguments:
            stencil_factory (StencilFactory): Factory for creating stencil computations.
            quantity_factory (QuantityFactory): Factory for creating quantities.
            config (dataclass): Data class containing configuration dependent
            constants.
            state (dataclass): Data class containing SHOC state variables.
        """

        super().__init__(stencil_factory)

        self._config = config
        self._locals = SHOCMFLocals.make(self, quantity_factory)
        self._stencil_factory = stencil_factory
        self._quantity_factory = quantity_factory

        self._state = state

        self._setup_preliminary_inputs = self._stencil_factory.from_dims_halo(
            func=setup_preliminary_inputs,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._invert_interface_vars = self._stencil_factory.from_dims_halo(
            func=invert_interface_vars,
            compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        )

        self._invert_inputs = self._stencil_factory.from_dims_halo(
            func=invert_inputs,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._setup_derived_inputs = self._stencil_factory.from_dims_halo(
            func=setup_derived_inputs,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._define_vertical_grid_increments = self._stencil_factory.from_dims_halo(
            func=define_vertical_grid_increments,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._tke_shear_prod = self._stencil_factory.from_dims_halo(
            func=tke_shear_prod,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._calc_numbers = self._stencil_factory.from_dims_halo(func=calc_numbers, compute_dims=[I_DIM, J_DIM, K_DIM], externals={"PRNUMBER": config.PRNUMBER})

        self._reset_tke = self._stencil_factory.from_dims_halo(
            func=reset_tke,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._eddy_length2 = self._stencil_factory.from_dims_halo(
            func=eddy_length2,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._eddy_length3 = self._stencil_factory.from_dims_halo(
            func=eddy_length3,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"LENOPT": config.LENOPT, "LENFAC1": config.LENFAC1, "LENFAC2": config.LENFAC2, "LENFAC3": config.LENFAC3},
        )

        self._solve_tke = self._stencil_factory.from_dims_halo(
            func=solve_tke,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"BUOYOPT": config.BUOYOPT, "dtn": config.dtn, "CeFAC": config.CeFAC, "CesFAC": config.CesFAC, "Ck": config.Ck},
        )

        self._environmental_tke = self._stencil_factory.from_dims_halo(
            func=environmental_tke, compute_dims=[I_DIM, J_DIM, K_DIM], externals={"shoc_lambda": config.shoc_lambda, "Ck": config.Ck}
        )

        self._flip_and_export = self._stencil_factory.from_dims_halo(
            func=flip_and_export,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._flip_output = self._stencil_factory.from_dims_halo(
            func=flip_output,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._flip_output_kinterface = self._stencil_factory.from_dims_halo(
            func=flip_output_kinterface,
            compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        )

        self._update_diffusivity = self._stencil_factory.from_dims_halo(
            func=update_diffusivity,
            compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        )

        self._update_tkedissx = self._stencil_factory.from_dims_halo(
            func=update_tkedissx,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._set_value_k_interface = self._stencil_factory.from_dims_halo(
            func=set_value,
            compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        )

        self._set_value_3d = self._stencil_factory.from_dims_halo(
            func=set_value,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        saturation_vapor_pressure_table = get_saturation_vapor_pressure_table(self._stencil_factory)
        self._esw = saturation_vapor_pressure_table.esw
        self._ese = saturation_vapor_pressure_table.ese
        self._frz = saturation_vapor_pressure_table.frz
        self._lqu = saturation_vapor_pressure_table.lqu

    def __call__(
        self,
    ):
        """
        NDSL implementation of the Simplified High Order Closure (SHOC) scheme
        of Bogenschutz and Krueger (2013), J. Adv. Model. Earth Syst, 5, 195-211,
        doi: 10.1002/jame.200118. (further referred to as BK13)

        For NDSL-specific questions, email katrina.fandrich@nasa.gov
        """

        # Reset locals
        self._set_value_k_interface(self._locals.zi, Float(0.0))
        self._set_value_k_interface(self._locals.adzi, Float(0.0))
        self._set_value_k_interface(self._locals.RI, Float(0.0))
        self._set_value_k_interface(self._locals.prnum, Float(0.0))
        self._set_value_k_interface(self._locals.brunt_edge, Float(0.0))
        self._set_value_k_interface(self._locals.ZL0, Float(0.0))

        self._set_value_3d(self._locals.zl, Float(0.0))
        self._set_value_3d(self._locals.tkh, Float(0.0))
        self._set_value_3d(self._locals.prsl, Float(0.0))
        self._set_value_3d(self._locals.u, Float(0.0))
        self._set_value_3d(self._locals.v, Float(0.0))
        self._set_value_3d(self._locals.omega, Float(0.0))
        self._set_value_3d(self._locals.tabs, Float(0.0))
        self._set_value_3d(self._locals.qwv, Float(0.0))
        self._set_value_3d(self._locals.qcl, Float(0.0))
        self._set_value_3d(self._locals.qci, Float(0.0))
        self._set_value_3d(self._locals.cld_sgs, Float(0.0))
        self._set_value_3d(self._locals.tke, Float(0.0))
        self._set_value_3d(self._locals.wthv_sec, Float(0.0))
        self._set_value_3d(self._locals.wthv_mf, Float(0.0))
        self._set_value_3d(self._locals.qv, Float(0.0))
        self._set_value_3d(self._locals.thv, Float(0.0))
        self._set_value_3d(self._locals.qpl, Float(0.0))
        self._set_value_3d(self._locals.qpi, Float(0.0))
        self._set_value_3d(self._locals.total_water, Float(0.0))
        self._set_value_3d(self._locals.prespot, Float(0.0))
        self._set_value_3d(self._locals.hl, Float(0.0))
        self._set_value_3d(self._locals.adzl, Float(0.0))
        self._set_value_3d(self._locals.def2, Float(0.0))
        self._set_value_3d(self._locals.tkesbdiss, Float(0.0))
        self._set_value_3d(self._locals.tkesbshear, Float(0.0))
        self._set_value_3d(self._locals.tkesbbuoy, Float(0.0))
        self._set_value_3d(self._locals.brunt2, Float(0.0))
        self._set_value_3d(self._locals.smixt, Float(0.0))
        self._set_value_3d(self._locals.smixt1, Float(0.0))
        self._set_value_3d(self._locals.smixt2, Float(0.0))
        self._set_value_3d(self._locals.smixt3, Float(0.0))
        self._set_value_3d(self._locals.brunt, Float(0.0))
        self._set_value_3d(self._locals.tscale1, Float(0.0))
        self._set_value_3d(self._locals.isotropy, Float(0.0))
        self._set_value_3d(self._locals.bet, Float(0.0))
        self._set_value_3d(self._locals.dtqw, Float(0.0))
        self._set_value_3d(self._locals.dtqi, Float(0.0))
        self._set_value_3d(self._locals.gamaz, Float(0.0))
        self._set_value_3d(self._locals.QL, Float(0.0))
        self._set_value_3d(self._locals.QI, Float(0.0))
        self._set_value_3d(self._locals.QA, Float(0.0))
        self._set_value_3d(self._locals.Z, Float(0.0))
        self._set_value_3d(self._locals.PLO, Float(0.0))

        self._setup_preliminary_inputs(
            ZLE=self._state.input.ZLE,
            ZL0=self._locals.ZL0,
            QLTOT=self._state.input.QLTOT,
            QRTOT=self._state.input.QRTOT,
            QL=self._locals.QL,
            QI=self._locals.QI,
            QITOT=self._state.input.QITOT,
            QSTOT=self._state.input.QSTOT,
            QGTOT=self._state.input.QGTOT,
            QA=self._locals.QA,
            FCLD=self._state.input.FCLD,
            Z=self._locals.Z,
            PLE=self._state.input.PLE,
            PLO=self._locals.PLO,
        )

        self._invert_interface_vars(
            zi=self._locals.zi,
            phii_inv=self._locals.ZL0,
        )

        self._invert_inputs(
            zl=self._locals.zl,
            phil_inv=self._locals.Z,
            phii_inv=self._locals.ZL0,
            tkh=self._locals.tkh,
            tkh_inv=self._state.input_output.TKH,
            prsl=self._locals.prsl,
            prsl_inv=self._locals.PLO,
            u=self._locals.u,
            v=self._locals.v,
            u_inv=self._state.input.U,
            v_inv=self._state.input.V,
            omega=self._locals.omega,
            omega_inv=self._state.input.OMEGA,
            tabs=self._locals.tabs,
            tabs_inv=self._state.input.T,
            qwv=self._locals.qwv,
            qwv_inv=self._state.input.Q,
            qcl=self._locals.qcl,
            qc_inv=self._locals.QL,
            qci=self._locals.qci,
            qi_inv=self._locals.QI,
            cld_sgs=self._locals.cld_sgs,
            cld_sgs_inv=self._locals.QA,
            tke=self._locals.tke,
            tke_inv=self._state.input_output.TKESHOC,
            wthv_sec=self._locals.wthv_sec,
            wthv_sec_inv=self._state.input.WTHV2,
            wthv_mf=self._locals.wthv_mf,
            wthv_mf_inv=self._state.input.BUOYF,
        )

        self._setup_derived_inputs(
            prsl=self._locals.prsl,
            qv=self._locals.qv,
            qwv=self._locals.qwv,
            thv=self._locals.thv,
            tabs=self._locals.tabs,
            qcl=self._locals.qcl,
            qci=self._locals.qci,
            omega=self._state.input.OMEGA,
            qpl=self._locals.qpl,
            qpi=self._locals.qpi,
            total_water=self._locals.total_water,
            gamaz=self._locals.gamaz,
            zl=self._locals.zl,
            hl=self._locals.hl,
            bet=self._locals.bet,
        )

        self._define_vertical_grid_increments(
            adzi=self._locals.adzi,
            zl=self._locals.zl,
            adzl=self._locals.adzl,
            zi=self._locals.zi,
        )

        self._tke_shear_prod(
            def2=self._locals.def2,
            adzi=self._locals.adzi,
            u=self._locals.u,
            v=self._locals.v,
        )

        self._calc_numbers(
            u=self._locals.u,
            v=self._locals.v,
            adzi=self._locals.adzi,
            RI=self._locals.RI,
            prnum=self._locals.prnum,
            thv=self._locals.thv,
            tke_mf=self._state.input.MFTKE,
        )

        self._reset_tke(
            tke=self._locals.tke,
            tkesbdiss=self._locals.tkesbdiss,
            tkesbshear=self._locals.tkesbshear,
            tkesbbuoy=self._locals.tkesbbuoy,
        )

        self._eddy_length2(
            adzi=self._locals.adzi,
            bet=self._locals.bet,
            qcl=self._locals.qcl,
            qci=self._locals.qci,
            tabs=self._locals.tabs,
            prsl=self._locals.prsl,
            qpl=self._locals.qpl,
            qpi=self._locals.qpi,
            cld_sgs=self._locals.cld_sgs,
            hl=self._locals.hl,
            total_water=self._locals.total_water,
            brunt=self._locals.brunt,
            brunt2=self._locals.brunt2,
            brunt_edge=self._locals.brunt_edge,
            qv=self._locals.qv,
            zl=self._locals.zl,
            dryzpbl=self._state.input.DRYCBLH,
            frz=self._frz,
            lqu=self._lqu,
            ese=self._ese,
            esw=self._esw,
        )

        self._eddy_length3(
            tke=self._locals.tke,
            thv=self._locals.thv,
            zl=self._locals.zl,
            dryzpbl=self._state.input.DRYCBLH,
            brunt2=self._locals.brunt2,
            smixt=self._locals.smixt,
            smixt1=self._locals.smixt1,
            smixt2=self._locals.smixt2,
            smixt3=self._locals.smixt3,
            lobukhov=self._state.input.LOBUKHOV,
        )

        self._solve_tke(
            adzl=self._locals.adzl,
            tkh=self._locals.tkh,
            wthv_sec=self._locals.wthv_sec,
            wthv_mf=self._locals.wthv_mf,
            thv=self._locals.thv,
            brunt=self._locals.brunt,
            tke=self._locals.tke,
            prnum=self._locals.prnum,
            smixt=self._locals.smixt,
            def2=self._locals.def2,
            zl=self._locals.zl,
            tke_mf=self._state.input.MFTKE,
            tkesbbuoy=self._locals.tkesbbuoy,
            tkesbshear=self._locals.tkesbshear,
            tkesbdiss=self._locals.tkesbdiss,
            tscale1=self._locals.tscale1,
        )

        self._environmental_tke(
            tscale1=self._locals.tscale1,
            zl=self._locals.zl,
            tke=self._locals.tke,
            dryzpbl=self._state.input.DRYCBLH,
            brunt_edge=self._locals.brunt_edge,
            prnum=self._locals.prnum,
            tkh=self._locals.tkh,
            isotropy=self._locals.isotropy,
        )

        self._flip_and_export(
            tkh_inv=self._state.input_output.TKH,
            tkm_inv=self._state.output.KM,
            isotropy_inv=self._state.output.ISOTROPY,
            tke_inv=self._state.input_output.TKESHOC,
            tkesbdiss=self._locals.tkesbdiss,
            tkh=self._locals.tkh,
            prnum=self._locals.prnum,
            isotropy=self._locals.isotropy,
            tke=self._locals.tke,
            tkesbdiss_inv=self._state.output.TKEDISS,
        )

        if self._state.output.TKEBUOY is not None:
            self._flip_output(
                input=self._locals.tkesbbuoy,
                output=self._state.output.TKEBUOY,
            )

        if self._state.output.TKESHEAR is not None:
            self._flip_output(input=self._locals.tkesbshear, output=self._state.output.TKESHEAR)

        if self._state.output.LSHOC is not None:
            self._flip_output(
                input=self._locals.smixt,
                output=self._state.output.LSHOC,
            )

        if self._state.output.LSHOC1 is not None:
            self._flip_output(
                input=self._locals.smixt1,
                output=self._state.output.LSHOC1,
            )

        if self._state.output.LSHOC2 is not None:
            self._flip_output(
                input=self._locals.smixt2,
                output=self._state.output.LSHOC2,
            )

        if self._state.output.LSHOC3 is not None:
            self._flip_output(
                input=self._locals.smixt3,
                output=self._state.output.LSHOC3,
            )

        if self._state.output.BRUNTSHOC is not None:
            self._flip_output(input=self._locals.brunt, output=self._state.output.BRUNTSHOC)

        if self._state.output.SHOCPRNUM is not None:
            self._flip_output_kinterface(
                input=self._locals.prnum,
                output=self._state.output.SHOCPRNUM,
            )

        if self._state.output.RI is not None:
            self._flip_output_kinterface(
                input=self._locals.RI,
                output=self._state.output.RI,
            )

        self._update_diffusivity(
            tkh_inv=self._state.input_output.TKH,
            KH=self._state.output.KH,
        )

        if self._state.output.TKEDISSx is not None:
            self._update_tkedissx(
                TKEDISSx=self._state.output.TKEDISSx,
                TKEDISS=self._state.output.TKEDISS,
            )
