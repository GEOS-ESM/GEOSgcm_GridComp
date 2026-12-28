import pyTurbulence.constants as constants
from ndsl import NDSLRuntime, QuantityFactory, StencilFactory, State
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.dsl.gt4py import FORWARD, PARALLEL, K, computation, exp, interval, sqrt, tanh
from ndsl.dsl.typing import Float, FloatField, FloatFieldIJ
from ndsl.stencils.basic_operations import set_value
from pyMoist.saturation_tables import GlobalTable_saturation_tables, get_saturation_vapor_pressure_table
from pyMoist.saturation_tables.saturation_specific_humidity_functions import (
    saturation_specific_humidity_frozen_surface,
    saturation_specific_humidity_liquid_surface,
)
from pyTurbulence.SHOCMF.config import SHOCMFConfiguration
from pyTurbulence.SHOCMF.locals import SHOCMFLocals


def setup_preliminary_inputs(
    z_interface: FloatField,
    zl0: FloatField,
    frozen_condensate: FloatField,
    suspended_rain: FloatField,
    ql: FloatField,
    qi: FloatField,
    liquid_condensate: FloatField,
    suspended_snow: FloatField,
    suspended_graupel: FloatField,
    qa: FloatField,
    cloud_fraction: FloatField,
    z: FloatField,
    p_interface: FloatField,
    plo: FloatField,
):
    """
    Setup layer height, pressure, and virtual temperatures.

    Arguments:
        z_interface [FloatField]: Geopotential height [m]
        zl0 [FloatField]: Edge height above the surface [m]
        frozen_condensate [FloatField]: Liquid condensate mixing ratio [kg kg-1]
        suspended_rain [FloatField]: Suspended rain mixing ratio [kg kg-1]
        ql [FloatField]: ?
        qi [FloatField]: ?
        liquid_condensate [FloatField]: Frozen condensate mixing ratio [kg kg-1]
        suspended_snow [FloatField]: Suspended snow mixing ratio [kg kg-1]
        suspended_graupel [FloatField]: Suspended graupel mixing ratio [kg kg-1]
        qa [FloatField]: ?
        cloud_fraction [FloatField]: Cloud fraction [1]
        z [FloatField]: Layer height above surface [m]
        p_interface [FloatField]: Air pressure [Pa]
        plo [FloatField]: Layer pressure above surface [Pa]
    """
    from __externals__ import k_end

    with computation(FORWARD), interval(0, 1):
        zl0 = z_interface - z_interface.at(K=k_end + 1)

    with computation(FORWARD), interval(...):
        zl0[0, 0, 1] = z_interface[0, 0, 1] - z_interface.at(K=k_end + 1)

    with computation(FORWARD), interval(-1, None):
        zl0[0, 0, 1] = z_interface - z_interface.at(K=k_end)

    with computation(PARALLEL), interval(...):
        ql = frozen_condensate + suspended_rain
        qi = liquid_condensate + suspended_snow + suspended_graupel
        qa = cloud_fraction
        z = 0.5 * (zl0 + zl0[0, 0, 1])
        plo = 0.5 * (p_interface + p_interface[0, 0, 1])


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
        thv = tabs * (1.0 + constants.EPSV * qv - qcl - qci)
        qpl = 0.0
        qpi = 0.0
        total_water = qcl + qci + qv
        prespot = (constants.MAPL_P00 * wrk) ** constants.KAPA
        bet = constants.GGR / (tabs * prespot)
        thv = thv * prespot

        gamaz = constants.GOCP * zl

        hl = tabs + gamaz - constants.FAC_COND * (qcl + qpl) - constants.FAC_FUS * (qci + qpi)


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
    mass_flux_vertical_velocity_on_edges: FloatField,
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
        mass_flux_vertical_velocity_on_edges [FloatField]: MF vertical velocity on edges [m/s]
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
        RI[0, 0, 1] = constants.GGR * ((thv[0, 0, 1] - thv) / adzi) / (0.5 * (thv + thv[0, 0, 1]) * (DU**2))

    with computation(FORWARD), interval(...):
        kinv = k_end + 1 - K
        if PRNUMBER < 0.0:
            if RI <= 0.0 or mass_flux_vertical_velocity_on_edges.at(K=kinv) > 1e-4:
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
        tke = max(constants.MIN_TKE, tke)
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
    dry_mass_flux_depth: FloatFieldIJ,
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
        dry_mass_flux_depth [FloatFieldIJ]: Dry mass flux depth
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
        lstarn = constants.FAC_COND + (1.0 - omn) * constants.FAC_FUS
        qsat_liq, dqsat_liq = saturation_specific_humidity_liquid_surface(esw, lqu, tabs, prsl)
        qsat_ice, dqsat_ice = saturation_specific_humidity_frozen_surface(ese, frz, tabs, prsl)
        qsatt = omn * qsat_liq + (1.0 - omn) * qsat_ice
        dqsat = omn * dqsat_liq + (1.0 - omn) * dqsat_ice
        bbb = (1.0 + constants.EPSV * qsatt - wrk - qpl - qpi + 1.61 * tabs * dqsat) / (1.0 + lstarn * dqsat)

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
                + (bbb * lstarn - (1.0 + lstarn * dqsat) * tabs)
                * (total_water.at(K=kc) - total_water.at(K=kb))
                + (bbb * constants.FAC_COND - (1.0 + constants.FAC_COND * dqsat) * tabs)
                * (qpl.at(K=kc) - qpl.at(K=kb))
                + (bbb * constants.FAC_SUB - (1.0 + constants.FAC_SUB * dqsat) * tabs)
                * (qpi.at(K=kc) - qpi.at(K=kb))
            )
        )

    with computation(PARALLEL), interval(1, None):
        bbb = 0.5 * (
            bbb
            + (
                1.0
                + constants.EPSV * qsatt
                - wrk
                - qpl[0, 0, -1]
                - qpi[0, 0, -1]
                + 1.61 * tabs[0, 0, -1] * dqsat
            )
            / (1.0 + lstarn * dqsat)
        )
        brunt_edge = (
            0.5
            * (cld_sgs + cld_sgs[0, 0, -1])
            * betdz
            * (
                bbb * (hl - hl[0, 0, -1])
                + (bbb * lstarn - (1.0 + lstarn * dqsat) * tabs) * (total_water - total_water[0, 0, -1])
                + (bbb * constants.FAC_COND - (1.0 + constants.FAC_COND * dqsat) * tabs)
                * (qpl - qpl[0, 0, -1])
                + (bbb * constants.FAC_SUB - (1.0 + constants.FAC_SUB * dqsat) * tabs) * (qpi - qpi[0, 0, -1])
            )
        )

    with computation(PARALLEL), interval(...):
        bbb = 1.0 + constants.EPSV * qv - qpl - qpi
        brunt = brunt + (1.0 - cld_sgs) * betdz * (
            bbb * (hl.at(K=kc) - hl.at(K=kb))
            + constants.EPSV * tabs * (total_water.at(K=kc) - total_water.at(K=kb))
            + (bbb * constants.FAC_COND - tabs) * (qpl.at(K=kc) - qpl.at(K=kb))
            + (bbb * constants.FAC_SUB - tabs) * (qpi.at(K=kc) - qpi.at(K=kb))
        )

    with computation(FORWARD), interval(1, None):
        bbb = 0.5 * (bbb + 1.0 + constants.EPSV * qv[0, 0, -1] - qpl[0, 0, -1] - qpi[0, 0, -1])
        brunt_edge = brunt_edge + (1.0 - 0.5 * (cld_sgs + cld_sgs[0, 0, -1])) * betdz * (
            bbb * (hl - hl[0, 0, -1])
            + constants.EPSV * tabs * (total_water - total_water[0, 0, -1])
            + (bbb * constants.FAC_COND - tabs) * (qpl - qpl[0, 0, -1])
            + (bbb * constants.FAC_SUB - tabs) * (qpi - qpi[0, 0, -1])
        )

    with computation(PARALLEL), interval(...):
        if brunt < 1e-5 or zl < 0.75 * dry_mass_flux_depth:
            brunt2 = constants.BRUNTMIN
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
    dry_mass_flux_depth: FloatFieldIJ,
    brunt2: FloatField,
    smixt: FloatField,
    smixt1: FloatField,
    smixt2: FloatField,
    smixt3: FloatField,
    monin_obukhov_length: FloatFieldIJ,
):
    """
    Calculate turbulent length scale: Part II

    Calculate parcel mixing length, surface length scale,
    turbulent length scale, and stability length scale.

    Arguments:
        tke [FloatField]: Turbulent kinetic energy [m2/s2]
        thv [FloatField]: ?
        zl [FloatField]: Height of the pressure levels above surface [m]
        dry_mass_flux_depth [FloatFieldIJ]: Dry mass flux depth
        brunt2 [FloatField]: ?
        smixt [FloatField]: Total length scale [m]
        smixt1 [FloatField]: Surface length scale [m]
        smixt2 [FloatField]: Turbulent length scale [m]
        smixt3 [FloatField]: Stability length scale [m]
        monin_obukhov_length [FloatFieldIJ]: Monin-Obukhov Length [m]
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
            l_par = zl.at(K=kk) + max(
                0.0,
                (wrk - thv.at(K=kk)) * (zl.at(K=kk + 1) - zl.at(K=kk)) / (thv.at(K=kk + 1) - thv.at(K=kk)),
            )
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
            l_par = (
                l_par
                - zl.at(K=kk)
                + max(
                    0.0,
                    (thv.at(K=kk) - wrk)
                    * (zl.at(K=kk + 1) - zl.at(K=kk))
                    / (thv.at(K=kk + 1) - thv.at(K=kk)),
                )
            )
        else:
            l_par = l_par - zl.at(K=kk)

    with computation(PARALLEL), interval(0, -1):
        l_par = max(min(l_par, 1500.0), 25.0)

    with computation(PARALLEL), interval(0, -1):
        if LENOPT < 4:
            if monin_obukhov_length > 0.1:
                smixt1 = constants.VONK * zl * LENFAC1 / (1.0 + 3.0 * zl / monin_obukhov_length)
            elif monin_obukhov_length < -0.1:
                smixt1 = constants.VONK * zl * LENFAC1 * (1.0 - 10.0 * zl / monin_obukhov_length) ** 0.2
            else:
                smixt1 = constants.VONK * zl * LENFAC1

            smixt2 = sqrt(l_par * 400.0 * tkes) * LENFAC2

            if zl < 0.75 * dry_mass_flux_depth or zl < 500.0:
                smixt3 = max(0.05, tkes) * 2.0 * LENFAC3 / (sqrt(brunt2))
            else:
                smixt3 = max(0.05, tkes) * LENFAC3 / (sqrt(brunt2))

    with computation(PARALLEL), interval(0, -1):
        if LENOPT < 4:
            smixt1 = max(min(constants.MAX_EDDY_LENGTH_SCALE, smixt1), 0)
            smixt2 = max(min(constants.MAX_EDDY_LENGTH_SCALE, smixt2), 0)
            smixt3 = max(min(constants.MAX_EDDY_LENGTH_SCALE, smixt3), 0)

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
                smixt = constants.MIN_EDDY_LENGTH_SCALE
            else:
                smixt = sqrt(3.0 / (1.0 / smixt1**2 + 1.0 / smixt2**2 + 1.0 / smixt3**2))

    with computation(PARALLEL), interval(0, -1):
        if LENOPT == 4:
            wrk2 = 1.0 / (400.0 * tkes)
            wrk3 = sqrt(brunt2) / (0.7 * tkes)
            wrk1 = 1.0 / (wrk2 + wrk3)
            smixt = (
                3.3 * LENFAC1 * (wrk1 + (constants.VONK * zl - wrk1) * exp(-zl / (0.1 * dry_mass_flux_depth)))
            )
            smixt1 = 3.3 * LENFAC1 / wrk2
            smixt2 = 3.3 * LENFAC1 / wrk3
            smixt3 = 3.3 * LENFAC1 * constants.VONK * zl

    with computation(PARALLEL), interval(0, -1):
        smixt = max(constants.MIN_EDDY_LENGTH_SCALE, smixt)

    with computation(PARALLEL), interval(0, -1):
        if zl > dry_mass_flux_depth:
            smixt = smixt * (0.025 + 0.975 * exp(-(zl - dry_mass_flux_depth) / 3000.0))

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
    mass_flux_vertical_velocity_on_edges: FloatField,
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
        mass_flux_vertical_velocity_on_edges [FloatField]: MF vertical velocity on edges [m/s]
        tkesbbuoy [FloatField]: TKE tendency from buoyancy
        tkesbshear [FloatField]: TKE tendency from shear
        tkesbdiss [FloatField]: TKE tendency from dissipation
        tscale1 [FloatField]: ?
    """
    from __externals__ import BUOYOPT, CEFAC, CESFAC, CK, DTN, k_end

    with computation(PARALLEL), interval(...):
        Ce = CEFAC * CK**3.0 / constants.CS**4.0
        Ces = CESFAC * Ce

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
            a_prod_bu = (constants.GGR / thv) * wthv_sec
        else:
            a_prod_bu = -1.0 * wrk * brunt + (constants.GGR / thv) * wthv_mf

        buoy_sgs = brunt

        if buoy_sgs <= 0.0:
            smix = grd
        else:
            smix = min(grd, max(0.1 * grd, 0.76 * sqrt(tke / (buoy_sgs + 1.0e-10))))

        Cee = Cek * (constants.PT19 + constants.PT51 * smix / grd)

        wrk = 0.5 * wrk * (prnum.at(K=ku) + prnum.at(K=kd))

        a_prod_sh = min(min(constants.TKHMAX, wrk) * def2, 0.1)

        wtke = tke
        wtk2 = wtke
        wrk = (DTN * Cee) / smixt
        wrk1 = wtke + DTN * (a_prod_sh + a_prod_bu)

        wrk2 = constants.MIN_TKE * (1.0 + 9.0 * exp(-zl / 100.0)) + 0.5 * (
            mass_flux_vertical_velocity_on_edges.at(K=k_end - K + 1)
            + mass_flux_vertical_velocity_on_edges.at(K=k_end - K)
        )

        itr = 1
        while itr <= constants.NITR:
            wtke = min(max(wrk2, wtke), constants.MAX_TKE)
            a_diss = wrk * sqrt(wtke)
            wtke = wrk1 / (1.0 + a_diss)
            wtke = constants.TKEF1 * wtke + constants.TKEF2 * wtk2
            wtk2 = wtke
            itr = itr + 1

        tke = min(max(wrk2, wtke), constants.MAX_TKE)
        tscale1 = (DTN + DTN) / a_diss
        a_diss = (a_diss / DTN) * tke

        tkesbdiss = -a_diss
        tkesbshear = a_prod_sh
        tkesbbuoy = a_prod_bu


def environmental_tke(
    tscale1: FloatField,
    zl: FloatField,
    tke: FloatField,
    dry_mass_flux_depth: FloatFieldIJ,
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
        dry_mass_flux_depth [FloatFieldIJ]: Dry mass flux depth
        brunt_edge [FloatField]: Brunt-Vaisalla frequency on edge ? [s^-1]
        prnum [FloatField]: Prandtl number
        tkh [FloatField]: Diffusivity for heat [?]
        isotropy [FloatField]: "Return-to-isotropy" eddy dissipation time scale [s]
    """
    from __externals__ import CK, SHOC_LAMBDA

    with computation(PARALLEL), interval(1, None):
        wrk = 0.5 * (tscale1 + tscale1[0, 0, -1])
        lambda_zfac = 0.5 + 0.5 * tanh((zl - dry_mass_flux_depth - 100.0) / 100)

        if brunt_edge <= 1e-5:
            isotropy = max(30.0, min(constants.MAX_EDDY_DISSIPATION_TIME_SCALE, wrk))
        else:
            isotropy = max(
                30.0,
                min(
                    constants.MAX_EDDY_DISSIPATION_TIME_SCALE,
                    wrk / max((1.0 + SHOC_LAMBDA * lambda_zfac * brunt_edge * wrk * wrk), 1.0e-10),
                ),
            )

        wrk1 = CK / max(prnum, 1.0e-10)
        tkh_tmp = wrk1 * isotropy * 0.5 * (tke + tke[0, 0, -1])
        tkh = min(tkh_tmp, constants.TKHMAX)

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
        tkm_tmp = min(constants.TKHMAX, tkh.at(K=kinv) * prnum.at(K=kinv))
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
    kh: FloatField,
):
    """
    Update diffusivity

    Arguments:
        tkh_inv [FloatField]: Eddy scalar diffusivity [?]
        kh [FloatField]: Diffusivity
    """
    with computation(PARALLEL), interval(1, None):
        kh = tkh_inv


def update_tkedissx(
    tkedissx: FloatField,
    tkediss: FloatField,
):
    """
    Update tkedissx

    Arguments:
        tkedissx [FloatField]: Dissipation [?]
        tkediss [FloatField]: Dissipation [?]
    """
    with computation(PARALLEL), interval(...):
        tkedissx = tkediss


class RUN_SHOC(NDSLRuntime):
    def __init__(
        self,
        stencil_factory: StencilFactory,
        quantity_factory: QuantityFactory,
        config: SHOCMFConfiguration,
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
        self._locals = SHOCMFLocals.make_locals(quantity_factory)
        self._stencil_factory = stencil_factory
        self._quantity_factory = quantity_factory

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

        self._calc_numbers = self._stencil_factory.from_dims_halo(
            func=calc_numbers, compute_dims=[I_DIM, J_DIM, K_DIM], externals={"PRNUMBER": config.PRNUMBER}
        )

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
            externals={
                "LENOPT": config.LENOPT,
                "LENFAC1": config.LENFAC1,
                "LENFAC2": config.LENFAC2,
                "LENFAC3": config.LENFAC3,
            },
        )

        self._solve_tke = self._stencil_factory.from_dims_halo(
            func=solve_tke,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "BUOYOPT": config.BUOYOPT,
                "DTN": config.DTN,
                "CEFAC": config.CEFAC,
                "CESFAC": config.CESFAC,
                "CK": config.CK,
            },
        )

        self._environmental_tke = self._stencil_factory.from_dims_halo(
            func=environmental_tke,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"SHOC_LAMBDA": config.SHOC_LAMBDA, "CK": config.CK},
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
        state: State,
    ):
        """
        NDSL implementation of the Simplified High Order Closure (SHOC) scheme
        of Bogenschutz and Krueger (2013), J. Adv. Model. Earth Syst, 5, 195-211,
        doi: 10.1002/jame.200118. (further referred to as BK13)

        For NDSL-specific questions, email katrina.fandrich@nasa.gov
        """

        # Reset locals
        self._set_value_k_interface(self._locals.shoc.zi, Float(0.0))
        self._set_value_k_interface(self._locals.shoc.adzi, Float(0.0))
        self._set_value_k_interface(self._locals.shoc.ri, Float(0.0))
        self._set_value_k_interface(self._locals.shoc.prnum, Float(0.0))
        self._set_value_k_interface(self._locals.shoc.brunt_edge, Float(0.0))
        self._set_value_k_interface(self._locals.shoc.zl0, Float(0.0))

        self._set_value_3d(self._locals.shoc.zl, Float(0.0))
        self._set_value_3d(self._locals.shoc.tkh, Float(0.0))
        self._set_value_3d(self._locals.shoc.prsl, Float(0.0))
        self._set_value_3d(self._locals.shoc.u, Float(0.0))
        self._set_value_3d(self._locals.shoc.v, Float(0.0))
        self._set_value_3d(self._locals.shoc.omega, Float(0.0))
        self._set_value_3d(self._locals.shoc.tabs, Float(0.0))
        self._set_value_3d(self._locals.shoc.qwv, Float(0.0))
        self._set_value_3d(self._locals.shoc.qcl, Float(0.0))
        self._set_value_3d(self._locals.shoc.qci, Float(0.0))
        self._set_value_3d(self._locals.shoc.cld_sgs, Float(0.0))
        self._set_value_3d(self._locals.shoc.tke, Float(0.0))
        self._set_value_3d(self._locals.shoc.wthv_sec, Float(0.0))
        self._set_value_3d(self._locals.shoc.wthv_mf, Float(0.0))
        self._set_value_3d(self._locals.shoc.qv, Float(0.0))
        self._set_value_3d(self._locals.shoc.thv, Float(0.0))
        self._set_value_3d(self._locals.shoc.qpl, Float(0.0))
        self._set_value_3d(self._locals.shoc.qpi, Float(0.0))
        self._set_value_3d(self._locals.shoc.total_water, Float(0.0))
        self._set_value_3d(self._locals.shoc.prespot, Float(0.0))
        self._set_value_3d(self._locals.shoc.hl, Float(0.0))
        self._set_value_3d(self._locals.shoc.adzl, Float(0.0))
        self._set_value_3d(self._locals.shoc.def2, Float(0.0))
        self._set_value_3d(self._locals.shoc.tkesbdiss, Float(0.0))
        self._set_value_3d(self._locals.shoc.tkesbshear, Float(0.0))
        self._set_value_3d(self._locals.shoc.tkesbbuoy, Float(0.0))
        self._set_value_3d(self._locals.shoc.brunt2, Float(0.0))
        self._set_value_3d(self._locals.shoc.smixt, Float(0.0))
        self._set_value_3d(self._locals.shoc.smixt1, Float(0.0))
        self._set_value_3d(self._locals.shoc.smixt2, Float(0.0))
        self._set_value_3d(self._locals.shoc.smixt3, Float(0.0))
        self._set_value_3d(self._locals.shoc.brunt, Float(0.0))
        self._set_value_3d(self._locals.shoc.tscale1, Float(0.0))
        self._set_value_3d(self._locals.shoc.isotropy, Float(0.0))
        self._set_value_3d(self._locals.shoc.bet, Float(0.0))
        self._set_value_3d(self._locals.shoc.dtqw, Float(0.0))
        self._set_value_3d(self._locals.shoc.dtqi, Float(0.0))
        self._set_value_3d(self._locals.shoc.gamaz, Float(0.0))
        self._set_value_3d(self._locals.shoc.ql, Float(0.0))
        self._set_value_3d(self._locals.shoc.qi, Float(0.0))
        self._set_value_3d(self._locals.shoc.qa, Float(0.0))
        self._set_value_3d(self._locals.shoc.z, Float(0.0))
        self._set_value_3d(self._locals.shoc.plo, Float(0.0))

        self._setup_preliminary_inputs(
            z_interface=state.shoc.z_interface,
            zl0=self._locals.shoc.zl0,
            frozen_condensate=state.shoc.liquid_condensate,
            suspended_rain=state.shoc.suspended_rain,
            ql=self._locals.shoc.ql,
            qi=self._locals.shoc.qi,
            liquid_condensate=state.shoc.frozen_condensate,
            suspended_snow=state.shoc.suspended_snow,
            suspended_graupel=state.shoc.suspended_graupel,
            qa=self._locals.shoc.qa,
            cloud_fraction=state.shoc.cloud_fraction,
            z=self._locals.shoc.z,
            p_interface=state.shoc.p_interface,
            plo=self._locals.shoc.plo,
        )

        self._invert_interface_vars(
            zi=self._locals.shoc.zi,
            phii_inv=self._locals.shoc.zl0,
        )

        self._invert_inputs(
            zl=self._locals.shoc.zl,
            phil_inv=self._locals.shoc.z,
            phii_inv=self._locals.shoc.zl0,
            tkh=self._locals.shoc.tkh,
            tkh_inv=state.shoc.turbulent_diffusivity,
            prsl=self._locals.shoc.prsl,
            prsl_inv=self._locals.shoc.plo,
            u=self._locals.shoc.u,
            v=self._locals.shoc.v,
            u_inv=state.shoc.u,
            v_inv=state.shoc.v,
            omega=self._locals.shoc.omega,
            omega_inv=state.shoc.omega,
            tabs=self._locals.shoc.tabs,
            tabs_inv=state.shoc.t,
            qwv=self._locals.shoc.qwv,
            qwv_inv=state.shoc.vapor,
            qcl=self._locals.shoc.qcl,
            qc_inv=self._locals.shoc.ql,
            qci=self._locals.shoc.qci,
            qi_inv=self._locals.shoc.qi,
            cld_sgs=self._locals.shoc.cld_sgs,
            cld_sgs_inv=self._locals.shoc.qa,
            tke=self._locals.shoc.tke,
            tke_inv=state.shoc.turbulent_kinetic_energy,
            wthv_sec=self._locals.shoc.wthv_sec,
            wthv_sec_inv=state.shoc.buoyancy_flux,
            wthv_mf=self._locals.shoc.wthv_mf,
            wthv_mf_inv=state.shoc.updraft_buoyancy_flux,
        )

        self._setup_derived_inputs(
            prsl=self._locals.shoc.prsl,
            qv=self._locals.shoc.qv,
            qwv=self._locals.shoc.qwv,
            thv=self._locals.shoc.thv,
            tabs=self._locals.shoc.tabs,
            qcl=self._locals.shoc.qcl,
            qci=self._locals.shoc.qci,
            omega=state.shoc.omega,
            qpl=self._locals.shoc.qpl,
            qpi=self._locals.shoc.qpi,
            total_water=self._locals.shoc.total_water,
            gamaz=self._locals.shoc.gamaz,
            zl=self._locals.shoc.zl,
            hl=self._locals.shoc.hl,
            bet=self._locals.shoc.bet,
        )

        self._define_vertical_grid_increments(
            adzi=self._locals.shoc.adzi,
            zl=self._locals.shoc.zl,
            adzl=self._locals.shoc.adzl,
            zi=self._locals.shoc.zi,
        )

        self._tke_shear_prod(
            def2=self._locals.shoc.def2,
            adzi=self._locals.shoc.adzi,
            u=self._locals.shoc.u,
            v=self._locals.shoc.v,
        )

        self._calc_numbers(
            u=self._locals.shoc.u,
            v=self._locals.shoc.v,
            adzi=self._locals.shoc.adzi,
            RI=self._locals.shoc.ri,
            prnum=self._locals.shoc.prnum,
            thv=self._locals.shoc.thv,
            mass_flux_vertical_velocity_on_edges=state.shoc.mass_flux_vertical_velocity_on_edges,
        )

        self._reset_tke(
            tke=self._locals.shoc.tke,
            tkesbdiss=self._locals.shoc.tkesbdiss,
            tkesbshear=self._locals.shoc.tkesbshear,
            tkesbbuoy=self._locals.shoc.tkesbbuoy,
        )

        self._eddy_length2(
            adzi=self._locals.shoc.adzi,
            bet=self._locals.shoc.bet,
            qcl=self._locals.shoc.qcl,
            qci=self._locals.shoc.qci,
            tabs=self._locals.shoc.tabs,
            prsl=self._locals.shoc.prsl,
            qpl=self._locals.shoc.qpl,
            qpi=self._locals.shoc.qpi,
            cld_sgs=self._locals.shoc.cld_sgs,
            hl=self._locals.shoc.hl,
            total_water=self._locals.shoc.total_water,
            brunt=self._locals.shoc.brunt,
            brunt2=self._locals.shoc.brunt2,
            brunt_edge=self._locals.shoc.brunt_edge,
            qv=self._locals.shoc.qv,
            zl=self._locals.shoc.zl,
            dry_mass_flux_depth=state.shoc.dry_mass_flux_depth,
            frz=self._frz,
            lqu=self._lqu,
            ese=self._ese,
            esw=self._esw,
        )

        self._eddy_length3(
            tke=self._locals.shoc.tke,
            thv=self._locals.shoc.thv,
            zl=self._locals.shoc.zl,
            dry_mass_flux_depth=state.shoc.dry_mass_flux_depth,
            brunt2=self._locals.shoc.brunt2,
            smixt=self._locals.shoc.smixt,
            smixt1=self._locals.shoc.smixt1,
            smixt2=self._locals.shoc.smixt2,
            smixt3=self._locals.shoc.smixt3,
            monin_obukhov_length=state.shoc.monin_obukhov_length,
        )

        self._solve_tke(
            adzl=self._locals.shoc.adzl,
            tkh=self._locals.shoc.tkh,
            wthv_sec=self._locals.shoc.wthv_sec,
            wthv_mf=self._locals.shoc.wthv_mf,
            thv=self._locals.shoc.thv,
            brunt=self._locals.shoc.brunt,
            tke=self._locals.shoc.tke,
            prnum=self._locals.shoc.prnum,
            smixt=self._locals.shoc.smixt,
            def2=self._locals.shoc.def2,
            zl=self._locals.shoc.zl,
            mass_flux_vertical_velocity_on_edges=state.shoc.mass_flux_vertical_velocity_on_edges,
            tkesbbuoy=self._locals.shoc.tkesbbuoy,
            tkesbshear=self._locals.shoc.tkesbshear,
            tkesbdiss=self._locals.shoc.tkesbdiss,
            tscale1=self._locals.shoc.tscale1,
        )

        self._environmental_tke(
            tscale1=self._locals.shoc.tscale1,
            zl=self._locals.shoc.zl,
            tke=self._locals.shoc.tke,
            dry_mass_flux_depth=state.shoc.dry_mass_flux_depth,
            brunt_edge=self._locals.shoc.brunt_edge,
            prnum=self._locals.shoc.prnum,
            tkh=self._locals.shoc.tkh,
            isotropy=self._locals.shoc.isotropy,
        )

        self._flip_and_export(
            tkh_inv=state.shoc.turbulent_diffusivity,
            tkm_inv=state.shoc.momentum_diffusivity,
            isotropy_inv=state.shoc.isotropy,
            tke_inv=state.shoc.turbulent_kinetic_energy,
            tkesbdiss=self._locals.shoc.tkesbdiss,
            tkh=self._locals.shoc.tkh,
            prnum=self._locals.shoc.prnum,
            isotropy=self._locals.shoc.isotropy,
            tke=self._locals.shoc.tke,
            tkesbdiss_inv=state.shoc.tke_dissipation,
        )

        if state.shoc.tke_buoyancy_tendency is not None:
            self._flip_output(
                input=self._locals.shoc.tkesbbuoy,
                output=state.shoc.tke_buoyancy_tendency,
            )

        if state.shoc.tke_shear_production is not None:
            self._flip_output(input=self._locals.shoc.tkesbshear, output=state.shoc.tke_shear_production)

        if state.shoc.eddy_dissipation_length is not None:
            self._flip_output(
                input=self._locals.shoc.smixt,
                output=state.shoc.eddy_dissipation_length,
            )

        if state.shoc.dissipation_length_term1 is not None:
            self._flip_output(
                input=self._locals.shoc.smixt1,
                output=state.shoc.dissipation_length_term1,
            )

        if state.shoc.dissipation_length_term2 is not None:
            self._flip_output(
                input=self._locals.shoc.smixt2,
                output=state.shoc.dissipation_length_term2,
            )

        if state.shoc.dissipation_length_term3 is not None:
            self._flip_output(
                input=self._locals.shoc.smixt3,
                output=state.shoc.dissipation_length_term3,
            )

        if state.shoc.brunt_vaisalla_frequency is not None:
            self._flip_output(input=self._locals.shoc.brunt, output=state.shoc.brunt_vaisalla_frequency)

        if state.shoc.prandtl_number is not None:
            self._flip_output_kinterface(
                input=self._locals.shoc.prnum,
                output=state.shoc.prandtl_number,
            )

        if state.shoc.richardson_number is not None:
            self._flip_output_kinterface(
                input=self._locals.shoc.ri,
                output=state.shoc.richardson_number,
            )

        self._update_diffusivity(
            tkh_inv=state.shoc.turbulent_diffusivity,
            kh=state.shoc.total_scalar_diffusivity,
        )

        if state.shoc.tke_dissipation_x is not None:
            self._update_tkedissx(
                tkedissx=state.shoc.tke_dissipation_x,
                tkediss=state.shoc.tke_dissipation,
            )
