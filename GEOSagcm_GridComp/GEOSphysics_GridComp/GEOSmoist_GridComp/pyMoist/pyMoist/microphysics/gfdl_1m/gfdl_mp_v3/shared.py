from ndsl.dsl.gt4py import FORWARD, PARALLEL, computation, exp, float32, float64, function, interval, log, sqrt
from ndsl.dsl.typing import Bool, Float, Float64, FloatField, FloatField64, FloatFieldIJ, Int

from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.config import GFDLMPV3TableL3xL10, GFDLMPV3TableL4, GFDLMPV3TableL5
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.constants import C_LIQ, CFMIN, DT_FR, ONE_R8, QCMIN, QFMIN, QPMIN, RGRAV, RHOW, RVGAS, TCOND, TICE, VDIFU
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.saturation_table_functions import saturation_specific_humidity
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.saturation_tables import GFDLMPV3SaturationTable
from pyMoist.shared.cloud_processes import ice_fraction


@function
def accretion_2d(
    condensate_x_density: Float,
    density_factor: Float,
    c: Float,
    blin: Float,
    mu: Float,
):
    """accretion function, Lin et al. (1983)

    Args:
        condensate_x_density (Float): Input value for the product of hydrometeor condensate amount and air density.
        density_factor (Float): Input value for air-density correction factor.
        c (Float): Input value for the accretion coefficient.
        blin (Float): Input value for fall-speed exponent.
        mu (Float): Input value for particle-size distribution shape parameter.
    """
    return density_factor * c * exp((2 + mu + blin) / (mu + 3) * log(6 * condensate_x_density))


@function
def accretion_3d(
    v1: Float,
    v2: Float,
    condensate_1: Float,
    condensate_2: Float,
    density: Float,
    c: Float,
    acc1: Float,
    acc2: Float,
    acco: GFDLMPV3TableL3xL10,
    acco_column: Int,
    VDIFFFLAG: Int,
):
    """accretion function, Lin et al. (1983)

    Args:
        v1 (Float): Input value for the terminal velocity of the first hydrometeor species.
        v2 (Float): Input value for the terminal velocity of the second hydrometeor species.
        condensate_1 (Float): Input value for the condensate amount of the first hydrometeor species.
        condensate_2 (Float): Input value for the condensate amount of the second hydrometeor species.
        density (Float): Input value for air density.
        c (Float): Input value for the accretion coefficient.
        acc1 (Float): Input value for the accretion exponent of the first hydrometeor species.
        acc2 (Float): Input value for the accretion exponent of the second hydrometeor species.
        acco (GFDLMPV3TableL3xL10): Input value for the accretion lookup table.
        acco_column (Int): Input value for the column index in the accretion lookup table.
        VDIFFFLAG (Int): Input value for the terminal-velocity difference calculation flag.
    """

    t1 = exp(1.0 / (acc1 + 3) * log(6 * condensate_1 * density))
    t2 = exp(1.0 / (acc2 + 3) * log(6 * condensate_2 * density))

    if VDIFFFLAG == 1:
        vdiff = abs(v1 - v2)
    if VDIFFFLAG == 2:
        vdiff = sqrt((1.20 * v1 - 0.95 * v2) ** 2.0 + 0.08 * v1 * v2)
    if VDIFFFLAG == 3:
        vdiff = sqrt((1.00 * v1 - 1.00 * v2) ** 2.0 + 0.04 * v1 * v2)

    accretion = c * vdiff / density

    tmp = 0.0
    i = 0
    while i <= 2:
        tmp = tmp + acco.A[i, acco_column] * exp((5 + acc1 - i) * log(t1)) * exp((acc2 + i) * log(t2))
        i += 1

    return accretion * tmp


@function
def calc_effective_diameter(
    condensate: Float,
    density: Float,
    mu: Float,
    eda: Float64,
    edb: Float64,
):
    """Calculate mass-weighted effective diameter from condensate and particle-distribution parameters.

    Args:
        condensate (Float): Input value for hydrometeor condensate amount.
        density (Float): Input value for air density.
        mu (Float): Input value for particle-size distribution shape parameter.
        eda (Float64): Input value for effective-diameter numerator coefficient.
        edb (Float64): Input value for effective-diameter denominator coefficient.
    """

    return eda / edb * exp(1.0 / (mu + 3) * log(6 * density * condensate))


@function
def calc_mass_weighted_terminal_velocity(
    condensate: Float,
    density: Float,
    mu: Float,
    tva: Float64,
    tvb: Float64,
    blin: Float,
):
    """Calculate mass-weighted terminal velocity from condensate and fall-speed parameters.

    Args:
        condensate (Float): Input value for hydrometeor condensate amount.
        density (Float): Input value for air density.
        mu (Float): Input value for particle-size distribution shape parameter.
        tva (Float64): Input value for terminal-velocity numerator coefficient.
        tvb (Float64): Input value for terminal-velocity denominator coefficient.
        blin (Float): Input value for fall-speed exponent.
    """

    return tva / tvb * exp(blin / (mu + 3) * log(6 * density * condensate))


@function
def calc_mhc_lhc(
    t: Float64,
    vapor: Float,
    ice: Float,
    liquid: Float,
    graupel: Float,
    rain: Float,
    snow: Float,
    # constants
    C1_VAP: Float64,
    C1_LIQ: Float64,
    C1_ICE: Float64,
    D1_ICE: Float64,
    D1_VAP: Float64,
    LI00: Float64,
    LI20: Float64,
    LV00: Float64,
    T_WFR: Float,
):
    """Calculate moist heat capacities and latent heat coefficients at 0 C - function form

    Args:
        t (Float64): Input value for air temperature.
        vapor (Float): Input value for water-vapor mixing ratio.
        ice (Float): Input value for cloud-ice mixing ratio.
        liquid (Float): Input value for cloud-liquid mixing ratio.
        graupel (Float): Input value for graupel mixing ratio.
        rain (Float): Input value for rain mixing ratio.
        snow (Float): Input value for snow mixing ratio.
        C1_VAP (Float64)
        C1_LIQ (Float64)
        C1_ICE (Float64)
        D1_ICE (Float64)
        D1_VAP (Float64)
        LI00 (Float64)
        LI20 (Float64)
        LV00 (Float64)
        T_WFR (Float)

    Returns:
        total_liquid (Float): total liquid water content (liquid + rain)
        total_solid (Float): total solid water content (ice + snow + graupel)
        cvm (Float64): moist heat capacity
        total_energy (Float64)
        lcpk (Float64): latent heat coefficient for liquid
        icpk (Float64): latent heat coefficient for ice
        tcpk (Float64): combined ice + vapor latent heat coefficient
        tcp3 (Float64): combined ice + liquid latent heat coefficient
    """
    # ensure 64 bit
    cvm: float64 = 0.0
    total_energy: float64 = 0.0

    total_liquid = liquid + rain
    total_solid = ice + snow + graupel
    cvm = moist_heat_capacity_3(vapor, total_liquid, total_solid, C1_VAP, C1_LIQ, C1_ICE)
    total_energy = cvm * t + LV00 * vapor - LI00 * total_solid
    lcpk = float32((LV00 + D1_VAP * t) / cvm)
    icpk = float32((LI00 + D1_ICE * t) / cvm)
    tcpk = float32((LI20 + (D1_VAP + D1_ICE) * t) / cvm)
    tcp3 = float32(lcpk + icpk * min(1.0, max(TICE - t, 0.0) / (TICE - T_WFR)))

    return total_liquid, total_solid, cvm, total_energy, lcpk, icpk, tcpk, tcp3


def calc_mhc_lhc_wrapper(
    t: FloatField64,
    vapor: FloatField,
    ice: FloatField,
    liquid: FloatField,
    graupel: FloatField,
    rain: FloatField,
    snow: FloatField,
    total_liquid: FloatField,
    total_solid: FloatField,
    cvm: FloatField64,
    total_energy: FloatField64,
    lcpk: FloatField,
    icpk: FloatField,
    tcpk: FloatField,
    tcp3: FloatField,
):
    """Calculate moist heat capacities and latent heat coefficients at 0 C - stencil form

    Args:
        t (FloatField64): Input field for air temperature.
        vapor (FloatField): Input field for water-vapor mixing ratio.
        ice (FloatField): Input field for cloud-ice mixing ratio.
        liquid (FloatField): Input field for cloud-liquid mixing ratio.
        graupel (FloatField): Input field for graupel mixing ratio.
        rain (FloatField): Input field for rain mixing ratio.
        snow (FloatField): Input field for snow mixing ratio.
        total_liquid (FloatField)
        total_solid (FloatField)
        cvm (FloatField64): Output field for moist-air heat capacity.
        total_energy (FloatField64)
        lcpk (FloatField): Output field for liquid latent-heat coefficient.
        icpk (FloatField): Output field for ice latent-heat coefficient.
        tcpk (FloatField): Output field for temperature-dependent phase-change coefficient.
        tcp3 (FloatField): Output field for third temperature coefficient.
    """
    from __externals__ import C1_ICE, C1_LIQ, C1_VAP, D1_ICE, D1_VAP, LI00, LI20, LV00, T_WFR

    with computation(PARALLEL), interval(...):
        total_liquid, total_solid, cvm, total_energy, lcpk, icpk, tcpk, tcp3 = calc_mhc_lhc(
            t=t,
            vapor=vapor,
            ice=ice,
            liquid=liquid,
            graupel=graupel,
            rain=rain,
            snow=snow,
            C1_VAP=C1_VAP,
            C1_LIQ=C1_LIQ,
            C1_ICE=C1_ICE,
            D1_ICE=D1_ICE,
            D1_VAP=D1_VAP,
            LI00=LI00,
            LI20=LI20,
            LV00=LV00,
            T_WFR=T_WFR,
        )


@function
def calc_optical_extinction(
    condensate: Float,
    density: Float,
    mu: Float,
    oea: Float64,
    oeb: Float64,
):
    """Calculate the optical-extinction moment for a hydrometeor size distribution.

    Args:
        condensate (Float): Input value for hydrometeor condensate amount.
        density (Float): Input value for air density.
        mu (Float): Input value for particle-size distribution shape parameter.
        oea (Float64): Input value for optical-extinction numerator coefficient.
        oeb (Float64): Input value for optical-extinction denominator coefficient.
    """

    return oea / oeb * exp((mu + 2) / (mu + 3) * log(6 * density * condensate))


@function
def calc_particle_concentration(
    condensate: Float,
    density: Float,
    mu: Float,
    pca: Float64,
    pcb: Float64,
):
    """Calculate particle number concentration from condensate and distribution parameters.

    Args:
        condensate (Float): Input value for hydrometeor condensate amount.
        density (Float): Input value for air density.
        mu (Float): Input value for particle-size distribution shape parameter.
        pca (Float64): Input value for particle-concentration numerator coefficient.
        pcb (Float64): Input value for particle-concentration denominator coefficient.
    """

    return pca / pcb * exp(mu / (mu + 3) * log(6 * density * condensate))


@function
def calc_reflectivity_factor(
    condensate: Float,
    density: Float,
    mu: Float,
    rra: Float64,
    rrb: Float64,
):
    """Calculate the radar-reflectivity moment for a hydrometeor size distribution.

    Args:
        condensate (Float): Input value for hydrometeor condensate amount.
        density (Float): Input value for air density.
        mu (Float): Input value for particle-size distribution shape parameter.
        rra (Float64): Input value for reflectivity numerator coefficient.
        rrb (Float64): Input value for reflectivity denominator coefficient.
    """

    return rra / rrb * exp((mu + 6) / (mu + 3) * log(6 * density * condensate))


def linear_prof(
    precipitate: FloatField,
    dm: FloatField,
    h_var: FloatField,
):
    """vertical subgrid variability used for cloud ice and cloud water autoconversion
    edges: qe == qbar + / - dm

    Args:
        precipitate (FloatField)
        dm (FloatField): Output field for tendency of m.
        h_var (FloatField): Input field for horizontal moisture variance.
    """
    from __externals__ import Z_SLOPE

    with computation(FORWARD), interval(1, None):
        if Z_SLOPE:
            dprecipitate = 0.5 * (precipitate - precipitate[0, 0, -1])

    with computation(FORWARD), interval(0, 1):
        if Z_SLOPE:
            dm = 0.0

    with computation(FORWARD), interval(1, -1):
        if Z_SLOPE:
            # use twice the strength of the positive definiteness limiter (Lin et al. 1994)
            dm = 0.5 * min(abs(dprecipitate + dprecipitate[0, 0, 1]), 0.5 * precipitate)
            if dprecipitate * dprecipitate[0, 0, 1] <= 0.0:
                if dprecipitate > 0.0:
                    dm = min(dm, min(dprecipitate, -dprecipitate[0, 0, 1]))
                else:
                    dm = 0.0

    with computation(FORWARD), interval(-1, None):
        if Z_SLOPE:
            dm = 0.0

    with computation(FORWARD), interval(...):
        if Z_SLOPE:
            # impose a presumed background horizontal variability that is proportional to the value itself
            dm = max(dm, max(0.0, h_var * precipitate))

    with computation(FORWARD), interval(...):
        if not Z_SLOPE:
            dm = max(0.0, h_var * precipitate)


@function
def moist_heat_capacity_3(vapor: Float, total_liquid: Float, total_solid: Float, C1_VAP: Float64, C1_LIQ: Float64, C1_ICE: Float64):
    """moist heat capacity, three input variables

    Args:
        vapor (Float): Input value for water-vapor mixing ratio.
        total_liquid (Float): Input value for total liquid water content (liquid + rain).
        total_solid (Float): Input value for total solid water content (ice + snow + graupel).
        C1_VAP (Float64)
        C1_LIQ (Float64)
        C1_ICE (Float64)
    """
    return float64(ONE_R8 + vapor * C1_VAP + total_liquid * C1_LIQ + total_solid * C1_ICE)


@function
def moist_heat_capacity_4(dry: Float64, vapor: Float, total_liquid: Float, total_solid: Float, C1_VAP: Float64, C1_LIQ: Float64, C1_ICE: Float64):
    """moist heat capacity, four input variables

    Args:
        dry (Float64): Input value for tendency of dry air.
        vapor (Float): Input value for water-vapor mixing ratio.
        total_liquid (Float): Input value for total liquid water content (liquid + rain).
        total_solid (Float): Input value for total solid water content (ice + snow + graupel).
        C1_VAP (Float64)
        C1_LIQ (Float64)
        C1_ICE (Float64)
    """
    return float64(dry + vapor * C1_VAP + total_liquid * C1_LIQ + total_solid * C1_ICE)


@function
def moist_heat_capacity_6(vapor: Float, ice: Float, liquid: Float, graupel: Float, rain: Float, snow: Float, C1_VAP: Float64, C1_LIQ: Float64, C1_ICE: Float64):
    """moist heat capacity, six input variables

    Args:
        vapor (Float): Input value for water-vapor mixing ratio.
        ice (Float): Input value for cloud-ice mixing ratio.
        liquid (Float): Input value for cloud-liquid mixing ratio.
        graupel (Float): Input value for graupel mixing ratio.
        rain (Float): Input value for rain mixing ratio.
        snow (Float): Input value for snow mixing ratio.
        C1_VAP (Float64)
        C1_LIQ (Float64)
        C1_ICE (Float64)
    """
    total_liquid = liquid + rain
    total_solid = ice + snow + graupel
    return moist_heat_capacity_3(vapor, total_liquid, total_solid, C1_VAP, C1_LIQ, C1_ICE)


@function
def moist_total_energy(t, vapor, liquid, rain, ice, snow, graupel, dp, C_AIR: Float, C1_VAP: Float64, C1_LIQ: Float64, C1_ICE: Float64, moist_q: Bool = False):
    """Calculate pressure-weighted moist thermal and latent energy for the model state.

    Args:
        t (object): Input value for air temperature.
        vapor (object): Input value for water-vapor mixing ratio.
        liquid (object): Input value for cloud-liquid mixing ratio.
        rain (object): Input value for rain mixing ratio.
        ice (object): Input value for cloud-ice mixing ratio.
        snow (object): Input value for snow mixing ratio.
        graupel (object): Input value for graupel mixing ratio.
        dp (object): Input value for pressure thickness.
        C_AIR (Float)
        C1_VAP (Float64)
        C1_LIQ (Float64)
        C1_ICE (Float64)
        moist_q (Bool): Input value for moist-specific heat-capacity option.
    """

    total_liquid = liquid + rain
    total_solid = ice + snow + graupel
    total_condensates = total_liquid + total_solid
    con_r8 = float64(ONE_R8 - (vapor + total_condensates))
    if moist_q:
        cvm = moist_heat_capacity_4(con_r8, vapor, total_liquid, total_solid, C1_VAP, C1_LIQ, C1_ICE)
    else:
        cvm = moist_heat_capacity_3(vapor, total_liquid, total_solid, C1_VAP, C1_LIQ, C1_ICE)
    return float64(RGRAV * cvm * C_AIR * t * dp)


@function
def new_ice_condensate(
    t: Float,
    liquid: Float,
    ice: Float,
    convection_fraction: Float,
    surface_type: Float,
):
    """Calculate liquid condensate that must freeze to match the diagnosed ice fraction.

    Args:
        t (Float): Input value for air temperature.
        liquid (Float): Input value for cloud-liquid mixing ratio.
        ice (Float): Input value for cloud-ice mixing ratio.
        convection_fraction (Float): Input value for convective fraction.
        surface_type (Float)
    """

    ifrac = ice_fraction(t, convection_fraction, surface_type)
    new_ice_condensate = min(max(0.0, ifrac * (liquid + ice) - ice), liquid)
    return new_ice_condensate


@function
def new_liquid_condensate(
    t: Float,
    liquid: Float,
    ice: Float,
    convection_fraction: Float,
    surface_type: Float,
):
    """Calculate ice condensate that must melt to match the diagnosed liquid fraction.

    Args:
        t (Float): Input value for air temperature.
        liquid (Float): Input value for cloud-liquid mixing ratio.
        ice (Float): Input value for cloud-ice mixing ratio.
        convection_fraction (Float): Input value for convective fraction.
        surface_type (Float)
    """

    ifrac = ice_fraction(t, convection_fraction, surface_type)
    new_liq_condensate = min(max(0.0, (1.0 - ifrac) * (liquid + ice) - liquid), ice)
    return new_liq_condensate


def p_bigg(
    t: FloatField64,
    dry_dp: FloatField,
    density: FloatField,
    vapor: FloatField,
    ice: FloatField,
    liquid: FloatField,
    graupel: FloatField,
    rain: FloatField,
    snow: FloatField,
    cloud_fraction: FloatField,
    ccn: FloatField,
    cvm: FloatField64,
    icpk: FloatField,
    lcpk: FloatField,
    tcpk: FloatField,
    tcp3: FloatField,
    total_energy: FloatField64,
    mppfw: FloatFieldIJ,
):
    """Bigg freezing mechanism, Bigg (1953)

    Args:
        t (FloatField64): Input/output field for air temperature.
        dry_dp (FloatField): Input field for dry-air pressure thickness.
        density (FloatField): Input field for air density.
        vapor (FloatField): Input/output field for water-vapor mixing ratio.
        ice (FloatField): Input/output field for cloud-ice mixing ratio.
        liquid (FloatField): Input/output field for cloud-liquid mixing ratio.
        graupel (FloatField): Input/output field for graupel mixing ratio.
        rain (FloatField): Input/output field for rain mixing ratio.
        snow (FloatField): Input/output field for snow mixing ratio.
        cloud_fraction (FloatField)
        ccn (FloatField): Output field for cloud-condensation-nuclei concentration.
        cvm (FloatField64): Output field for moist-air heat capacity.
        icpk (FloatField): Input/output field for ice latent-heat coefficient.
        lcpk (FloatField): Output field for liquid latent-heat coefficient.
        tcpk (FloatField): Output field for temperature-dependent phase-change coefficient.
        tcp3 (FloatField): Output field for third temperature coefficient.
        total_energy (FloatField64)
        mppfw (FloatFieldIJ)
    """
    from __externals__ import C1_ICE, C1_LIQ, C1_VAP, CONV_FACTOR, D1_ICE, D1_VAP, DO_BIGG, DO_PSD_WATER_NUM, DT, LI00, LI20, LV00, MUW, PCAW, PCBW, T_WFR

    with computation(FORWARD), interval(...):
        if DO_BIGG:
            tc = float32(TICE - t)

            if tc > 0 and liquid > QCMIN:
                if DO_PSD_WATER_NUM:
                    ccn = calc_particle_concentration(liquid, density, MUW, PCAW, PCBW)
                    ccn = ccn / density

                # Homogeneous freezing limit applied here
                if tc >= 40.0:
                    # Colder than -40C: ALL cloud liquid freezes instantaneously.
                    sink = liquid
                else:
                    # Warmer than -40C: Calculate probabilistic Bigg freezing normally
                    sink = 100.0 / (RHOW * ccn) * DT * (exp(0.66 * tc) - 1.0) * liquid**2

                sink = min(liquid, min(sink, tc / icpk))
                mppfw = mppfw + sink * dry_dp * CONV_FACTOR

                t, vapor, ice, liquid, graupel, rain, snow, cloud_fraction, cvm, total_energy, lcpk, icpk, tcpk, tcp3 = update_hydrometeors_and_temperature(
                    cloud_fraction=cloud_fraction,
                    vapor=vapor,
                    ice=ice,
                    liquid=liquid,
                    graupel=graupel,
                    rain=rain,
                    snow=snow,
                    dvapor=0.0,
                    dice=sink,
                    dliquid=-sink,
                    dgraupel=0.0,
                    drain=0.0,
                    dsnow=0.0,
                    t=t,
                    total_energy=total_energy,
                    D1_VAP=D1_VAP,
                    D1_ICE=D1_ICE,
                    LI00=LI00,
                    LI20=LI20,
                    LV00=LV00,
                    T_WFR=T_WFR,
                    C1_VAP=C1_VAP,
                    C1_LIQ=C1_LIQ,
                    C1_ICE=C1_ICE,
                )


def p_complete_freezing(
    t: FloatField64,
    dry_dp: FloatField,
    vapor: FloatField,
    ice: FloatField,
    liquid: FloatField,
    graupel: FloatField,
    rain: FloatField,
    snow: FloatField,
    cloud_fraction: FloatField,
    cvm: FloatField64,
    icpk: FloatField,
    lcpk: FloatField,
    tcpk: FloatField,
    tcp3: FloatField,
    total_energy: FloatField64,
    mppfw: FloatFieldIJ,
):
    """enforce complete freezing below t_wfr, Lin et al. (1983)

    Args:
        t (FloatField64): Input/output field for air temperature.
        dry_dp (FloatField): Input field for dry-air pressure thickness.
        vapor (FloatField): Input/output field for water-vapor mixing ratio.
        ice (FloatField): Input/output field for cloud-ice mixing ratio.
        liquid (FloatField): Input/output field for cloud-liquid mixing ratio.
        graupel (FloatField): Input/output field for graupel mixing ratio.
        rain (FloatField): Input/output field for rain mixing ratio.
        snow (FloatField): Input/output field for snow mixing ratio.
        cloud_fraction (FloatField)
        cvm (FloatField64): Output field for moist-air heat capacity.
        icpk (FloatField): Input/output field for ice latent-heat coefficient.
        lcpk (FloatField): Output field for liquid latent-heat coefficient.
        tcpk (FloatField): Output field for temperature-dependent phase-change coefficient.
        tcp3 (FloatField): Output field for third temperature coefficient.
        total_energy (FloatField64)
        mppfw (FloatFieldIJ)
    """
    from __externals__ import C1_ICE, C1_LIQ, C1_VAP, CONV_FACTOR, D1_ICE, D1_VAP, LI00, LI20, LV00, T_WFR

    with computation(FORWARD), interval(...):
        tc = float32(T_WFR - t)

        if tc > 0.0 and liquid > QCMIN:
            sink = liquid * tc / DT_FR
            sink = min(liquid, min(sink, tc / icpk))
            mppfw = mppfw + sink * dry_dp * CONV_FACTOR

            t, vapor, ice, liquid, graupel, rain, snow, cloud_fraction, cvm, total_energy, lcpk, icpk, tcpk, tcp3 = update_hydrometeors_and_temperature(
                cloud_fraction=cloud_fraction,
                vapor=vapor,
                ice=ice,
                liquid=liquid,
                graupel=graupel,
                rain=rain,
                snow=snow,
                dvapor=0.0,
                dice=sink,
                dliquid=-sink,
                dgraupel=0.0,
                drain=0.0,
                dsnow=0.0,
                t=t,
                total_energy=total_energy,
                D1_VAP=D1_VAP,
                D1_ICE=D1_ICE,
                LI00=LI00,
                LI20=LI20,
                LV00=LV00,
                T_WFR=T_WFR,
                C1_VAP=C1_VAP,
                C1_LIQ=C1_LIQ,
                C1_ICE=C1_ICE,
            )


def p_graupel_deposition_and_sublimation(
    t: FloatField64,
    dry_dp: FloatField,
    density: FloatField,
    density_factor: FloatField,
    vapor: FloatField,
    ice: FloatField,
    liquid: FloatField,
    graupel: FloatField,
    rain: FloatField,
    snow: FloatField,
    cloud_fraction: FloatField,
    cvm: FloatField64,
    icpk: FloatField,
    lcpk: FloatField,
    tcpk: FloatField,
    tcp3: FloatField,
    total_energy: FloatField64,
    mppdg: FloatFieldIJ,
    mppsg: FloatFieldIJ,
    # tables
    CGSUB: GFDLMPV3TableL5,
    table_2: GFDLMPV3SaturationTable,
    dtable_2: GFDLMPV3SaturationTable,
):
    """graupel deposition and sublimation, Lin et al. (1983)

    Args:
        t (FloatField64): Input/output field for air temperature.
        dry_dp (FloatField): Input field for dry-air pressure thickness.
        density (FloatField): Input field for air density.
        density_factor (FloatField): Input field for air-density correction factor.
        vapor (FloatField): Input/output field for water-vapor mixing ratio.
        ice (FloatField): Input/output field for cloud-ice mixing ratio.
        liquid (FloatField): Input/output field for cloud-liquid mixing ratio.
        graupel (FloatField): Input/output field for graupel mixing ratio.
        rain (FloatField): Input/output field for rain mixing ratio.
        snow (FloatField): Input/output field for snow mixing ratio.
        cloud_fraction (FloatField)
        cvm (FloatField64): Input/output field for moist-air heat capacity.
        icpk (FloatField): Output field for ice latent-heat coefficient.
        lcpk (FloatField): Output field for liquid latent-heat coefficient.
        tcpk (FloatField): Input/output field for temperature-dependent phase-change coefficient.
        tcp3 (FloatField): Output field for third temperature coefficient.
        total_energy (FloatField64)
        mppdg (FloatFieldIJ)
        mppsg (FloatFieldIJ)
        CGSUB (GFDLMPV3TableL5)
        table_2 (GFDLMPV3SaturationTable): Input lookup table for saturation-table values.
        dtable_2 (GFDLMPV3SaturationTable): Input lookup table for saturation-table difference values.
    """
    from __externals__ import BLING, BLINH, C1_ICE, C1_LIQ, C1_VAP, CONV_FACTOR, D1_ICE, D1_VAP, DO_HAIL, DT, GS_FAC, LI00, LI20, LV00, MUG, MUH, T_SUB, T_WFR

    with computation(FORWARD), interval(...):
        if graupel > QPMIN:
            t_in = float32(t)
            ice_saturation_humidity, dice_saturation_humidity = saturation_specific_humidity(t_in, density, table_2, dtable_2)
            graupel_x_density = graupel * density
            t_squared = float32(t * t)
            dq = ice_saturation_humidity - vapor
            if DO_HAIL:
                pgsub = p_sublimation(
                    t_squared,
                    dq,
                    graupel_x_density,
                    ice_saturation_humidity,
                    density,
                    density_factor,
                    BLINH,
                    MUH,
                    tcpk,
                    cvm,
                    CGSUB,
                )
            else:
                pgsub = p_sublimation(
                    t_squared,
                    dq,
                    graupel_x_density,
                    ice_saturation_humidity,
                    density,
                    density_factor,
                    BLING,
                    MUG,
                    tcpk,
                    cvm,
                    CGSUB,
                )

            pgsub = DT * pgsub
            dq = dq / (1.0 + tcpk * dice_saturation_humidity)
            if pgsub > 0.0:
                sink = float32(min(pgsub * min(1.0, max(t - T_SUB, 0.0) * GS_FAC), graupel))
                mppsg = mppsg + sink * dry_dp * CONV_FACTOR
            else:
                sink = 0.0
                if t <= TICE:
                    sink = float32(max(pgsub, max(dq, (t - TICE) / tcpk)))
                mppdg = mppdg - sink * dry_dp * CONV_FACTOR

            t, vapor, ice, liquid, graupel, rain, snow, cloud_fraction, cvm, total_energy, lcpk, icpk, tcpk, tcp3 = update_hydrometeors_and_temperature(
                cloud_fraction=cloud_fraction,
                vapor=vapor,
                ice=ice,
                liquid=liquid,
                graupel=graupel,
                rain=rain,
                snow=snow,
                dvapor=sink,
                dice=0.0,
                dliquid=0.0,
                dgraupel=-sink,
                drain=0.0,
                dsnow=0.0,
                t=t,
                total_energy=total_energy,
                D1_VAP=D1_VAP,
                D1_ICE=D1_ICE,
                LI00=LI00,
                LI20=LI20,
                LV00=LV00,
                T_WFR=T_WFR,
                C1_VAP=C1_VAP,
                C1_LIQ=C1_LIQ,
                C1_ICE=C1_ICE,
            )


def p_ice_deposition_and_sublimation(
    t: FloatField64,
    dry_dp: FloatField,
    density: FloatField,
    vapor: FloatField,
    ice: FloatField,
    liquid: FloatField,
    graupel: FloatField,
    rain: FloatField,
    snow: FloatField,
    cloud_fraction: FloatField,
    cin: FloatField,
    rsubl: FloatField,
    cvm: FloatField64,
    icpk: FloatField,
    lcpk: FloatField,
    tcpk: FloatField,
    tcp3: FloatField,
    total_energy: FloatField64,
    one_minus_sigma: FloatFieldIJ,
    mppdi: FloatFieldIJ,
    mppsi: FloatFieldIJ,
    # tables
    table_2: GFDLMPV3SaturationTable,
    dtable_2: GFDLMPV3SaturationTable,
):
    """cloud ice deposition and sublimation, Hong et al. (2004)

    Args:
        t (FloatField64): Input/output field for air temperature.
        dry_dp (FloatField): Input field for dry-air pressure thickness.
        density (FloatField): Input field for air density.
        vapor (FloatField): Input/output field for water-vapor mixing ratio.
        ice (FloatField): Input/output field for cloud-ice mixing ratio.
        liquid (FloatField): Input/output field for cloud-liquid mixing ratio.
        graupel (FloatField): Input/output field for graupel mixing ratio.
        rain (FloatField): Input/output field for rain mixing ratio.
        snow (FloatField): Input/output field for snow mixing ratio.
        cloud_fraction (FloatField)
        cin (FloatField): Output field for ice-nuclei concentration.
        rsubl (FloatField)
        cvm (FloatField64): Input/output field for moist-air heat capacity.
        icpk (FloatField): Output field for ice latent-heat coefficient.
        lcpk (FloatField): Output field for liquid latent-heat coefficient.
        tcpk (FloatField): Input/output field for temperature-dependent phase-change coefficient.
        tcp3 (FloatField): Output field for third temperature coefficient.
        total_energy (FloatField64)
        one_minus_sigma (FloatFieldIJ): Input field for scale-dependence factor.
        mppdi (FloatFieldIJ)
        mppsi (FloatFieldIJ)
        table_2 (GFDLMPV3SaturationTable): Input lookup table for saturation-table values.
        dtable_2 (GFDLMPV3SaturationTable): Input lookup table for saturation-table difference values.
    """
    from __externals__ import (
        C1_ICE,
        C1_LIQ,
        C1_VAP,
        CONV_FACTOR,
        D1_ICE,
        D1_VAP,
        DO_PSD_ICE_NUM,
        DT,
        IGFLAG,
        INFLAG,
        IS_FAC,
        LI00,
        LI20,
        LV00,
        MUI,
        PCAI,
        PCBI,
        PROG_CIN,
        QI_LIM,
        T_SUB,
        T_WFR,
    )

    with computation(FORWARD), interval(...):
        if t < TICE:
            pidep = 0.0
            t_in = float32(t)
            ice_saturation_humidity, dice_saturation_humidity = saturation_specific_humidity(t_in, density, table_2, dtable_2)
            dq = vapor - ice_saturation_humidity
            tmp = min(ice, dq / (1.0 + tcpk * dice_saturation_humidity))

            # Ice Crystal Concentration (cin) Evaluation
            if ice > QCMIN:
                if DO_PSD_ICE_NUM:
                    cin = calc_particle_concentration(ice, density, MUI, PCAI, PCBI)
                    cin = cin / density
                elif not PROG_CIN:
                    if INFLAG == 1:
                        # Uses ice mass relationship
                        cin = 5.38e7 * (ice * density) ** 0.75
                    if INFLAG == 2:
                        # Uses temperature dependence (Fletcher-type curve)
                        cin = float32(60.8101 * exp(0.262 * (TICE - t)))
                    if INFLAG == 3:
                        # Uses ice supersaturation dependence
                        cin = 527.819 * exp(12.96 * (vapor / ice_saturation_humidity - 1.0))
                    if INFLAG == 4:
                        # Steeper temperature dependence
                        cin = float32(5.0 * exp(0.304 * (TICE - t)))
                    if INFLAG == 5:
                        # Very steep temperature dependence (Meyers-type approximation)
                        cin = float32(0.01 * exp(0.5 * (TICE - t)))
                pidep = float32(
                    DT * dq * 4.0 * 11.9 * sqrt(ice * density * cin) / (ice_saturation_humidity * density * (tcpk * cvm) ** 2 / (TCOND * RVGAS * t**2) + 1.0 / VDIFU)
                )

            # Deposition vs Sublimation Branching
            if dq > 0.0:
                # Ice Vapor Deposition (Growth Phase)
                tc = float32(TICE - t)
                ice_gen = 4.808e-7 * exp(0.133 * tc)
                ramp_factor = min(QI_LIM, 0.1 * tc) / density
                if IGFLAG == 1:
                    qi_crt = ice_gen / density
                if IGFLAG == 2:
                    qi_crt = ice_gen * ramp_factor
                if IGFLAG == 3:
                    qi_crt = 1.82e-6 * ramp_factor
                if IGFLAG == 4:
                    qi_crt = max(ice_gen, 1.82e-6) * ramp_factor
                sink = min(tmp, min(max(qi_crt - ice, pidep), tc / tcpk))
                mppdi = mppdi + sink * dry_dp * CONV_FACTOR
            else:
                pidep = float32(pidep * min(1.0, max(t - T_SUB, 0.0) * IS_FAC))
                sink = max(pidep, max(tmp, -ice))
                sink = sink * one_minus_sigma  # resolution dependent subl 0:1 coarse:fine
                mppsi = mppsi - sink * dry_dp * CONV_FACTOR
                # 3D ice sublimation export
                rsubl = rsubl - sink * dry_dp * CONV_FACTOR

            t, vapor, ice, liquid, graupel, rain, snow, cloud_fraction, cvm, total_energy, lcpk, icpk, tcpk, tcp3 = update_hydrometeors_and_temperature(
                cloud_fraction=cloud_fraction,
                vapor=vapor,
                ice=ice,
                liquid=liquid,
                graupel=graupel,
                rain=rain,
                snow=snow,
                dvapor=-sink,
                dice=sink,
                dliquid=0.0,
                dgraupel=0.0,
                drain=0.0,
                dsnow=0.0,
                t=t,
                total_energy=total_energy,
                D1_VAP=D1_VAP,
                D1_ICE=D1_ICE,
                LI00=LI00,
                LI20=LI20,
                LV00=LV00,
                T_WFR=T_WFR,
                C1_VAP=C1_VAP,
                C1_LIQ=C1_LIQ,
                C1_ICE=C1_ICE,
            )


@function
def p_melt(
    t: Float,
    dcondensate: Float,
    condensate_x_density: Float,
    pxacw: Float,
    pxacr: Float,
    density: Float,
    density_factor: Float,
    blin: Float,
    mu: Float,
    lcpk: Float,
    icpk: Float,
    cvm: Float64,
    c: GFDLMPV3TableL4,
):
    """Evaluate the MP3 melting tendency using thermodynamic and particle-size lookup terms.

    Args:
        t (Float): Input value for air temperature.
        dcondensate (Float): Input value for tendency of hydrometeor condensate amount.
        condensate_x_density (Float)
        pxacw (Float)
        pxacr (Float)
        density (Float): Input value for air density.
        density_factor (Float): Input value for air-density correction factor.
        blin (Float): Input value for fall-speed exponent.
        mu (Float): Input value for particle-size distribution shape parameter.
        lcpk (Float): Input value for liquid latent-heat coefficient.
        icpk (Float): Input value for ice latent-heat coefficient.
        cvm (Float64): Input value for moist-air heat capacity.
        c (GFDLMPV3TableL4)
    """

    return float32(
        (c.A[0] / (icpk * cvm) * t / density - c.A[1] * lcpk / icpk * dcondensate)
        * exp((1 + mu) / (mu + 3) * log(6 * condensate_x_density))
        * vent_coeff(condensate_x_density, c.A[2], c.A[3], density_factor, blin, mu)
        + C_LIQ / (icpk * cvm) * t * (pxacw + pxacr)
    )


def p_snow_deposition_and_sublimation(
    t: FloatField64,
    dry_dp: FloatField,
    density: FloatField,
    density_factor: FloatField,
    vapor: FloatField,
    ice: FloatField,
    liquid: FloatField,
    graupel: FloatField,
    rain: FloatField,
    snow: FloatField,
    cloud_fraction: FloatField,
    cvm: FloatField64,
    icpk: FloatField,
    lcpk: FloatField,
    tcpk: FloatField,
    tcp3: FloatField,
    total_energy: FloatField64,
    mppds: FloatFieldIJ,
    mppss: FloatFieldIJ,
    # tables
    CSSUB: GFDLMPV3TableL5,
    table_2: GFDLMPV3SaturationTable,
    dtable_2: GFDLMPV3SaturationTable,
):
    """snow deposition and sublimation, Lin et al. (1983)

    Args:
        t (FloatField64): Input/output field for air temperature.
        dry_dp (FloatField): Input field for dry-air pressure thickness.
        density (FloatField): Input field for air density.
        density_factor (FloatField): Input field for air-density correction factor.
        vapor (FloatField): Input/output field for water-vapor mixing ratio.
        ice (FloatField): Input/output field for cloud-ice mixing ratio.
        liquid (FloatField): Input/output field for cloud-liquid mixing ratio.
        graupel (FloatField): Input/output field for graupel mixing ratio.
        rain (FloatField): Input/output field for rain mixing ratio.
        snow (FloatField): Input/output field for snow mixing ratio.
        cloud_fraction (FloatField)
        cvm (FloatField64): Input/output field for moist-air heat capacity.
        icpk (FloatField): Output field for ice latent-heat coefficient.
        lcpk (FloatField): Output field for liquid latent-heat coefficient.
        tcpk (FloatField): Input/output field for temperature-dependent phase-change coefficient.
        tcp3 (FloatField): Output field for third temperature coefficient.
        total_energy (FloatField64)
        mppds (FloatFieldIJ)
        mppss (FloatFieldIJ)
        CSSUB (GFDLMPV3TableL5)
        table_2 (GFDLMPV3SaturationTable): Input lookup table for saturation-table values.
        dtable_2 (GFDLMPV3SaturationTable): Input lookup table for saturation-table difference values.
    """
    from __externals__ import BLINS, C1_ICE, C1_LIQ, C1_VAP, CONV_FACTOR, D1_ICE, D1_VAP, DT, LI00, LI20, LV00, MUS, SS_FAC, T_SUB, T_WFR

    with computation(FORWARD), interval(...):
        if snow > QPMIN:
            t_in = float32(t)
            ice_saturation_humidity, dice_saturation_humidity = saturation_specific_humidity(t_in, density, table_2, dtable_2)
            snow_x_density = snow * density
            t_squared = float32(t * t)
            dq = ice_saturation_humidity - vapor
            pssub = p_sublimation(
                t_squared,
                dq,
                snow_x_density,
                ice_saturation_humidity,
                density,
                density_factor,
                BLINS,
                MUS,
                tcpk,
                cvm,
                CSSUB,
            )
            pssub = DT * pssub
            dq = dq / (1.0 + tcpk * dice_saturation_humidity)
            if pssub > 0.0:
                sink = float32(min(pssub * min(1.0, max(t - T_SUB, 0.0) * SS_FAC), snow))
                mppss = mppss + sink * dry_dp * CONV_FACTOR
            else:
                sink = 0.0
                if t <= TICE:
                    sink = float32(max(pssub, max(dq, (t - TICE) / tcpk)))
                mppds = mppds - sink * dry_dp * CONV_FACTOR

            t, vapor, ice, liquid, graupel, rain, snow, cloud_fraction, cvm, total_energy, lcpk, icpk, tcpk, tcp3 = update_hydrometeors_and_temperature(
                cloud_fraction=cloud_fraction,
                vapor=vapor,
                ice=ice,
                liquid=liquid,
                graupel=graupel,
                rain=rain,
                snow=snow,
                dvapor=sink,
                dice=0.0,
                dliquid=0.0,
                dgraupel=0.0,
                drain=0.0,
                dsnow=-sink,
                t=t,
                total_energy=total_energy,
                D1_VAP=D1_VAP,
                D1_ICE=D1_ICE,
                LI00=LI00,
                LI20=LI20,
                LV00=LV00,
                T_WFR=T_WFR,
                C1_VAP=C1_VAP,
                C1_LIQ=C1_LIQ,
                C1_ICE=C1_ICE,
            )


@function
def p_sublimation(
    t_squared: Float,
    dcondensate: Float,
    condensate_x_density: Float,
    saturation_specific_humidity: Float,
    density: Float,
    density_factor: Float,
    blin: Float,
    mu: Float,
    cpk: Float,
    cvm: Float,
    c: GFDLMPV3TableL5,
):
    """sublimation or deposition function, Lin et al. (1983)

    Args:
        t_squared (Float)
        dcondensate (Float): Input value for tendency of hydrometeor condensate amount.
        condensate_x_density (Float)
        saturation_specific_humidity (Float)
        density (Float): Input value for air density.
        density_factor (Float): Input value for air-density correction factor.
        blin (Float): Input value for fall-speed exponent.
        mu (Float): Input value for particle-size distribution shape parameter.
        cpk (Float)
        cvm (Float): Input value for moist-air heat capacity.
        c (GFDLMPV3TableL5)

    Returns:
        (Float): sublimation or deposition rate
    """
    return float32(
        c.A[0]
        * t_squared
        * dcondensate
        * exp((1 + mu) / (mu + 3) * log(6 * condensate_x_density))
        * vent_coeff(condensate_x_density, c.A[1], c.A[2], density_factor, blin, mu)
        / (c.A[3] * t_squared + c.A[4] * (cpk * cvm) ** 2 * saturation_specific_humidity * density)
    )


def p_wbf(
    t: FloatField64,
    dry_dp: FloatField,
    density: FloatField,
    vapor: FloatField,
    ice: FloatField,
    liquid: FloatField,
    graupel: FloatField,
    rain: FloatField,
    snow: FloatField,
    cloud_fraction: FloatField,
    cvm: FloatField64,
    icpk: FloatField,
    lcpk: FloatField,
    tcpk: FloatField,
    tcp3: FloatField,
    total_energy: FloatField64,
    one_minus_sigma: FloatFieldIJ,
    mppfw: FloatFieldIJ,
    # tables
    table_0: GFDLMPV3SaturationTable,
    table_2: GFDLMPV3SaturationTable,
    dtable_0: GFDLMPV3SaturationTable,
    dtable_2: GFDLMPV3SaturationTable,
):
    """Wegener Bergeron Findeisen process, Storelvmo and Tan (2015)

    Args:
        t (FloatField64): Input/output field for air temperature.
        dry_dp (FloatField): Input field for dry-air pressure thickness.
        density (FloatField): Input field for air density.
        vapor (FloatField): Input/output field for water-vapor mixing ratio.
        ice (FloatField): Input/output field for cloud-ice mixing ratio.
        liquid (FloatField): Input/output field for cloud-liquid mixing ratio.
        graupel (FloatField): Input/output field for graupel mixing ratio.
        rain (FloatField): Input/output field for rain mixing ratio.
        snow (FloatField): Input/output field for snow mixing ratio.
        cloud_fraction (FloatField)
        cvm (FloatField64): Output field for moist-air heat capacity.
        icpk (FloatField): Input/output field for ice latent-heat coefficient.
        lcpk (FloatField): Output field for liquid latent-heat coefficient.
        tcpk (FloatField): Output field for temperature-dependent phase-change coefficient.
        tcp3 (FloatField): Output field for third temperature coefficient.
        total_energy (FloatField64)
        one_minus_sigma (FloatFieldIJ): Input field for scale-dependence factor.
        mppfw (FloatFieldIJ)
        table_0 (GFDLMPV3SaturationTable): Input lookup table for saturation-table values.
        table_2 (GFDLMPV3SaturationTable): Input lookup table for saturation-table values.
        dtable_0 (GFDLMPV3SaturationTable): Input lookup table for saturation-table difference values.
        dtable_2 (GFDLMPV3SaturationTable): Input lookup table for saturation-table difference values.
    """
    from __externals__ import C1_ICE, C1_LIQ, C1_VAP, CONV_FACTOR, D1_ICE, D1_VAP, DO_WBF, DT, IN_CLOUD_ICE, LI00, LI20, LV00, T_WFR, TAU_WBF

    with computation(FORWARD), interval(...):
        if DO_WBF:
            tc = float32(TICE - t)
            t_in = float32(t)
            qadum = max(cloud_fraction, CFMIN) if IN_CLOUD_ICE else 1.0
            liquid_in = liquid / qadum
            ice_in = ice / qadum
            snow_in = snow / qadum
            graupel_in = graupel / qadum
            ice_bulk_in = ice_in + snow_in + graupel_in
            sink = 0.0

            if tc >= 40.0:
                sink = liquid_in
            elif tc > 0.0:
                liquid_saturation_humidity, _ = saturation_specific_humidity(t_in, density, table_0, dtable_0)
                ice_saturation_humidity, _ = saturation_specific_humidity(t_in, density, table_2, dtable_2)
                if liquid_in > 1.0e-6 and ice_bulk_in > 1.0e-6 and vapor > ice_saturation_humidity:
                    latent_v = float32(LV00 + D1_VAP * t)
                    latent_s = float32(LI20 + (D1_VAP + D1_ICE) * t)
                    psi = float32(ice_saturation_humidity * density * RVGAS * t_in)
                    f_k = float32((latent_s / (TCOND * t_in)) * ((latent_s / (RVGAS * t_in)) - 1.0))
                    f_d = float32((RVGAS * t_in) / (VDIFU * psi))
                    explicit_wbf_rate = float32((liquid_saturation_humidity - ice_saturation_humidity) / (ice_saturation_humidity * density * (f_k + f_d)))
                    explicit_wbf_rate = float32(explicit_wbf_rate * 1.5e-3 * ice_bulk_in)
                    explicit_wbf_rate = float32(explicit_wbf_rate * (one_minus_sigma * DT / (TAU_WBF + one_minus_sigma * DT)))
                    sink = float32(explicit_wbf_rate * DT)
                    sink = min(min(sink, liquid_in), tc / icpk)

            if sink > 0.0:
                sink = sink * qadum
                mppfw = mppfw + sink * dry_dp * CONV_FACTOR

                t, vapor, ice, liquid, graupel, rain, snow, cloud_fraction, cvm, total_energy, lcpk, icpk, tcpk, tcp3 = update_hydrometeors_and_temperature(
                    cloud_fraction=cloud_fraction,
                    vapor=vapor,
                    ice=ice,
                    liquid=liquid,
                    graupel=graupel,
                    rain=rain,
                    snow=snow,
                    dvapor=0.0,
                    dice=sink,
                    dliquid=-sink,
                    dgraupel=0.0,
                    drain=0.0,
                    dsnow=0.0,
                    t=t,
                    total_energy=total_energy,
                    D1_VAP=D1_VAP,
                    D1_ICE=D1_ICE,
                    LI00=LI00,
                    LI20=LI20,
                    LV00=LV00,
                    T_WFR=T_WFR,
                    C1_VAP=C1_VAP,
                    C1_LIQ=C1_LIQ,
                    C1_ICE=C1_ICE,
                )


@function
def terminal_velocity_graupel_rain_snow(
    condensate: Float,
    density: Float,
    density_factor: Float,
    tva: Float64,
    tvb: Float64,
    blin: Float,
    mu: Float,
    v_min: Float,
    v_max: Float,
    v_fac: Float,
    const_v: Bool,
):
    """terminal velocity for rain, snow, and graupel, Lin et al. (1983) - function form

    Args:
        condensate (Float): Input value for hydrometeor condensate amount.
        density (Float): Input value for air density.
        density_factor (Float): Input value for air-density correction factor.
        tva (Float64): Input value for terminal-velocity numerator coefficient.
        tvb (Float64): Input value for terminal-velocity denominator coefficient.
        blin (Float): Input value for fall-speed exponent.
        mu (Float): Input value for particle-size distribution shape parameter.
        v_min (Float)
        v_max (Float)
        v_fac (Float)
        const_v (Bool)
    """
    if const_v:
        terminal_velocity = 0.5 * (v_min + v_max)
    else:
        if condensate < QFMIN:
            terminal_velocity = 0.0
        else:
            terminal_velocity = calc_mass_weighted_terminal_velocity(condensate, density, mu, tva, tvb, blin)
            terminal_velocity = v_fac * terminal_velocity * density_factor
            terminal_velocity = min(v_max, max(v_min, terminal_velocity))

    return terminal_velocity


def compute_terminal_velocity_graupel_rain_snow_wrapper(
    condensate: FloatField,
    density: FloatField,
    density_factor: FloatField,
    terminal_velocity: FloatField,
    tva: Float64,
    tvb: Float64,
    blin: Float,
    mu: Float,
    v_min: Float,
    v_max: Float,
    v_fac: Float,
    const_v: Bool,
):
    """terminal velocity for rain, snow, and graupel, Lin et al. (1983) - stencil form

    Args:
        condensate (FloatField): Input field for hydrometeor condensate amount.
        density (FloatField): Input field for air density.
        density_factor (FloatField): Input field for air-density correction factor.
        terminal_velocity (FloatField): Output field for hydrometeor terminal velocity.
        tva (Float64): Input value for terminal-velocity numerator coefficient.
        tvb (Float64): Input value for terminal-velocity denominator coefficient.
        blin (Float): Input value for fall-speed exponent.
        mu (Float): Input value for particle-size distribution shape parameter.
        v_min (Float)
        v_max (Float)
        v_fac (Float)
        const_v (Bool)
    """
    with computation(PARALLEL), interval(...):
        terminal_velocity = terminal_velocity_graupel_rain_snow(
            condensate,
            density,
            density_factor,
            tva,
            tvb,
            blin,
            mu,
            v_min,
            v_max,
            v_fac,
            const_v,
        )


@function
def update_hydrometeors(
    cloud_fraction: Float,
    vapor: Float,
    ice: Float,
    liquid: Float,
    graupel: Float,
    rain: Float,
    snow: Float,
    dvapor: Float,
    dice: Float,
    dliquid: Float,
    dgraupel: Float,
    drain: Float,
    dsnow: Float,
):
    """Apply hydrometeor mixing-ratio increments and adjust cloud fraction for condensate changes.

    Args:
        cloud_fraction (Float)
        vapor (Float): Input/output value for water-vapor mixing ratio.
        ice (Float): Input/output value for cloud-ice mixing ratio.
        liquid (Float): Input/output value for cloud-liquid mixing ratio.
        graupel (Float): Input/output value for graupel mixing ratio.
        rain (Float): Input/output value for rain mixing ratio.
        snow (Float): Input/output value for snow mixing ratio.
        dvapor (Float): Input value for tendency of water-vapor mixing ratio.
        dice (Float): Input value for tendency of cloud-ice mixing ratio.
        dliquid (Float): Input value for tendency of cloud-liquid mixing ratio.
        dgraupel (Float): Input value for tendency of graupel mixing ratio.
        drain (Float): Input value for tendency of rain mixing ratio.
        dsnow (Float): Input value for tendency of snow mixing ratio.
    """

    # save previous total condensate
    initial_condensate = max(liquid + ice, QCMIN)

    vapor = vapor + dvapor
    ice = ice + dice
    liquid = liquid + dliquid
    graupel = graupel + dgraupel
    rain = rain + drain
    snow = snow + dsnow

    new_condensate = max(liquid + ice, QCMIN)

    cloud_fraction = max(0.0, min(1.0, cloud_fraction * sqrt(new_condensate / initial_condensate)))

    return vapor, ice, liquid, graupel, rain, snow, cloud_fraction


@function
def update_hydrometeors_and_temperature(
    cloud_fraction: Float,
    vapor: Float,
    ice: Float,
    liquid: Float,
    graupel: Float,
    rain: Float,
    snow: Float,
    dvapor: Float,
    dice: Float,
    dliquid: Float,
    dgraupel: Float,
    drain: Float,
    dsnow: Float,
    t: Float64,
    total_energy: Float64,
    # constants
    D1_VAP: Float64,
    D1_ICE: Float64,
    LI00: Float64,
    LI20: Float64,
    LV00: Float64,
    T_WFR: Float,
    C1_VAP: Float64,
    C1_LIQ: Float64,
    C1_ICE: Float64,
):
    """Apply hydrometeor increments and recover temperature consistently with total energy.

    Args:
        cloud_fraction (Float)
        vapor (Float): Input/output value for water-vapor mixing ratio.
        ice (Float): Input/output value for cloud-ice mixing ratio.
        liquid (Float): Input/output value for cloud-liquid mixing ratio.
        graupel (Float): Input/output value for graupel mixing ratio.
        rain (Float): Input/output value for rain mixing ratio.
        snow (Float): Input/output value for snow mixing ratio.
        dvapor (Float): Input value for tendency of water-vapor mixing ratio.
        dice (Float): Input value for tendency of cloud-ice mixing ratio.
        dliquid (Float): Input value for tendency of cloud-liquid mixing ratio.
        dgraupel (Float): Input value for tendency of graupel mixing ratio.
        drain (Float): Input value for tendency of rain mixing ratio.
        dsnow (Float): Input value for tendency of snow mixing ratio.
        t (Float64): Output value for air temperature.
        total_energy (Float64)
        D1_VAP (Float64)
        D1_ICE (Float64)
        LI00 (Float64)
        LI20 (Float64)
        LV00 (Float64)
        T_WFR (Float)
        C1_VAP (Float64)
        C1_LIQ (Float64)
        C1_ICE (Float64)
    """

    initial_condensate = max(liquid + ice, QCMIN)

    vapor = vapor + dvapor
    ice = ice + dice
    liquid = liquid + dliquid
    graupel = graupel + dgraupel
    rain = rain + drain
    snow = snow + dsnow

    new_condensate = max(liquid + ice, QCMIN)

    cloud_fraction = max(0.0, min(1.0, cloud_fraction * sqrt(new_condensate / initial_condensate)))

    cvm = moist_heat_capacity_6(vapor, ice, liquid, graupel, rain, snow, C1_VAP, C1_LIQ, C1_ICE)
    t = (total_energy - LV00 * vapor + LI00 * (ice + snow + graupel)) / cvm

    lcpk = (LV00 + D1_VAP * t) / cvm
    icpk = (LI00 + D1_ICE * t) / cvm
    tcpk = (LI20 + (D1_VAP + D1_ICE) * t) / cvm
    tcp3 = lcpk + icpk * min(1.0, max((TICE - t), 0.0) / (TICE - T_WFR))

    return t, vapor, ice, liquid, graupel, rain, snow, cloud_fraction, cvm, total_energy, lcpk, icpk, tcpk, tcp3


@function
def vent_coeff(
    mixing_ratio_x_density: Float,
    c1: Float,
    c2: Float,
    density_factor: Float,
    blin: Float,
    mu: Float,
):
    """ventilation coefficient, Lin et al. (1983)

    Args:
        mixing_ratio_x_density (Float): condensate mixing ratio times density
        c1 (Float): first coefficient
        c2 (Float): second coefficient
        density_factor (Float): density scaling factor
        blin (Float): linear size exponent
        mu (Float): size distribution shape parameter

    Returns:
        (Float): ventilation coefficient
    """
    return c1 + c2 * exp((3 + 2 * mu + blin) / (mu + 3) / 2 * log(6 * mixing_ratio_x_density)) * sqrt(density_factor) / exp(
        (1 + mu) / (mu + 3) * log(6 * mixing_ratio_x_density)
    )
