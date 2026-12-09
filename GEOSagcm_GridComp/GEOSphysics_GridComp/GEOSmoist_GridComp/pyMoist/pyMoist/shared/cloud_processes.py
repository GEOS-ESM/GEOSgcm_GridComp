"""Stencils and functions called by multiple pyMoist modules.
These functions evaluate various cloud processes/quantities."""

from ndsl.dsl.gt4py import BACKWARD, FORWARD, PARALLEL, K, computation, erf, exp, float32, float64, function, interval, log, log10, round_away_from_zero, sin, sqrt
from ndsl.dsl.typing import Bool, BoolFieldIJ, Float, FloatField, FloatFieldIJ, Int, IntFieldIJ

from pyMoist.constants import MAPL_AIRMW, MAPL_ALHL, MAPL_ALHS, MAPL_CP, MAPL_CPDRY, MAPL_CPVAP, MAPL_H2OMW, MAPL_KAPPA, MAPL_PI, MAPL_RGAS, MAPL_RVAP, MAPL_TICE
from pyMoist.saturation_tables import (
    GlobalTable_saturation_tables,
    saturation_specific_humidity,
    saturation_specific_humidity_frozen_surface,
    saturation_specific_humidity_liquid_surface,
)
from pyMoist.shared.atmos_recipes import air_density
from pyMoist.shared.constants import (
    ABETA,
    ALHFBCP,
    ALHLBCP,
    ALHSBCP,
    BX,
    CFMIN,
    DIFFU,
    EPSILON,
    GLAC_SHIFT_CONV,
    GLAC_SHIFT_LAND,
    GLAC_SHIFT_LANDICE,
    GLAC_SHIFT_OCEAN,
    GLAC_SHIFT_SEAICE,
    GLAC_SHIFT_SNOW,
    ICE_FRACTION_POLYNOMIAL,
    ICE_RAD3_DISP,
    ICE_RADII_PARAM,
    JASON_ICE_POLYNOMIAL,
    JAT_ICE_ALL,
    JAT_ICE_MAX,
    JAT_ICE_PWR,
    JIT_ICE_ALL,
    JIT_ICE_MAX,
    JIT_ICE_PWR,
    JLT_ICE_ALL,
    JLT_ICE_MAX,
    JLT_ICE_PWR,
    JOT_ICE_ALL,
    JOT_ICE_MAX,
    JOT_ICE_PWR,
    K_COND,
    LBE,
    LBX,
    LIQ_RAD3_DISP,
    LIQ_RADII_PARAM,
    MG_ICE_A,
    MG_ICE_MU,
    MG_LIQ_DD_FLOOR,
    MG_LIQ_MU,
    QAMIN,
    QCMIN,
    R13BBETA,
    R_AIR,
    RAW_MODIS_POLYNOMIAL,
    RHO_I,
    RHO_W,
    SRF_TYPE_ICE,
    SRF_TYPE_LAND,
    SRF_TYPE_LANDICE,
    SRF_TYPE_OCEAN,
    SRF_TYPE_SNOW,
    T_HOM,
    T_WIDTH,
    TAUFRZ,
    TAUMLT,
    V12_ICE_POLYNOMIAL,
)


@function
def bergeron_partition(
    DTIME: Float,
    p_mb: Float,
    t: Float,
    vapor: Float,
    large_scale_ice: Float,
    large_scale_liquid: Float,
    convective_ice: Float,
    convective_liquid: Float,
    concentration_ice: Float,
    delta_condensate: Float,
    convection_fraction: Float,
    surface_type: Float,
    ese: GlobalTable_saturation_tables,
    esw: GlobalTable_saturation_tables,
    frz: Float,
    lqu: Float,
    needs_preexisting: Bool,
):
    """Diagnose the fraction of a condensate change assigned to ice.

    The partition accounts for vapor deposition onto existing ice and for the
    relative evaporation rates of liquid and ice. The method follows Barahona
    et al. (2014, GMD).

    Args:
        DTIME (Float): Time step used to integrate the deposition rate.
        p_mb (Float): Pressure in millibars.
        t (Float): Temperature in kelvin.
        vapor (Float): Water-vapor mixing ratio.
        large_scale_ice (Float): Existing large-scale ice mixing ratio.
        large_scale_liquid (Float): Existing large-scale liquid mixing ratio.
        convective_ice (Float): Convective ice mixing ratio.
        convective_liquid (Float): Convective liquid mixing ratio.
        concentration_ice (Float): Ice-particle number concentration.
        delta_condensate (Float): Change in total condensate diagnosed by the cloud closure.
        convection_fraction (Float): Fraction of the grid cell associated with convection.
        surface_type (Float): Surface category used by the ice-fraction calculation.
        ese (GlobalTable_saturation_tables): Saturation table for ice.
        esw (GlobalTable_saturation_tables): Saturation table for liquid water.
        frz (Float): Lookup value for the ice saturation calculation.
        lqu (Float): Lookup value for the liquid-water saturation calculation.
        needs_preexisting (Bool): Whether ice deposition requires existing large-scale ice.

    Returns:
        Fraction of the condensate change assigned to ice.
    """

    # NDSL can only have one return, this replicates the multi-return mechanics in the source Fortran
    stop_calculation = False

    # PHASE 1: Initialization & Temperature Bounds
    t_celsius = t - MAPL_TICE
    delta_condensate_rate = delta_condensate / DTIME  # convert total mass change to a rate

    # combine resolved and parameterized masses to get a bulk view of the grid box
    tot_ice = large_scale_ice + convective_ice
    tot_liquid = large_scale_liquid + convective_liquid
    tot_mass = tot_ice + tot_liquid

    # calculate active ice crystal number concentration.
    # (concentration_ice is total. We scale it by the liquid mass fraction to estimate
    # how many crystals are interacting with the liquid environment)
    f_mass_ice = 0.0
    if tot_mass > 0.0:
        f_mass_ice = tot_ice / tot_mass
    n_ice_active = (1.0 - f_mass_ice) * concentration_ice

    # PHASE 2: Mixed-Phase Regime & Deposition Physics
    # calculate how fast water vapor deposits onto existing ice crystals.
    fraction_ice = 0.0

    # if no resolved ice exists, check if we are allowed to spontaneously nucleate
    if large_scale_ice <= 0.0:
        if needs_preexisting:
            # explicit microphysics handles nucleation; no deposition growth allowed here
            stop_calculation = True
        else:
            # fall back to temperature-based diagnostic fraction
            fraction_ice = ice_fraction(t, convection_fraction, surface_type)
            stop_calculation = True

    if not stop_calculation:
        # calculate saturation thresholds
        qsat_liquid, _ = saturation_specific_humidity_liquid_surface(esw, lqu, t, p_mb * 100.0)
        qsat_ice, dqsat_ice = saturation_specific_humidity_frozen_surface(ese, frz, t, p_mb * 100.0)

        # limit available vapor to liquid saturation (droplets cap the vapor pressure)
        qv_inc = min(vapor, qsat_liquid)

        # diffusivity of water vapor in air (Seinfeld and Pandis 2006)
        diff = (0.211 * 1013.25 / (p_mb + 0.1)) * (((t + 0.1) / MAPL_TICE) ** 1.94) * 1e-4
        den_air = (p_mb * 100.0) / (MAPL_RGAS * t)
        den_ice = 1000.0 * (0.9167 - 1.75e-4 * t_celsius - 5.0e-7 * t_celsius * t_celsius)  # (Pruppacher & Klett 1997)
        lh_corr = 1.0 + dqsat_ice * (MAPL_ALHS / MAPL_CP)

        # estimate ice crystal diameter (assumes a monodisperse size distribution)
        if n_ice_active > 1.0 and large_scale_ice > 1.0e-10:
            d_crystal = max((large_scale_ice / (n_ice_active * den_ice * MAPL_PI)) ** (0.333), 20.0e-6)
        else:
            d_crystal = 20.0e-6

        # deposition time scale inverse (1/Tau)
        time_eff_inv = n_ice_active * den_air * 2.0 * MAPL_PI * diff * d_crystal / lh_corr

        # calculate final deposition rate using analytical integration of the relaxation equation
        deposition_rate = 0.0
        if time_eff_inv > 0.0 and large_scale_ice > 1.0e-14:
            aux = max(min(DTIME * time_eff_inv, 20.0), 0.0)
            deposition_rate = (qv_inc - qsat_ice) * (1.0 - exp(-aux)) / DTIME

        # ice can sublimate, but only up to the amount of existing resolved ice
        deposition_rate = max(deposition_rate, -large_scale_ice / DTIME)

        # PHASE 3: Condensate Partitioning
        # apply the Bergeron-Findeisen process based on the calculated deposition_rate
        dice_rate = 0.0
        dliquid_rate = 0.0

        if delta_condensate_rate >= 0.0:
            # --- NET CONDENSATION ---
            if deposition_rate > 0.0:
                # ice grows by deposition. It can consume the new condensate (delta_condensate_rate)
                # PLUS the evaporation of existing resolved liquid (large_scale_liquid/dtime).
                dice_rate = min(deposition_rate, delta_condensate_rate + (large_scale_liquid / DTIME))
                dliquid_rate = delta_condensate_rate - dice_rate
            else:
                # deposition is negative/zero; PDF allows condensation in subsaturated conditions
                dliquid_rate = delta_condensate_rate
                dice_rate = 0.0

        else:
            # --- NET EVAPORATION ---
            # liquid droplets evaporate much faster than ice crystals sublimate.
            # therefore, liquid evaporates first, regardless of the deposition calculation.
            dliquid_rate = max(delta_condensate_rate, -large_scale_liquid / DTIME)
            dice_rate = max(delta_condensate_rate - dliquid_rate, -large_scale_ice / DTIME)

        # calculate the final diagnostic ice fraction
        if delta_condensate_rate != 0.0:
            fraction_ice = max(min(dice_rate / delta_condensate_rate, 1.0), 0.0)

    return fraction_ice


@function
def cloud_effective_radius_ice(
    p_mb: Float,
    t: Float,
    ice_mixing_ratio: Float,
    ice_radii_param: Int = ICE_RADII_PARAM,
    ice_concentration: Float = 0.0,
    convection_fraction: Float = 0.0,
) -> Float:
    """Calculate the effective radius of cloud ice.

    The selected parameterization may use ice concentration and convection
    fraction in addition to the thermodynamic state.

    Arguments:
        p (Float): Pressure in millibars.
        t (Float): Temperature in kelvin.
        ice_mixing_ratio (Float): ice mixing ratio (kg/kg).
        ice_radii_param (Int): ice radius parameter selection. Optional, defaults to ICE_RADII_PARAM constant
        ice_concentration (Float): ice number concentration. Optional, defaults to 0.0 (ice_concentration not considered)
        convection_fraction (Float): fraction of convection, Optional, defaults to 0.0 (convection_fraction not considered)


    Returns:
        Effective radius of cloud ice.
    """
    # Minimum ice number concentration to consider for number-based ice radius calculation
    min_ice_concentration = 1.0

    # air density (kg/m^3)
    rho = air_density(p_mb, t)
    if ice_radii_param == 1:
        # Klaus/Wyser (1998); IWC is in g/m^3.
        ice_water_content = 1.0e3 * rho * ice_mixing_ratio  # air density [g/m3] * ice cloud mixing ratio [kg/kg]
        if t > MAPL_TICE or ice_mixing_ratio < 1.0e-9:
            bb = -2.0
        else:
            bb = -2.0 + log10(max(ice_water_content, 1.0e-5) / 50.0) * (1.0e-3 * (MAPL_TICE - t) ** 1.5)
        bb = min((max(bb, -6.0)), -2.0)
        radius = 377.4 + 203.3 * bb + 37.91 * bb**2 + 2.3696 * bb**3
        radius = min(150.0e-6, max(5.0e-6, 1.0e-6 * radius))
    elif ice_radii_param == 2:
        # Sun (2001): temperature dependence is bounded at 0 C and T_HOM.
        # 0.64952 converts diameter to radius for hexagonal columns.
        ice_water_content = 1.0e3 * rho * ice_mixing_ratio
        tc = max(min(0.0, t - MAPL_TICE), T_HOM)
        aa = 45.8966 * max(ice_water_content, 1.0e-10) ** 0.2214
        bb = 0.79570 * max(ice_water_content, 1.0e-10) ** 0.2535 * tc
        radius = 0.64952 * (1.2351 + 0.0105 * tc) * (aa + bb)
        radius = min(150.0e-6, max(5.0e-6, 1.0e-6 * radius))
    elif ice_radii_param == 3:
        # Number-based ice radius. Bounds limit overly large crystals while
        # retaining aerosol sensitivity and a larger maximum in convection.
        ice_water_content = ice_mixing_ratio * rho  # kg/m^3
        if ice_water_content > 1.0e-12 and ice_concentration > min_ice_concentration:
            volume_radius = (3.0 * ice_water_content / (4.0 * MAPL_PI * 917.0 * ice_concentration)) ** (1.0 / 3.0)
            radius = (ICE_RAD3_DISP + 1.10 * sqrt(convection_fraction)) * volume_radius
            radius = min(150.0e-6 - 75.0e-6 * (1.0 - sqrt(convection_fraction)), max(25.0e-6, radius))
        else:
            # Background radius for pristine non-convective upper-tropospheric cirrus.
            radius = 50.0e-6
    else:
        # Morrison-Gettelman closure: m = a*D^2 and re = (2/3)*M3/M2.
        # For a gamma distribution M3/M2 = (mu+3)/lambda.
        ice_density = max(ice_concentration, 1.0e-2)
        ice_water_content = rho * ice_mixing_ratio  # kg/m^3
        if ice_water_content > 1.0e-12 and ice_density > 0.0:
            mean_mass = ice_water_content / ice_density
            fraction = MG_ICE_A * (MG_ICE_MU + 2.0) * (MG_ICE_MU + 1.0)
            if fraction > 0.0 and mean_mass > 0.0:
                inverse_lambda = sqrt(mean_mass / fraction)
                radius = (2.0 / 3.0) * (MG_ICE_MU + 3.0) * inverse_lambda
            else:
                radius = 15.0e-6
        else:
            radius = 15.0e-6
        radius = min(150.0e-6, max(5.0e-6, radius))

    return radius


@function
def cloud_effective_radius_liquid(
    p_mb: Float,
    t: Float,
    liquid_mixing_ratio: Float,
    liquid_concentration: Float,
    liquid_radii_param: Int = LIQ_RADII_PARAM,
    convection_fraction: Float = 0.0,
) -> Float:
    """Calculate the effective radius of cloud liquid droplets.

    The selected parameterization may use liquid-particle concentration and
    convection fraction in addition to the thermodynamic state.

    Arguments:
        p (Float): Pressure in millibars.
        t (Float): Temperature in kelvin.
        liquid_mixing_ratio (Float): liquid mixing ratio (kg/kg).
        liquid_radii_param (Int): liquid radius parameter selection. Optional, defaults to LIQ_RADII_PARAM constant
        liquid_concentration (Float): liquid number concentration (m^-3). Optional, defaults to 0.0 (no mathematical effect)
        convection_fraction (Float): fraction of convection (dimensionless), Optional, defaults to 0.0 (no mathematical effect)

    Returns:
        Effective radius of cloud liquid droplets.
    """
    rho = air_density(p_mb, t)
    # liquid_concentration is supplied in m-3.
    # Legacy parameterizations below require number concentration in cm-3, hence the factor 1.e-6.
    nnx = max(liquid_concentration * 1.0e-6, 10.0)

    if liquid_radii_param == 1:
        # Jason formulation.
        wc = 1.0e3 * rho * liquid_mixing_ratio
        radius = min(60.0e-6, max(5.0e-6, 1.0e-6 * BX * (wc / nnx) ** R13BBETA * ABETA * 6.92))
    elif liquid_radii_param == 2:
        # Liu and Daum (2000, 2005); Liu et al. (2008).
        wc = 1.0e3 * rho * liquid_mixing_ratio
        radius = min(60.0e-6, max(5.0e-6, 1.0e-6 * LBX * (wc / nnx) ** LBE))
    elif liquid_radii_param == 3:
        # Convert mixing ratio [kg/kg] to liquid water content [kg/m3]
        liquid_water_content = rho * liquid_mixing_ratio
        # Check for clear sky
        if liquid_water_content > 1.0e-12 and liquid_concentration > 1.0e-3:
            # Volume Mean Radius calculation (meters) uses liquid water density (1000.0 kg/m3)
            volume_radius = (3.0 * liquid_water_content / (4.0 * MAPL_PI * 1000.0 * liquid_concentration)) ** (1.0 / 3.0)
            # Effective Radius with convective enhancement - broader size distributions in strong updrafts
            radius = (LIQ_RAD3_DISP + 1.05 * sqrt(convection_fraction)) * volume_radius
            # Increase radius in highly convectiv regions
            radius = min(60.0e-6, max(5.0e-6 + 7.5e-6 * sqrt(convection_fraction), radius))
        else:
            # Background radius for clear sky.
            radius = 4.0e-6
    else:
        # Morrison-Gettelman gamma closure
        drop_density = max(liquid_concentration, MG_LIQ_DD_FLOOR)
        liquid_water_content = rho * liquid_mixing_ratio  # kg/m^3
        if liquid_water_content > 0.0 and drop_density > 0.0:
            aa = ((3.0 * (MG_LIQ_MU + 2.0) * (MG_LIQ_MU + 1.0)) / (4.0 * MAPL_PI * RHO_W * (MG_LIQ_MU + 3.0) ** 2)) ** (1.0 / 3.0)
            radius = aa * (liquid_water_content / drop_density) ** (1.0 / 3.0)
        else:
            radius = 5.0e-6
        radius = min(60.0e-6, max(5.0e-6, radius))

    return radius


def evaporate(
    convection_fraction: FloatFieldIJ,
    p_mb: FloatField,
    t: FloatField,
    vapor: FloatField,
    rh_crit: FloatField,
    liquid: FloatField,
    ice: FloatField,
    cloud_fraction: FloatField,
    concentration_liquid: FloatField,
    saturation_specific_humidity: FloatField,
):
    """Evaporate cloud liquid when humidity falls below the critical value.

    Args:
        convection_fraction (FloatFieldIJ): Fraction of the grid cell associated with convection.
        p_mb (FloatField): Pressure in millibars.
        t (FloatField): Temperature in kelvin.
        vapor (FloatField): Water-vapor mixing ratio.
        rh_crit (FloatField): Critical relative humidity for evaporation.
        liquid (FloatField): Cloud-liquid mixing ratio.
        ice (FloatField): Cloud-ice mixing ratio.
        cloud_fraction (FloatField): Cloud fraction affected by evaporation.
        concentration_liquid (FloatField): Liquid-particle number concentration.
        saturation_specific_humidity (FloatField): Saturation specific humidity over liquid.
    """
    from __externals__ import CCW_EVAP_EFF, DTIME, LIQ_RADII_PARAM

    # EVAPORATION OF CLOUD WATER - DelGenio et al (1996, J. Clim., 9, 270-303) formulation (Eq.s 15-17)

    with computation(PARALLEL), interval(...):
        # Saturation Vapor Pressure calculation (Pa)
        es = 100.0 * p_mb * saturation_specific_humidity / (EPSILON + (1.0 - EPSILON) * saturation_specific_humidity)

        # Relative Humidity ceiling
        rh_limited = min(vapor / saturation_specific_humidity, 1.00)

        # Thermodynamic and Psychrometric microphysical diffusion factors
        k1 = (MAPL_ALHL**2) * RHO_W / (K_COND * MAPL_RVAP * (t**2))
        k2 = MAPL_RVAP * t * RHO_W / (DIFFU * (1000.0 / p_mb) * es)

        radius = 0.0
        if liquid > 0.0:
            radius = cloud_effective_radius_liquid(p_mb, t, liquid, concentration_liquid, LIQ_RADII_PARAM, convection_fraction)

        # Calculate Evaporation rate with explicit squared radius dependencies
        if rh_limited < rh_crit and radius > 0.0:
            evap = CCW_EVAP_EFF * liquid * DTIME * (rh_crit - rh_limited) / ((k1 + k2) * radius**2)
            evap = max(0.0, min(evap, liquid))
        else:
            evap = 0.0

        # Macrophysical Cloud Fraction Adjustment
        total_condensate = ice + liquid
        if total_condensate > 0.0:
            # Linear relaxation of cloud fraction based on evaporated mass fraction
            cloud_fraction = max(0.0, min(1.0, cloud_fraction * (total_condensate - evap) / total_condensate))

        # State Variable Updates
        vapor = vapor + evap
        liquid = liquid - evap
        t = t - (MAPL_ALHL / MAPL_CP) * evap


def find_lcl_level(
    t: FloatField,
    p_mb: FloatField,
    vapor: FloatField,
    esx: GlobalTable_saturation_tables,
    lcl_level: IntFieldIJ,
):
    """
    Find the level of the lifted condensation level (LCL).

    Args:
        t (FloatField): temperature in kelvin.
        p_mb (FloatField): Pressure in millibars.
        vapor (FloatField): Water-vapor mixing-ratio.
        esx (GlobalTable_saturation_tables): Saturation table using interpolated ice/water surface around 0C
        lcl_level (IntFieldIJ): Identified LCL level
    """
    from __externals__ import k_end

    # set up mask to stop computation
    with computation(FORWARD), interval(0, 1):
        found_level: BoolFieldIJ = False

    # get LCL pressure
    with computation(PARALLEL), interval(-1, None):
        qsat, _ = saturation_specific_humidity(t=t, p=p_mb * 100.0, esx=esx)
        rhsfc = 100.0 * vapor / qsat
        qsat, _ = saturation_specific_humidity(t=t, p=p_mb * 100.0, esx=esx)
        rhsfc = 100.0 * vapor / qsat
        tlcl = find_t_lcl(t=t, rh=rhsfc)
        rm = (1.0 - vapor) * MAPL_RGAS + vapor * MAPL_RVAP
        rm = (1.0 - vapor) * MAPL_RGAS + vapor * MAPL_RVAP
        cpm = (1.0 - vapor) * MAPL_CPDRY + vapor * MAPL_CPVAP
        plcl = p_mb * ((tlcl / t) ** (cpm / rm))

    # find nearest level <= LCL pressure
    with computation(BACKWARD), interval(...):
        if found_level == False:  # noqa
            lcl_level = K
        if p_mb <= plcl.at(K=k_end):
            found_level = True


@function
def find_t_lcl(
    t: Float,
    rh: Float,
):
    """Estimate the lifted-condensation-level temperature.

    Arguments:
        t (Float): temperature at surface (K)
        rh (Float): relative humidity at surface

    Returns:
        Estimated temperature at the lifted condensation level.
    """
    term1 = 1.0 / (t - 55.0)
    term2 = log(max(0.1, rh) / 100.0) / 2840.0
    denom = term1 - term2
    tlcl = (1.0 / denom) + 55.0
    return tlcl


def fix_up_clouds(
    t: FloatField,
    vapor: FloatField,
    type_one_ice: FloatField,
    type_one_liquid: FloatField,
    type_one_cloud_fraction: FloatField,
    type_two_ice: FloatField,
    type_two_liquid: FloatField,
    type_two_cloud_fraction: FloatField,
):
    """Restore consistency among two cloud categories and the thermodynamic state.

    Removes cloud condensate above the configured lid, or clears negligible
    cloud fractions and condensate while returning water to vapor and adjusting
    temperature.

    Args:
        t (FloatField): Temperature.
        vapor (FloatField): Water-vapor mixing ratio.
        type_one_ice (FloatField): Ice mixing ratio for the first cloud category.
        type_one_liquid (FloatField): Liquid mixing ratio for the first cloud category.
        type_one_cloud_fraction (FloatField): Cloud fraction for the first cloud category.
        type_two_ice (FloatField): Ice mixing ratio for the second cloud category.
        type_two_liquid (FloatField): Liquid mixing ratio for the second cloud category.
        type_two_cloud_fraction (FloatField): Cloud fraction for the second cloud category.
    """
    from __externals__ import LID_LEVEL

    with computation(PARALLEL), interval(...):
        if LID_LEVEL >= 0 and K < LID_LEVEL:
            # remove all cloud quantities above the lid level
            vapor = vapor + type_two_liquid + type_two_ice + type_one_liquid + type_one_ice
            t = t - ALHLBCP * (type_two_liquid + type_one_liquid) - ALHSBCP * (type_two_ice + type_one_ice)
            type_one_ice = 0.0
            type_one_liquid = 0.0
            type_one_cloud_fraction = 0.0
            type_two_ice = 0.0
            type_two_liquid = 0.0
            type_two_cloud_fraction = 0.0

        else:
            # ensure physical values for cloud quantities

            # Ensure individual cloud fractions do not exceed 1.0 due to advection noise
            type_one_cloud_fraction = min(type_one_cloud_fraction, 1.0)
            type_two_cloud_fraction = min(type_two_cloud_fraction, 1.0)

            # fix if type two cloud fraction too small
            if type_two_cloud_fraction < QAMIN:
                vapor = vapor + type_two_liquid + type_two_ice
                t = t - ALHLBCP * type_two_liquid - ALHSBCP * type_two_ice
                type_two_ice = 0.0
                type_two_liquid = 0.0
                type_two_cloud_fraction = 0.0

            # fix if type one cloud fraction too small
            if type_one_cloud_fraction < QAMIN:
                vapor = vapor + type_one_liquid + type_one_ice
                t = t - ALHLBCP * type_one_liquid - ALHSBCP * type_one_ice
                type_one_ice = 0.0
                type_one_liquid = 0.0
                type_one_cloud_fraction = 0.0

            # fix if type one liquid is too small
            if type_one_liquid < QCMIN:
                vapor = vapor + type_one_liquid
                t = t - ALHLBCP * type_one_liquid
                type_one_liquid = 0.0

            # fix if type one ice is too small
            if type_one_ice < QCMIN:
                vapor = vapor + type_one_ice
                t = t - ALHSBCP * type_one_ice
                type_one_ice = 0.0

            # fix if type two liquid is too small
            if type_two_liquid < QCMIN:
                vapor = vapor + type_two_liquid
                t = t - ALHLBCP * type_two_liquid
                type_two_liquid = 0.0

            # fix if type two ice is too small
            if type_two_ice < QCMIN:
                vapor = vapor + type_two_ice
                t = t - ALHSBCP * type_two_ice
                type_two_ice = 0.0

            # fix all type two quantities if liquid + ice is too small
            if (type_two_liquid + type_two_ice) < QCMIN:
                vapor = vapor + type_two_liquid + type_two_ice
                t = t - ALHLBCP * type_two_liquid - ALHSBCP * type_two_ice
                type_two_cloud_fraction = 0.0
                type_two_liquid = 0.0
                type_two_ice = 0.0

            # fix all type one quantities if liquid + ice is too small
            if (type_one_liquid + type_one_ice) < QCMIN:
                vapor = vapor + type_one_liquid + type_one_ice
                t = t - ALHLBCP * type_one_liquid - ALHSBCP * type_one_ice
                type_one_ice = 0.0
                type_one_liquid = 0.0
                type_one_cloud_fraction = 0.0


def hydrostatic_pdf(
    convection_fraction: FloatFieldIJ,
    surface_type: FloatFieldIJ,
    p_mb: FloatField,
    layer_height_above_surface: FloatField,
    t: FloatField,
    alpha: FloatField,
    vapor: FloatField,
    large_scale_cloud_fraction: FloatField,
    large_scale_ice: FloatField,
    large_scale_liquid: FloatField,
    convective_cloud_fraction: FloatField,
    convective_ice: FloatField,
    convective_liquid: FloatField,
    concentration_ice: FloatField,
    concentration_liquid: FloatField,
    liquid_water_static_energy_flux: FloatField,
    liquid_water_static_energy_variance: FloatField,
    liquid_water_static_energy_third_moment: FloatField,
    total_water_flux: FloatField,
    total_water_variance: FloatField,
    total_water_third_moment: FloatField,
    covariance_liquid_water_static_energy_and_total_water_specific_humidity: FloatField,
    vertical_motion_variance: FloatField,
    vertical_motion_third_moment: FloatField,
    pdf_first_plume_fractional_area: FloatField,
    hydrostatic_pdf_iterations: FloatField,
    buoyancy_flux: FloatField,
    liquid_water_flux: FloatField,
    bergeron_needs_preexisting: Bool,
    use_sc_ice: Bool,
    sc_ice: FloatField,
    iteration_method: Int,
    ese: GlobalTable_saturation_tables,
    esw: GlobalTable_saturation_tables,
    esx: GlobalTable_saturation_tables,
    estfrz: Float,
    estlqu: Float,
):
    """Apply hydrostatic PDF cloud closure and thermodynamic adjustment.

    The routine isolates the environment from parameterized convection,
    diagnoses cloud fraction and condensate from the selected subgrid
    distribution, iterates temperature and moisture toward equilibrium, then
    updates the cloud, vapor, and thermodynamic fields.

    Args:
        convection_fraction (FloatFieldIJ): Fraction associated with parameterized convection.
        surface_type (FloatFieldIJ): Surface category used by phase partitioning.
        p_mb (FloatField): Pressure in millibars.
        layer_height_above_surface (FloatField): Height above the surface.
        t (FloatField): Temperature in kelvin.
        alpha (FloatField): Parameter controlling the subgrid distribution width.
        vapor (FloatField): Water-vapor mixing ratio.
        large_scale_cloud_fraction (FloatField): Large-scale cloud fraction, updated by the closure.
        large_scale_ice (FloatField): Large-scale ice mixing ratio, updated by the closure.
        large_scale_liquid (FloatField): Large-scale liquid mixing ratio, updated by the closure.
        convective_cloud_fraction (FloatField): Convective cloud fraction.
        convective_ice (FloatField): Convective ice mixing ratio.
        convective_liquid (FloatField): Convective liquid mixing ratio.
        concentration_ice (FloatField): Ice-particle number concentration.
        concentration_liquid (FloatField): Liquid-particle number concentration.
        liquid_water_static_energy_flux (FloatField): Flux used by the double-Gaussian closure.
        liquid_water_static_energy_variance (FloatField): Variance used to construct the subgrid distribution.
        liquid_water_static_energy_third_moment (FloatField): Third moment used to construct the subgrid distribution.
        total_water_flux (FloatField): Total-water flux used by the double-Gaussian closure.
        total_water_variance (FloatField): Total-water variance used to construct the subgrid distribution.
        total_water_third_moment (FloatField): Total-water third moment used to construct the subgrid distribution.
        covariance_liquid_water_static_energy_and_total_water_specific_humidity (FloatField): Covariance between liquid-water static energy and total water.
        vertical_motion_variance (FloatField): Vertical-motion variance used to construct the subgrid distribution.
        vertical_motion_third_moment (FloatField): Vertical-motion third moment used to construct the subgrid distribution.
        pdf_first_plume_fractional_area (FloatField): Fractional area used by the first plume in the double-Gaussian distribution.
        hydrostatic_pdf_iterations (FloatField): Output number of closure iterations.
        buoyancy_flux (FloatField): Output buoyancy flux for the double-Gaussian closure.
        liquid_water_flux (FloatField): Output liquid-water flux for the double-Gaussian closure.
        bergeron_needs_preexisting (Bool): Whether ice deposition requires existing large-scale ice.
        use_sc_ice (Bool): Whether to apply the subgrid ice-supersaturation adjustment.
        sc_ice (FloatField): Supersaturation adjustment used when ``use_sc_ice`` is true.
        iteration_method (Int): Selects the temperature iteration method; ``-999`` uses the default.
        ese (GlobalTable_saturation_tables): Saturation table for ice.
        esw (GlobalTable_saturation_tables): Saturation table for liquid water.
        esx (GlobalTable_saturation_tables): Saturation table used by the cloud closure.
        estfrz (Float): Lookup value for the ice saturation calculation.
        estlqu (Float): Lookup value for the liquid-water saturation calculation.
    """
    from __externals__ import DTIME, PDFSHAPE, USE_BERGERON

    with computation(PARALLEL), interval(...):
        # pre-declare internals to make linter happy
        t_internal_previous = 0.0
        f_t_internal_previous = 0.0

    with computation(FORWARD), interval(...):
        # fix stratiform convection fraction to zero
        stratiform_convection_fraction = 0.0

    # PHASE 1: setup & environmental isolation
    with computation(FORWARD), interval(0, 1):
        if iteration_method != -999:
            iteration_method_internal: IntFieldIJ = iteration_method
        else:
            # default value
            iteration_method_internal: IntFieldIJ = 1  # type: ignore[no-redef]

    with computation(PARALLEL), interval(...):
        inverse_convective_cloud_fraction = 0.0
        if convective_cloud_fraction < 1.0:
            inverse_convective_cloud_fraction = 1.0 / (1.0 - convective_cloud_fraction)

        internal_cloud_fraction = large_scale_cloud_fraction * inverse_convective_cloud_fraction
        internal_condensate = (large_scale_liquid + large_scale_ice) * inverse_convective_cloud_fraction
        internal_large_scale_ice = large_scale_ice * inverse_convective_cloud_fraction
        internal_t = t

        # calculate available environmental water vapor by subtracting vapor assumed to be locked inside the parameterized cloud
        qsat, dqsat = saturation_specific_humidity(internal_t, p_mb * 100.0, esx, use_dqsat_order=True)
        internal_vapor = (vapor - qsat * convective_cloud_fraction) * inverse_convective_cloud_fraction

        # total environmental water (can be negative due to CN saturation assumptions)
        internal_total_water = internal_condensate + internal_vapor

    with computation(PARALLEL), interval(...):
        # PHASE 2: pre-calculate Double Gaussian PDF (if applicable)
        if PDFSHAPE == 6:
            exner = (p_mb / 1000.0) ** MAPL_KAPPA
            beta, rwqt, rwhl, rhlqt, t1, t2, sigt1, sigt2, q1, q2, sigmaqt1, sigmaqt2, w1, w2, sigw1, sigw2 = precalculate_double_gaussian_pdf(
                pdf_first_plume_fractional_area,
                internal_t,
                liquid_water_static_energy_variance,
                liquid_water_static_energy_third_moment,
                total_water_variance,
                total_water_third_moment,
                vertical_motion_variance,
                vertical_motion_third_moment,
            )

        # PHASE 3: Iteration to Thermodynamic Equilibrium
        # adjust temperature, saturation, and condensate until stable
        max_iterations = 20
        count = 1
        while count <= max_iterations:
            # store state from previous iteration
            internal_vapor_old = internal_vapor
            internal_condensate_old = internal_condensate
            internal_t_old = internal_t

            qsat_iteration, dqsat_iteration = saturation_specific_humidity(internal_t, p_mb * 100.0, esx, use_dqsat_order=True)

            if use_sc_ice:
                sc_ice_internal = min(max(sc_ice, 1.0), 1.8)
                qs_x_sc = qsat_iteration * sc_ice_internal
                if internal_large_scale_ice >= 0.0 and qsat_iteration > internal_total_water:
                    qsat_iteration = qs_x_sc

            # setup PDF width (sigma) based on shape
            if PDFSHAPE < 3:
                # Top-hat or Triangular
                sigmaqt1 = alpha * qsat_iteration
                sigmaqt2 = alpha * qsat_iteration
            elif PDFSHAPE == 4:
                # Lognormal
                sigmaqt1 = max(alpha / sqrt(3.0), 0.001)

            # evaluate PDF to find new condensate (large_scale_condensate_internal) and fraction (large_scale_cloud_fraction_internal)

            if PDFSHAPE < 5:
                internal_cloud_fraction = pdffrac(PDFSHAPE, internal_total_water, sigmaqt1, sigmaqt2, qsat_iteration)
                internal_condensate = pdfcondensate(PDFSHAPE, internal_total_water, sigmaqt1, sigmaqt2, qsat_iteration)

            elif PDFSHAPE == 5:
                option_not_implemented = True
            elif PDFSHAPE == 6:
                if internal_total_water + q2 + 2.0 * sigmaqt2 > qsat_iteration:
                    internal_condensate, internal_cloud_fraction, liquid_water_flux = partition_double_gaussian_2(
                        exner,
                        pdf_first_plume_fractional_area,
                        beta,
                        rhlqt,
                        t1,
                        t2,
                        sigt1,
                        sigt2,
                        internal_total_water,
                        q1,
                        q2,
                        sigmaqt1,
                        sigmaqt2,
                        w1,
                        w2,
                        qsat_iteration,
                        dqsat_iteration,
                    )
                else:
                    internal_condensate = 0.0
                    internal_cloud_fraction = 0.0
                    liquid_water_flux = 0.0

            if USE_BERGERON:
                delta_condensate = internal_condensate - internal_condensate_old
                large_scale_cloud_fraction = internal_cloud_fraction * (1.0 - convective_cloud_fraction)
                n_fac = 100.0 * p_mb * R_AIR / internal_t

                fraction_ice = bergeron_partition(
                    DTIME=DTIME,
                    p_mb=p_mb,
                    t=internal_t,
                    vapor=internal_total_water,
                    large_scale_ice=large_scale_ice,
                    large_scale_liquid=large_scale_liquid,
                    convective_ice=convective_ice,
                    convective_liquid=convective_liquid,
                    concentration_ice=concentration_ice / n_fac,
                    delta_condensate=delta_condensate,
                    convection_fraction=convection_fraction,
                    surface_type=surface_type,
                    ese=ese,
                    esw=esw,
                    frz=estfrz,
                    lqu=estlqu,
                    needs_preexisting=bergeron_needs_preexisting,
                )
            else:
                # The PDF represents the stratiform environment, not the anvil, so use stratiform_convection_fraction instead of standard convection_fraction
                fraction_ice = ice_fraction(internal_t, stratiform_convection_fraction, surface_type)

            # relax the condensate update to prevent oscillation during iteration
            latent_heeat_factor = (1.0 - fraction_ice) * ALHLBCP + fraction_ice * ALHSBCP
            if PDFSHAPE == 1:
                internal_condensate = internal_condensate_old + (internal_condensate - internal_condensate_old) / (
                    1.0 - (internal_cloud_fraction * (alpha - 1.0) - (internal_condensate / qsat_iteration)) * dqsat_iteration * latent_heeat_factor
                )
            elif PDFSHAPE == 2:
                internal_condensate = internal_condensate_old + 0.5 * (internal_condensate - internal_condensate_old) / (
                    1.0 - (internal_cloud_fraction * (alpha - 1.0) - (internal_condensate / qsat_iteration)) * dqsat_iteration * latent_heeat_factor
                )
            elif PDFSHAPE >= 5:
                internal_condensate = internal_condensate_old + 0.7 * (internal_condensate - internal_condensate_old)

            # update vapor based on condensation changes
            internal_vapor = internal_vapor_old - (internal_condensate - internal_condensate_old)

            # temperature update methods
            if iteration_method_internal == 1:
                # use fixed-point iteration
                internal_t = (
                    internal_t_old
                    + (1.0 - fraction_ice) * ALHLBCP * (internal_condensate - internal_condensate_old) * (1.0 - convective_cloud_fraction)
                    + fraction_ice * ALHSBCP * (internal_condensate - internal_condensate_old) * (1.0 - convective_cloud_fraction)
                )

                hydrostatic_pdf_iterations = count
                if abs(internal_t - internal_t_old) < 0.00001:
                    count += max_iterations + 1  # stop the count

            else:
                # secant method
                f_t_internal = (
                    internal_t_old
                    + (1.0 - fraction_ice) * ALHLBCP * (internal_condensate - internal_condensate_old) * (1.0 - convective_cloud_fraction)
                    + fraction_ice * ALHSBCP * (internal_condensate - internal_condensate_old) * (1.0 - convective_cloud_fraction)
                )

                hydrostatic_pdf_iterations = count
                if abs(f_t_internal - internal_t_old) < 1.0e-6:
                    internal_t = f_t_internal
                    count = max_iterations + 1  # stop the count

                if count > 1:
                    # prevent division by zero
                    denom = (f_t_internal - internal_t_old) - (t_internal_previous - f_t_internal_previous)
                    if abs(denom) > 1.0e-10:
                        internal_t = internal_t_old - (f_t_internal - internal_t_old) * (internal_t_old - t_internal_previous) / denom
                    else:
                        internal_t = f_t_internal
                        count = max_iterations + 1  # stop the count
                else:
                    internal_t = internal_t_old  # first iteration, use initial guess

                # store values for next secant iteration step
                t_internal_previous = internal_t_old
                f_t_internal_previous = f_t_internal

            count += 1

        if PDFSHAPE == 6:
            virtual_potential_temperature = (internal_t / exner) * (1.0 + internal_vapor * MAPL_H2OMW / MAPL_AIRMW)
            bastoeps = (MAPL_RVAP / MAPL_RGAS) * virtual_potential_temperature
            buoyancy_flux = (
                liquid_water_static_energy_flux
                + (MAPL_H2OMW / MAPL_AIRMW) * virtual_potential_temperature * total_water_flux
                + (latent_heeat_factor - bastoeps) * liquid_water_flux
            )

        # PHASE 4: Finalization & Mapping back to Absolute Grid Box
        # scale the environmental values back down to grid-box absolutes,
        # partition into ice/liquid, and update prognostic variables.

        large_scale_cloud_fraction = internal_cloud_fraction * (1.0 - convective_cloud_fraction)
        internal_condensate = internal_condensate * (1.0 - convective_cloud_fraction)

        # determine net change in total resolved condensate
        excess_condensate = internal_condensate - (large_scale_liquid + large_scale_ice)

        if excess_condensate < 0.0:
            # net evaporation: liquid evaporates first, then ice
            dliquid = max(excess_condensate, -large_scale_liquid)
            dice = max(excess_condensate - dliquid, -large_scale_ice)
        else:
            # net condensation: partition based on ice fraction
            dliquid = (1.0 - fraction_ice) * excess_condensate
            dice = fraction_ice * excess_condensate

        # clean up residual clouds if fraction is negligibly small
        if large_scale_cloud_fraction < CFMIN:
            dice = -large_scale_ice
            dliquid = -large_scale_liquid

        # update global arrays
        large_scale_ice = large_scale_ice + dice
        large_scale_liquid = large_scale_liquid + dliquid
        vapor = vapor - (dice + dliquid)

        # final temperature update (applies latent heat of vaporization and fusion)
        t = t + ALHLBCP * (dice + dliquid) + ALHFBCP * (dice)


@function
def ice_fraction(
    t: Float,
    convection_fraction: Float,
    surface_type: Float,
):
    """Determine the ice/liquid fraction.

    Args:
        t (Float): Temperature in kelvin.
        convection_fraction (Float): Fraction of the grid cell associated with convection.
        surface_type (Float): Surface category used by the selected parameterization.

    Returns:
        Fraction of condensate assigned to ice.
    """
    # save an integer copy of surface type for comparisons
    surface_type_int = int(round_away_from_zero(surface_type))

    if ICE_FRACTION_POLYNOMIAL == RAW_MODIS_POLYNOMIAL:
        # Use MODIS polynomial from Hu et al, DOI: (10.1029/2009JD012384)
        tc = max(-46.0, min(t - MAPL_TICE, 46.0))  # convert to celcius and limit range from -46:46 C
        # Match the reference Fortran compiler's integer-power multiplication order.
        tc_squared = tc * tc
        tc_fourth = tc_squared * tc_squared
        ptc = 7.6725 + 1.0118 * tc + 0.1422 * tc_squared + 0.0106 * tc**3 + 0.000339 * tc_fourth + 0.00000395 * (tc_fourth * tc)
        ice_fraction = 1.0 - (1.0 / (1.0 + exp(-1 * ptc)))

    elif ICE_FRACTION_POLYNOMIAL == JASON_ICE_POLYNOMIAL:
        # ------------------------------------------------------------------
        # 1. Convective / Anvil Cloud Ice Fraction (ICEFRCT_C)
        # ------------------------------------------------------------------
        ice_fraction_c = 0.00
        if t <= JAT_ICE_ALL:
            ice_fraction_c = 1.000
        elif (t > JAT_ICE_ALL) and (t <= JAT_ICE_MAX):
            ice_fraction_c = sin(0.5 * MAPL_PI * (1.00 - (t - JAT_ICE_ALL) / (JAT_ICE_MAX - JAT_ICE_ALL)))
        ice_fraction_c = min(ice_fraction_c, 1.00)
        ice_fraction_c = max(ice_fraction_c, 0.00)
        ice_fraction_c = ice_fraction_c**JAT_ICE_PWR

        # ---------------------------------`---------------------------------
        # 2. Grid-Scale / Mesh Cloud Ice Fraction (ICEFRCT_M)
        # ------------------------------------------------------------------
        # Sigmoidal functions like figure 6b/6c of Hu et al 2010, doi:10.1029/2009JD012384
        if surface_type_int == SRF_TYPE_SNOW or surface_type_int == SRF_TYPE_ICE or surface_type_int == SRF_TYPE_LANDICE:
            # Over snow (SRF_TYPE == 2.0) and ice (SRF_TYPE >= 3.0)
            ice_fraction_m = 0.00
            if t <= JIT_ICE_ALL:
                ice_fraction_m = 1.000
            elif (t > JIT_ICE_ALL) and (t <= JIT_ICE_MAX):
                ice_fraction_m = sin(0.5 * MAPL_PI * (1.00 - (t - JIT_ICE_ALL) / (JIT_ICE_MAX - JIT_ICE_ALL)))
            ice_fraction_m = min(ice_fraction_m, 1.00)
            ice_fraction_m = max(ice_fraction_m, 0.00)
            ice_fraction_m = ice_fraction_m**JIT_ICE_PWR
        if surface_type_int == SRF_TYPE_LAND:
            # Over Land (SRF_TYPE == 1)
            ice_fraction_m = 0.00
            if t <= JLT_ICE_ALL:
                ice_fraction_m = 1.000
            elif (t > JLT_ICE_ALL) and (t <= JLT_ICE_MAX):
                ice_fraction_m = sin(0.5 * MAPL_PI * (1.00 - (t - JLT_ICE_ALL) / (JLT_ICE_MAX - JLT_ICE_ALL)))
            ice_fraction_m = min(ice_fraction_m, 1.00)
            ice_fraction_m = max(ice_fraction_m, 0.00)
            ice_fraction_m = ice_fraction_m**JLT_ICE_PWR
        elif surface_type_int == SRF_TYPE_OCEAN:
            # Over Oceans (SRF_TYPE == 0)
            ice_fraction_m = 0.00
            if t <= JOT_ICE_ALL:
                ice_fraction_m = 1.000
            elif (t > JOT_ICE_ALL) and (t <= JOT_ICE_MAX):
                ice_fraction_m = sin(0.5 * MAPL_PI * (1.00 - (t - JOT_ICE_ALL) / (JOT_ICE_MAX - JOT_ICE_ALL)))
            ice_fraction_m = min(ice_fraction_m, 1.00)
            ice_fraction_m = max(ice_fraction_m, 0.00)
            ice_fraction_m = ice_fraction_m**JOT_ICE_PWR

        # Combine the Convective and Mesh functions
        ice_fraction = ice_fraction_m * (1.0 - convection_fraction) + ice_fraction_c * (convection_fraction)

    elif ICE_FRACTION_POLYNOMIAL == V12_ICE_POLYNOMIAL:
        # This mode forced surface_type to an integer before comparison
        surface_type_int = int(round_away_from_zero(surface_type))

        # Handle glaciation shift
        if surface_type_int == SRF_TYPE_LANDICE:
            glac_shift = GLAC_SHIFT_LANDICE
        elif surface_type_int == SRF_TYPE_ICE:
            glac_shift = GLAC_SHIFT_SEAICE
        elif surface_type_int == SRF_TYPE_SNOW:
            glac_shift = GLAC_SHIFT_SNOW
        elif surface_type_int == SRF_TYPE_OCEAN:
            glac_shift = GLAC_SHIFT_OCEAN
        elif surface_type_int == SRF_TYPE_LAND:
            glac_shift = GLAC_SHIFT_LAND
        else:
            glac_shift = GLAC_SHIFT_CONV

        # Consider the convection fraction
        glac_shift = glac_shift + GLAC_SHIFT_CONV * convection_fraction

        # Calculate the actual unclipped Celsius temperature
        t_celsius = t - MAPL_TICE
        tc = max(-46.0, min(t_celsius, 46.0))
        tc_shifted = tc + glac_shift

        # Calculate the new polynomial
        # Match the reference Fortran compiler's integer-power multiplication order.
        tc_squared = tc_shifted * tc_shifted
        tc_fourth = tc_squared * tc_squared
        ptc = 7.6725 + 1.0118 * tc_shifted + 0.1422 * tc_squared + 0.0106 * tc_shifted**3 + 0.000339 * tc_fourth + 0.00000395 * (tc_fourth * tc_shifted)
        liquid_fraction = 1.0 / (1.0 + exp(-1.0 * ptc))
        # Calculate the smooth taper to force liquid to 0.0 at and below T_HOM
        # u scales from 0.0 (at T_HOM) to 1.0 (at T_HOM + T_WIDTH = -30 C)
        u = (t_celsius - T_HOM) / T_WIDTH
        u = max(0.0, min(u, 1.0))

        # C2-continuous Smootherstep: 6u^5 - 15u^4 + 10u^3 evaluated using Horner's method to avoid slow power (**) operators
        taper = u**3 * (10.0 + u * (-15.0 + u * 6.0))

        # Apply the taper to the liquid fraction and compute the final ice fraction
        ice_fraction = 1.0 - liquid_fraction * taper

    # Final bounds check
    ice_fraction = min(1.0, max(0.0, ice_fraction))

    return ice_fraction


def melt_freeze(
    convection_fraction: FloatFieldIJ,
    surface_type: FloatFieldIJ,
    t: FloatField,
    liquid: FloatField,
    ice: FloatField,
):
    """Convert cloud liquid to ice or ice to liquid according to temperature.

    The phase change is limited by the available condensate and the latent-heat
    adjustment needed to keep temperature on the appropriate side of freezing.

    Args:
        convection_fraction (FloatFieldIJ): Fraction of the grid cell associated with convection.
        surface_type (FloatFieldIJ): Surface category used to diagnose the ice fraction.
        t (FloatField): Temperature in kelvin, updated for latent heating or cooling.
        liquid (FloatField): Cloud-liquid mixing ratio, updated by phase change.
        ice (FloatField): Cloud-ice mixing ratio, updated by phase change.
    """

    from __externals__ import DTIME

    with computation(FORWARD), interval(0, 1):
        latent_heat_fusion: FloatFieldIJ = MAPL_ALHS - MAPL_ALHL
        t_instant_freeze: FloatFieldIJ = MAPL_TICE + T_HOM  # Homogeneous freezing limit
        t_fast_melt: FloatFieldIJ = MAPL_TICE + 2.0  # Fast melt limit for surviving cloud ice

    with computation(PARALLEL), interval(...):
        if t <= MAPL_TICE:
            # FREEZING REGIME (t <= MAPL_TICE)

            # 1. Target ice deficit (new_ice_condensate)
            if t < t_instant_freeze:
                # Homogeneous regime: All liquid shatters instantly
                fraction_ice = 1.0
                phase_factor = 1.0
            else:
                # Mixed-phase regime: Follow the specified polynomial/curve
                fraction_ice = ice_fraction(t, convection_fraction, surface_type)
                phase_factor = 1.0 - exp(-DTIME / max(DTIME, TAUFRZ))
            target_ice = min(max(0.0, fraction_ice * (liquid + ice) - ice), liquid)

            # 2. Thermodynamic limit (prevent latent heating above freezing point)
            max_phase_change = max(0.0, (MAPL_TICE - t) * MAPL_CP / latent_heat_fusion)

            # 3. Apply relaxation timescale
            condensate_phase_changed = phase_factor * min(target_ice, max_phase_change)

            # 4. Update states (liquid -> ice, temp warms)
            ice = ice + condensate_phase_changed
            liquid = liquid - condensate_phase_changed
            t = t + (latent_heat_fusion * condensate_phase_changed) / MAPL_CP

        else:
            # MELTING REGIME (t > MAPL_TICE)

            # 1. Target melt (assuming 0% ice fraction above freezing)
            target_melt = ice

            # 2. Thermodynamic limit (prevent latent cooling below freezing point)
            max_phase_change = max(0.0, (t - MAPL_TICE) * MAPL_CP / latent_heat_fusion)

            # 3. Apply relaxation timescale
            if t > t_fast_melt:
                phase_factor = 1.0
            else:
                phase_factor = 1.0 - exp(-DTIME / max(DTIME, TAUMLT))
            condensate_phase_changed = phase_factor * min(target_melt, max_phase_change)

            # 4. Update states (ice -> liquid, temp cools)
            ice = ice - condensate_phase_changed
            liquid = liquid + condensate_phase_changed
            t = t - (latent_heat_fusion * condensate_phase_changed) / MAPL_CP


@function
def partition_double_gaussian_2(
    exner: float32,
    a: float32,
    beta: float32,
    rtqt: float32,
    t1pert: float32,
    t2pert: float32,
    sigt1: float32,
    sigt2: float32,
    qtbar: float32,
    qt1: float32,
    qt2: float32,
    sigqt1: float32,
    sigqt2: float32,
    w1: float32,
    w2: float32,
    qsat: float32,
    dqsat: float32,
):
    """Diagnose condensate, cloud fraction, and liquid-water flux from a double-Gaussian distribution.

    Args:
        exner (float32): Exner function.
        a (float32): Area weight used to combine the two plume distributions.
        beta (float32): Thermodynamic coefficient for the saturation adjustment.
        rtqt (float32): Correlation between temperature and total-water perturbations.
        t1pert (float32): Temperature perturbation for the first plume.
        t2pert (float32): Temperature perturbation for the second plume.
        sigt1 (float32): Temperature spread for the first plume.
        sigt2 (float32): Temperature spread for the second plume.
        qtbar (float32): Mean total-water mixing ratio.
        qt1 (float32): Total-water perturbation for the first plume.
        qt2 (float32): Total-water perturbation for the second plume.
        sigqt1 (float32): Total-water spread for the first plume.
        sigqt2 (float32): Total-water spread for the second plume.
        w1 (float32): Vertical velocity associated with the first plume.
        w2 (float32): Vertical velocity associated with the second plume.
        qsat (float32): Saturation specific humidity.
        dqsat (float32): Temperature sensitivity of saturation specific humidity.

    Returns:
        condensate (float32): cloud water content
        cloud_fraction (float32): cloud fraction
        liquid_water_flux (float32): vertical flux of cloud water content
    """
    internal_exner = float32(exner)
    internal_a = float32(a)
    internal_beta = float32(beta)
    internal_rtqt = float32(rtqt)
    internal_t1pert = float32(t1pert)
    internal_t2pert = float32(t2pert)
    internal_sigt1 = float32(sigt1)
    internal_sigt2 = float32(sigt2)
    internal_qtbar = float32(qtbar)
    internal_qt1 = float32(qt1)
    internal_qt2 = float32(qt2)
    internal_sigqt1 = float32(sigqt1)
    internal_sigqt2 = float32(sigqt2)
    internal_w1 = float32(w1)
    internal_w2 = float32(w2)
    internal_qsat = float32(qsat)
    internal_dqsat = float32(dqsat)

    sqrt2 = float32(1.4142135)
    sqrt2pi = float32(2.5066282)

    # Calculate saturation mixing ratio for plume 1
    qsat1 = float32(internal_qsat + internal_dqsat * internal_t1pert)
    cq = float32(1.0 / (1.0 + internal_beta * qsat1))
    ct = float32((1.0 + internal_beta * internal_qtbar) * internal_exner * (MAPL_CP / MAPL_ALHL) * internal_beta * internal_qsat * cq**2)
    s1 = float32(internal_qtbar + internal_qt1 - qsat1 * (1.0 + internal_beta * (internal_qtbar + internal_qt1)) * cq)
    sigs1 = float32(
        max(
            1e-6 * internal_qtbar,
            sqrt(ct**2 * internal_sigt1**2 + cq**2 * internal_sigqt1**2 - 2.0 * ct * cq * internal_sigt1 * internal_sigqt1 * internal_rtqt),
        )
    )
    cld1 = float32(0.5 * (1.0 + erf(s1 / (sqrt2 * sigs1))))
    qc1 = float32(max(0.0, s1 * cld1 + (sigs1 / sqrt2pi) * exp(-0.5 * (s1 / sigs1) ** 2)))

    if internal_a > 0.001:
        qsat2 = float32(internal_qsat + internal_dqsat * internal_t2pert)
        s2 = float32(internal_qtbar + internal_qt2 - qsat2 * (1.0 + internal_beta * (internal_qtbar + internal_qt2)) / (1.0 + internal_beta * qsat2))
        sigs2 = float32(
            max(
                1e-6 * internal_qtbar,
                sqrt(ct**2 * internal_sigt2**2 + cq**2 * internal_sigqt2**2 - 2.0 * ct * cq * internal_sigt2 * internal_sigqt2 * internal_rtqt),
            )
        )
        cld2 = float32(0.5 * (1.0 + erf(s2 / (sqrt2 * sigs2))))
        qc2 = float32(max(0.0, s2 * cld2 + (sigs2 / sqrt2pi) * exp(-0.5 * (s2 / sigs2) ** 2)))
    else:
        cld2 = cld1
        qc2 = qc1

    condensate = float32(qc1 * (1.0 - internal_a) + qc2 * internal_a)
    liquid_water_flux = float32((1.0 - internal_a) * internal_w1 * qc1 + internal_a * internal_w2 * qc2)
    cloud_fraction = float32((1.0 - internal_a) * cld1 + internal_a * cld2)

    return condensate, cloud_fraction, liquid_water_flux


@function
def pdfcondensate(
    pdfshape: Int,
    total_water_mean: Float,
    sigmaqt1: Float,
    sigmaqt2: Float,
    qstar: Float,
):
    """Compute mean condensate implied by a selected subgrid distribution.

    Args:
        pdfshape (Int): Selector for the subgrid distribution.
        total_water_mean (Float): Mean total-water mixing ratio.
        sigmaqt1 (Float): First distribution width.
        sigmaqt2 (Float): Second distribution width.
        qstar (Float): Saturation threshold used to determine condensate.

    Returns:
        Mean condensate.
    """
    qtmean_64: float64 = total_water_mean
    sigmaqt1_64: float64 = sigmaqt1
    sigmaqt2_64: float64 = sigmaqt2
    qstar_64: float64 = qstar

    condensate: float64 = 0.0
    if pdfshape == 1:
        if (qtmean_64 + sigmaqt1_64) < qstar_64:
            condensate = float64(0.0)
        elif qstar_64 > (qtmean_64 - sigmaqt1_64):
            if sigmaqt1_64 > 0.0:
                condensate = (min(qtmean_64 + sigmaqt1_64 - qstar_64, float64(2.0) * sigmaqt1_64) ** 2) / (float64(4.0) * sigmaqt1_64)
            else:
                condensate = qtmean_64 - qstar_64
        else:
            condensate = qtmean_64 - qstar_64
    elif pdfshape == 2:
        qtmode = qtmean_64 + (sigmaqt1_64 - sigmaqt2_64) / float64(2.0)
        qtmin = max(qtmode - sigmaqt1_64, float64(0.0))
        qtmax = qtmode + sigmaqt2_64
        if qtmax <= qstar_64:
            condensate = float64(0.0)
        elif qtmode <= qstar_64 and qstar_64 < qtmax:
            constB = float64(2.0) / ((qtmax - qtmin) * (qtmax - qtmode))
            cloudf = (qtmax - qstar_64) * (qtmax - qstar_64) / ((qtmax - qtmin) * (qtmax - qtmode))
            term1 = (qstar_64 * qstar_64 * qstar_64) / float64(3.0)
            term2 = (qtmax * qstar_64 * qstar_64) / float64(2.0)
            term3 = (qtmax * qtmax * qtmax) / float64(6.0)
            condensate = constB * (term1 - term2 + term3) - qstar_64 * cloudf
        elif qtmin <= qstar_64 and qstar_64 < qtmode:
            constA = float64(2.0) / ((qtmax - qtmin) * (qtmode - qtmin))
            cloudf = float64(1.0) - ((qstar_64 - qtmin) * (qstar_64 - qtmin) / ((qtmax - qtmin) * (qtmode - qtmin)))
            term1 = (qstar_64 * qstar_64 * qstar_64) / float64(3.0)
            term2 = (qtmin * qstar_64 * qstar_64) / float64(2.0)
            term3 = (qtmin * qtmin * qtmin) / float64(6.0)
            condensate = qtmean_64 - (constA * (term1 - term2 + term3)) - qstar_64 * cloudf
        elif qstar_64 <= qtmin:
            condensate = qtmean_64 - qstar_64
    return condensate


@function
def pdffrac(
    pdfshape: Int,
    total_water_mean: Float,
    sigmaqt1: Float,
    sigmaqt2: Float,
    qstar: Float,
):
    """Compute cloud fraction implied by a selected subgrid distribution.

    Args:
        pdfshape (Int): Selector for the subgrid distribution.
        total_water_mean (Float): Mean total-water mixing ratio.
        sigmaqt1 (Float): First distribution width.
        sigmaqt2 (Float): Second distribution width.
        qstar (Float): Saturation threshold used to determine cloud.

    Returns:
        Fraction of the distribution above the saturation threshold.
    """
    if pdfshape == 1:
        if (total_water_mean + sigmaqt1) < qstar:
            cloud_fraction = 0.0
        else:
            if sigmaqt1 > 0.0:
                cloud_fraction = min(total_water_mean + sigmaqt1 - qstar, 2.0 * sigmaqt1) / (2.0 * sigmaqt1)
            else:
                cloud_fraction = 1.0
    elif pdfshape == 2:
        qtmode = total_water_mean + (sigmaqt1 - sigmaqt2) / 3.0
        qtmin = max(qtmode - sigmaqt1, 0.0)
        qtmax = qtmode + sigmaqt2
        if qtmax <= qstar:
            cloud_fraction = 0.0
        elif qtmode <= qstar and qstar < qtmax:
            cloud_fraction = (qtmax - qstar) * (qtmax - qstar) / ((qtmax - qtmin) * (qtmax - qtmode))
        elif qtmin <= qstar and qstar < qtmode:
            cloud_fraction = 1.0 - ((qstar - qtmin) * (qstar - qtmin) / ((qtmax - qtmin) * (qtmode - qtmin)))
        elif qstar <= qtmin:
            cloud_fraction = 1.0

    return cloud_fraction


@function
def precalculate_double_gaussian_pdf(
    a: float32,
    tbar: float32,
    t2bar: float32,
    t3bar: float32,
    qt2bar: float32,
    qt3bar: float32,
    w2bar: float32,
    w3bar: float32,
):
    """Calculate double Gaussian PDF parameters. All parameters (input and output) and internals are expected to be 32 bit precision.

    Args:
        a (float32): Fractional area assigned to the first plume.
        tbar (float32): Mean temperature.
        t2bar (float32): Temperature variance.
        t3bar (float32): Temperature third moment.
        qt2bar (float32): Total-water variance.
        qt3bar (float32): Total-water third moment.
        w2bar (float32): Vertical-motion variance.
        w3bar (float32): Vertical-motion third moment.

    Returns:
        beta, rwqt, rwth, rtqt, t1, t2, sigt1, sigt2, qt1, qt2, sigqt1, sigqt2, w1, w2, sigw1, sigw2
    """

    # ensure inputs are 32 bit
    internal_a = float32(a)
    internal_tbar = float32(tbar)
    internal_t2bar = float32(t2bar)
    internal_t3bar = float32(t3bar)
    internal_qt2bar = float32(qt2bar)
    internal_qt3bar = float32(qt3bar)
    internal_w2bar = float32(w2bar)
    internal_w3bar = float32(w3bar)

    # calculate beta
    beta = float32((MAPL_RGAS / MAPL_RVAP) * (MAPL_ALHL / (MAPL_RGAS * internal_tbar)) * (MAPL_ALHL / (MAPL_CP * internal_tbar)))

    # If some skewness is present
    if internal_a > 0.001 and internal_a < 0.5 and (internal_qt3bar > 0.0 or internal_t3bar > 0.0 or internal_w3bar > 0.0):
        # Empirical adjustment to ensure realizability
        qt3bar_local = float32(min(internal_qt3bar, (sqrt(internal_qt2bar) * (0.6 + 1.5 * exp(-10.0 * internal_a))) ** 3))

        tmp = float32(1.0 - (1.0 - internal_a) - internal_a**3 / (1.0 - internal_a) ** 2)

        if tmp != 0.0:
            t2 = float32(abs(internal_t3bar / tmp) ** (1.0 / 3.0))
            w2 = float32(abs(internal_w3bar / tmp) ** (1.0 / 3.0))
            qt2 = float32(abs(qt3bar_local / tmp) ** (1.0 / 3.0))
        else:
            t2 = float32(abs(internal_t3bar) ** (1.0 / 3.0))
            w2 = float32(abs(internal_w3bar) ** (1.0 / 3.0))
            qt2 = float32(abs(qt3bar_local) ** (1.0 / 3.0))
        if internal_t3bar < 0.0:
            t2 = -t2
        if internal_w3bar < 0.0:
            w2 = -w2

        t1 = float32(internal_a * t2 / (internal_a - 1.0))
        w1 = float32(internal_a * w2 / (internal_a - 1.0))
        fac = float32(sqrt(internal_a / (1.0 - internal_a)))
        tmp = float32(max(0.0, internal_t2bar - (1.0 - internal_a) * t1**2 - internal_a * t2**2))
        sigt1 = float32(sqrt(tmp / (1.0 - internal_a + internal_a * fac)))
        sigt2 = float32(fac * sigt1)
        tmp = float32(max(0.0, internal_w2bar - (1.0 - internal_a) * w1**2 - internal_a * w2**2))
        sigw1 = float32(sqrt(tmp / (1.0 - internal_a + internal_a * fac)))
        sigw2 = float32(fac * sigw1)
    else:
        t1 = float32(0.0)
        t2 = float32(0.0)
        sigt1 = float32(sqrt(internal_t2bar))
        sigt2 = sigt1
        w1 = 0.0
        w2 = 0.0
        sigw1 = float32(sqrt(internal_w2bar))
        sigw2 = sigw1
        qt2 = 0.0

    if internal_a > 0.001 and internal_qt3bar > 0.0 and internal_a < 0.5:
        qt1 = float32(internal_a * qt2 / (internal_a - 1.0))
        fac = float32(sqrt(internal_a / (1.0 - internal_a)))
        tmp = float32(max(0.0, internal_qt2bar - (1.0 - internal_a) * qt1**2 - internal_a * qt2**2))
        sigqt1 = float32(sqrt(tmp / (1.0 - internal_a + internal_a * fac)))
        sigqt2 = float32(fac * sigqt1)
    else:
        qt1 = 0.0
        qt2 = 0.0
        sigqt1 = float32(sqrt(internal_qt2bar))
        sigqt2 = sigqt1

    # set coorelation coefficients
    rwqt = float32(0.0)
    rwth = float32(0.0)
    rtqt = float32(-0.2)
    return beta, rwqt, rwth, rtqt, t1, t2, sigt1, sigt2, qt1, qt2, sigqt1, sigqt2, w1, w2, sigw1, sigw2


@function
def redistribute_clouds_function(
    cloud_fraction: Float,
    convective_cloud_fraction: Float,
    convective_ice: Float,
    convective_liquid: Float,
    ice: Float,
    large_scale_cloud_fraction: Float,
    large_scale_ice: Float,
    large_scale_liquid: Float,
    liquid: Float,
    t: Float,
    vapor: Float,
):
    """Redistribute updated cloud condensate between two cloud categories.

    Preserves the convective share during growth, redistributes losses
    proportionally, and returns condensate to vapor if a cloud category becomes
    empty.

    Args:
        cloud_fraction (Float): Updated total cloud fraction.
        convective_cloud_fraction (Float): Convective cloud fraction.
        convective_ice (Float): Convective ice mixing ratio.
        convective_liquid (Float): Convective liquid mixing ratio.
        ice (Float): Updated total ice mixing ratio.
        large_scale_cloud_fraction (Float): Large-scale cloud fraction.
        large_scale_ice (Float): Large-scale ice mixing ratio.
        large_scale_liquid (Float): Large-scale liquid mixing ratio.
        liquid (Float): Updated total liquid mixing ratio.
        t (Float): Temperature, adjusted if condensate is returned to vapor.
        vapor (Float): Water-vapor mixing ratio, adjusted if condensate is returned.

    Returns:
        Updated cloud fractions, condensate, temperature, and vapor in argument order.
    """
    # internal parameter
    epsilon = 1.0e-15

    # 1. Liquid Growth vs. Decay Redistribution
    liquid_old = convective_liquid + large_scale_liquid
    if liquid < liquid_old:
        # DECAY: Microphysics consumed liquid. Reduce proportionally.
        if liquid_old > epsilon:
            f_cn = convective_liquid / liquid_old
            convective_liquid = liquid * f_cn
            large_scale_liquid = liquid * (1.0 - f_cn)
        else:
            convective_liquid = 0.0
            large_scale_liquid = 0.0
    else:
        # GROWTH: Microphysics created new liquid. All new mass is Large-Scale.
        # convective_liquid remains unchanged
        large_scale_liquid = liquid - convective_liquid

    # 2. Ice Growth vs. Decay Redistribution
    ice_old = convective_ice + large_scale_ice
    if ice < ice_old:
        # DECAY: Reduce proportionally
        if ice_old > epsilon:
            f_cn = convective_ice / ice_old
            convective_ice = ice * f_cn
            large_scale_ice = ice * (1.0 - f_cn)
        else:
            convective_ice = 0.0
            large_scale_ice = 0.0
    else:
        # GROWTH: All new ice is large-Scale
        # convective_ice remains unchanged
        large_scale_ice = ice - convective_ice

    # 3. Cloud Fraction Growth vs. Decay Redistribution
    # Assuming grid scale microphysics primarily changes the Large-Scale cloud (CLLS).
    if cloud_fraction <= 0.0:
        convective_cloud_fraction = 0.0
        large_scale_cloud_fraction = 0.0
    else:
        # If the new total cloud fraction is smaller than the convective core, the core must shrink
        if cloud_fraction < convective_cloud_fraction:
            convective_cloud_fraction = cloud_fraction
            large_scale_cloud_fraction = 0.0
        # Otherwise, convective_cloud_fraction remains rigid, and we back-calculate the new CLLS required to achieve the total CF using the overlap formula.
        else:
            if convective_cloud_fraction < 1.0:
                large_scale_cloud_fraction = (cloud_fraction - convective_cloud_fraction) / (1.0 - convective_cloud_fraction)
            else:
                large_scale_cloud_fraction = 0.0

    # Ensure cloud fractions are reasonable
    convective_cloud_fraction = max(0.0, min(convective_cloud_fraction, 1.0))
    large_scale_cloud_fraction = max(0.0, min(large_scale_cloud_fraction, 1.0))

    # 4. Clean up: Evaporate/Sublimate if clouds are completely gone
    if (large_scale_cloud_fraction <= 0.0) and (large_scale_liquid + large_scale_ice > 0.0):
        vapor = vapor + large_scale_liquid + large_scale_ice
        t = t - (ALHLBCP) * large_scale_liquid - (ALHSBCP) * large_scale_ice
        liquid = max(0.0, liquid - large_scale_liquid)
        ice = max(0.0, ice - large_scale_ice)
        large_scale_cloud_fraction = 0.0
        large_scale_liquid = 0.0
        large_scale_ice = 0.0

    if (convective_cloud_fraction <= 0.0) and (convective_liquid + convective_ice > 0.0):
        vapor = vapor + convective_liquid + convective_ice
        t = t - (ALHLBCP) * convective_liquid - (ALHSBCP) * convective_ice
        liquid = max(0.0, liquid - convective_liquid)
        ice = max(0.0, ice - convective_ice)
        convective_cloud_fraction = 0.0
        convective_liquid = 0.0
        convective_ice = 0.0

    return (
        cloud_fraction,
        convective_cloud_fraction,
        convective_ice,
        convective_liquid,
        ice,
        large_scale_cloud_fraction,
        large_scale_ice,
        large_scale_liquid,
        liquid,
        t,
        vapor,
    )


def sublimate(
    convection_fraction: FloatFieldIJ,
    p_mb: FloatField,
    t: FloatField,
    vapor: FloatField,
    rh_crit: FloatField,
    liquid: FloatField,
    ice: FloatField,
    cloud_fraction: FloatField,
    saturation_specific_humidity: FloatField,
    concentration_ice: FloatField,
):
    """Sublimate cloud ice when humidity falls below the critical value.

    Updates vapor, ice, temperature, and cloud fraction to account for the
    sublimated condensate.

    Args:
        convection_fraction (FloatFieldIJ): Fraction of the grid cell associated with convection.
        p_mb (FloatField): Pressure in millibars.
        t (FloatField): Temperature in kelvin.
        vapor (FloatField): Water-vapor mixing ratio.
        rh_crit (FloatField): Critical relative humidity for sublimation.
        liquid (FloatField): Cloud-liquid mixing ratio.
        ice (FloatField): Cloud-ice mixing ratio.
        cloud_fraction (FloatField): Cloud fraction affected by sublimation.
        saturation_specific_humidity (FloatField): Saturation specific humidity over ice.
        concentration_ice (FloatField): Ice-particle number concentration.
    """
    from __externals__ import CCI_EVAP_EFF, DTIME, ICE_RADII_PARAM

    # SUBLIMATION OF CLOUD WATER - DelGenio et al (1996, J. Clim., 9, 270-303) formulation (Eq.s 15-17)

    with computation(PARALLEL), interval(...):
        es = 100.0 * p_mb * saturation_specific_humidity / (EPSILON + (1.0 - EPSILON) * saturation_specific_humidity)  # (100's <-^ convert from mbar to Pa)

        rh_limited = min(vapor / saturation_specific_humidity, 1.00)

        k1 = (MAPL_ALHS**2) * RHO_I / (K_COND * MAPL_RVAP * (t**2))
        k2 = MAPL_RVAP * t * RHO_I / (DIFFU * (1000.0 / p_mb) * es)

        radius = 0.0
        if ice > 0.0:
            radius = cloud_effective_radius_ice(p_mb, t, ice, ICE_RADII_PARAM, concentration_ice, convection_fraction)

        if rh_limited < rh_crit and radius > 0.0:
            subl = CCI_EVAP_EFF * ice * DTIME * (rh_crit - rh_limited) / ((k1 + k2) * radius**2)
            subl = max(0.0, min(subl, ice))
        else:
            subl = 0.0

        total_condensate = ice + liquid
        if total_condensate > 0.0:
            cloud_fraction = max(0.0, min(1.0, cloud_fraction * (total_condensate - subl) / total_condensate))

        vapor = vapor + subl
        ice = ice - subl
        t = t - (MAPL_ALHS / MAPL_CP) * subl
