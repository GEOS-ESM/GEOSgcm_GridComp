import dataclasses

from ndsl import Local, LocalState, NDSLRuntime, Quantity, QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM
from ndsl.dsl.gt4py import FORWARD, PARALLEL, computation, exp, float32, float64, interval
from ndsl.dsl.typing import Float, FloatField, FloatField64, FloatFieldIJ

from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.config import GFDLMPV3CloudMPConfig, GFDLMPV3NamelistConfig, GFDLMPV3TableL3xL10, GFDLMPV3TableL5, GFDLMPV3TableL20
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.constants import CFMIN, QCMIN, QPMIN, RHOW
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.saturation_table_functions import saturation_specific_humidity
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.saturation_tables import GFDLMPV3SaturationTable, GFDLMPV3Tables
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.shared import (
    accretion_2d,
    accretion_3d,
    calc_mhc_lhc,
    calc_particle_concentration,
    linear_prof,
    moist_heat_capacity_3,
    p_sublimation,
    update_hydrometeors,
    update_hydrometeors_and_temperature,
)
from pyMoist.microphysics.gfdl_1m.state import GFDL1MState


def evaporation(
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
    h_var: FloatField,
    revap: FloatField,
    mpper: FloatFieldIJ,
    CREVP: GFDLMPV3TableL5,
    table_0: GFDLMPV3SaturationTable,
    dtable_0: GFDLMPV3SaturationTable,
):
    """rain evaporation to form water vapor, Lin et al. (1983)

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
        h_var (FloatField): Input field for horizontal moisture variance.
        revap (FloatField)
        mpper (FloatFieldIJ)
        CREVP (GFDLMPV3TableL5)
        table_0 (GFDLMPV3SaturationTable): Input lookup table for saturation-table values.
        dtable_0 (GFDLMPV3SaturationTable): Input lookup table for saturation-table difference values.
    """
    from __externals__ import (
        BLINR,
        C1_ICE,
        C1_LIQ,
        C1_VAP,
        CONV_FACTOR,
        D1_ICE,
        D1_VAP,
        DT,
        LI00,
        LI20,
        LV00,
        MUR,
        RHC_REVAP,
        T_WFR,
        TAU_REVP,
        USE_ENHANCED_DRY_EVAP,
        USE_RHC_REVAP,
    )

    with computation(FORWARD), interval(0, 1):
        # time-scale factor
        fac_revp: FloatFieldIJ = 1.0
        if TAU_REVP > 1e-6:
            fac_revp = 1.0 - exp(-DT / TAU_REVP)

    with computation(PARALLEL), interval(...):
        # initialize 64 bit internals
        cvm: float64 = 0.0
        total_energy: float64 = 0.0

    with computation(PARALLEL), interval(...):
        # calculate moist heat capacity and latent heat coefficients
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

    with computation(FORWARD), interval(...):
        if t > T_WFR and rain > QPMIN:
            mhc = moist_heat_capacity_3(vapor + liquid, rain, total_solid, C1_VAP, C1_LIQ, C1_ICE)
            t_in = float32((t * cvm - LV00 * liquid) / mhc)

            # calculate supersaturation and subgrid variability of water
            precipitation = vapor + liquid
            sat_spec_humidity, dsat_spec_humiditydt = saturation_specific_humidity(t_in, density, table_0, dtable_0)
            dvapor = sat_spec_humidity - vapor

            dqh = max(liquid, h_var * max(precipitation, QCMIN))
            dqh = min(dqh, 0.2 * precipitation)
            q_minus = precipitation - dqh
            q_plus = precipitation + dqh

            # rain evaporation

            if dvapor > 0.0 and sat_spec_humidity > q_minus:

                if sat_spec_humidity > q_plus:
                    dcondensate = sat_spec_humidity - precipitation
                else:
                    dcondensate = 0.25 * (sat_spec_humidity - q_minus) ** 2 / dqh
                condensate_x_density = rain * density
                t_squared = t_in * t_in
                sink = p_sublimation(
                    t_squared,
                    dcondensate,
                    condensate_x_density,
                    sat_spec_humidity,
                    density,
                    density_factor,
                    BLINR,
                    MUR,
                    lcpk,
                    cvm,
                    CREVP,
                )
                sink = min(rain, min(DT * fac_revp * sink, dvapor / (1.0 + lcpk * dsat_spec_humiditydt)))

                # -----------------------------------------------------------------------
                # Enhanced scale-aware rain evaporation in dry environmental air.
                # Target grid-mean RH scales with grid resolution via h_var (rhcrit).
                # At 1km (h_var=0.0): evaporates until grid box is 100% saturated.
                # At 100km (h_var=0.3): evaporates until grid box is 70% saturated.
                # -----------------------------------------------------------------------
                if USE_ENHANCED_DRY_EVAP:
                    # True scale-aware target RH based on subgrid moisture variance
                    rh_rain = max(0.70, 1.0 - h_var)
                    # Calculate total mass NEEDED to hit the target RH threshold (Units: kg/kg)
                    tmp = max((rh_rain * sat_spec_humidity - vapor), 0.0) / (1.0 + lcpk * dsat_spec_humiditydt)
                    # Apply the dimensionless timescale factor so it doesn't evaporate instantly
                    # (Units: dimensionless * kg/kg = kg/kg)
                    tmp = fac_revp * tmp
                    # Bound by the actual rain available (Units: kg/kg)
                    tmp = min(rain, tmp)
                    # Update the final sink amount (Units: kg/kg)
                    sink = max(sink, tmp)

                # use RH cap for rain evaporation
                if USE_RHC_REVAP:
                    rh_tem = precipitation / sat_spec_humidity
                    if rh_tem >= RHC_REVAP:
                        sink = 0.0

                tmp = sink * dry_dp * CONV_FACTOR

                mpper = mpper + tmp

                # 3D re-evaporation export
                revap = revap + tmp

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
                    drain=-sink,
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


def accretion(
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
    terminal_fall_liquid: FloatField,
    terminal_fall_rain: FloatField,
    mppxr: FloatFieldIJ,
    ACC: GFDLMPV3TableL20,
    ACCO: GFDLMPV3TableL3xL10,
):
    """rain accretion with cloud water, Lin et al. (1983)

    Args:
        t (FloatField64): Input field for air temperature.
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
        terminal_fall_liquid (FloatField)
        terminal_fall_rain (FloatField)
        mppxr (FloatFieldIJ)
        ACC (GFDLMPV3TableL20)
        ACCO (GFDLMPV3TableL3xL10)
    """
    from __externals__ import BLINR, CONV_FACTOR, CRACW, DO_3D_ACC_CLIQ, DT, MUR, T_WFR, VDIFFFLAG

    with computation(FORWARD), interval(...):
        if t > T_WFR and rain > QPMIN and liquid > QCMIN:

            condensate_x_density = rain * density
            if DO_3D_ACC_CLIQ:
                sink = DT * accretion_3d(
                    v1=terminal_fall_rain,
                    v2=terminal_fall_liquid,
                    condensate_1=liquid,
                    condensate_2=rain,
                    density=density,
                    c=CRACW,
                    acc1=ACC.A[8],
                    acc2=ACC.A[9],
                    acco=ACCO,
                    acco_column=4,
                    VDIFFFLAG=VDIFFFLAG,
                )
            else:
                sink = DT * accretion_2d(
                    condensate_x_density=condensate_x_density,
                    density_factor=density_factor,
                    c=CRACW,
                    blin=BLINR,
                    mu=MUR,
                )
                sink = sink / (1.0 + sink) * liquid
            mppxr = mppxr + sink * dry_dp * CONV_FACTOR

            vapor, ice, liquid, graupel, rain, snow, cloud_fraction = update_hydrometeors(
                cloud_fraction=cloud_fraction,
                vapor=vapor,
                ice=ice,
                liquid=liquid,
                graupel=graupel,
                rain=rain,
                snow=snow,
                dvapor=0.0,
                dice=0.0,
                dliquid=-sink,
                dgraupel=0.0,
                drain=sink,
                dsnow=0.0,
            )


def autoconversion_part_1(
    liquid: FloatField,
    liquid_internal: FloatField,
    cloud_fraction: FloatField,
    cloud_fraction_internal: FloatField,
):
    """Convert grid-mean cloud liquid to in-cloud liquid using the selected cloud-fraction treatment.

    Args:
        liquid (FloatField): Input field for cloud-liquid mixing ratio.
        liquid_internal (FloatField)
        cloud_fraction (FloatField)
        cloud_fraction_internal (FloatField)
    """

    from __externals__ import IN_CLOUD_LIQ

    with computation(PARALLEL), interval(...):
        # Use In-Cloud condensates with scale-aware blending
        if IN_CLOUD_LIQ:
            # Enforce minimum bound to prevent vanishing values
            cloud_fraction_internal = max(cloud_fraction, CFMIN)
        else:
            cloud_fraction_internal = 1.0

        liquid_internal = liquid / cloud_fraction_internal


def autoconversion_part_2(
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
    liquid_internal: FloatField,
    dliquid_internal: FloatField,
    cloud_fraction_internal: FloatField,
    ccn: FloatField,
    mppar: FloatFieldIJ,
    cpaut: FloatFieldIJ,
    factor_rc: FloatFieldIJ,
):
    """cloud water to rain autoconversion, Hong et al. (2004)

    Args:
        t (FloatField64): Input field for air temperature.
        dry_dp (FloatField): Input field for dry-air pressure thickness.
        density (FloatField): Input field for air density.
        vapor (FloatField): Input/output field for water-vapor mixing ratio.
        ice (FloatField): Input/output field for cloud-ice mixing ratio.
        liquid (FloatField): Input/output field for cloud-liquid mixing ratio.
        graupel (FloatField): Input/output field for graupel mixing ratio.
        rain (FloatField): Input/output field for rain mixing ratio.
        snow (FloatField): Input/output field for snow mixing ratio.
        cloud_fraction (FloatField)
        liquid_internal (FloatField)
        dliquid_internal (FloatField): Input/output field for tendency of liquid internal.
        cloud_fraction_internal (FloatField)
        ccn (FloatField): Output field for cloud-condensation-nuclei concentration.
        mppar (FloatFieldIJ)
        cpaut (FloatFieldIJ): Input field for autoconversion rate.
        factor_rc (FloatFieldIJ): Input field for autoconversion threshold factor.
    """
    from __externals__ import C_PAUT_SCHEME, CCN_EXPONENT, CONV_FACTOR, DO_PSD_WATER_NUM, DT, IRAIN_F, LIQUID_EXPONENT, MUW, PCAW, PCBW, QL0_MAX, T_WFR

    with computation(FORWARD), interval(...):
        if IRAIN_F == 0:

            if t > T_WFR and liquid_internal > QCMIN:

                if DO_PSD_WATER_NUM:
                    ccn = calc_particle_concentration(liquid_internal, density, MUW, PCAW, PCBW)
                    ccn = ccn / density

                condensate = factor_rc * ccn
                dliquid_internal = min(max(QCMIN, dliquid_internal), 0.5 * liquid_internal)
                dcondensate = 0.5 * (liquid_internal + dliquid_internal - condensate)

                if dcondensate > 0.0:

                    if C_PAUT_SCHEME == 1:
                        c_praut = float32(cpaut * (ccn * RHOW) ** float64(CCN_EXPONENT))
                        sink = float32(min(dcondensate, DT * c_praut * density * liquid_internal ** float64(LIQUID_EXPONENT)))
                    else:
                        ccn_base = max(ccn * density, 25.0e6) / 1.0e6
                        c_praut = float32(cpaut * ccn_base ** float64(CCN_EXPONENT))
                        sink = float32(min(dcondensate, DT * c_praut * density * liquid_internal ** float64(LIQUID_EXPONENT)))
                    sink = min(QL0_MAX, min(liquid_internal, sink)) * cloud_fraction_internal
                    mppar = mppar + sink * dry_dp * CONV_FACTOR

                    vapor, ice, liquid, graupel, rain, snow, cloud_fraction = update_hydrometeors(
                        cloud_fraction=cloud_fraction,
                        vapor=vapor,
                        ice=ice,
                        liquid=liquid,
                        graupel=graupel,
                        rain=rain,
                        snow=snow,
                        dvapor=0.0,
                        dice=0.0,
                        dliquid=-sink,
                        dgraupel=0.0,
                        drain=sink,
                        dsnow=0.0,
                    )

    with computation(FORWARD), interval(...):
        if IRAIN_F == 1:
            if t > T_WFR and liquid_internal > QCMIN:

                if DO_PSD_WATER_NUM:
                    ccn = calc_particle_concentration(liquid_internal, density, MUW, PCAW, PCBW)
                    ccn = ccn / density

                condensate = factor_rc * ccn
                dcondensate = liquid_internal - condensate

                if dcondensate > 0.0:
                    c_praut = float32(cpaut * (ccn * RHOW) ** float64(CCN_EXPONENT))
                    sink = float32(min(dcondensate, DT * c_praut * density * liquid_internal ** float64(LIQUID_EXPONENT)))

                    sink = min(QL0_MAX, min(liquid_internal, sink)) * cloud_fraction_internal
                    mppar = mppar + sink * dry_dp * CONV_FACTOR

                    vapor, ice, liquid, graupel, rain, snow, cloud_fraction = update_hydrometeors(
                        cloud_fraction=cloud_fraction,
                        vapor=vapor,
                        ice=ice,
                        liquid=liquid,
                        graupel=graupel,
                        rain=rain,
                        snow=snow,
                        dvapor=0.0,
                        dice=0.0,
                        dliquid=-sink,
                        dgraupel=0.0,
                        drain=sink,
                        dsnow=0.0,
                    )


@dataclasses.dataclass
class WarmRainLocals(LocalState):
    """Temporary in-cloud liquid and cloud-fraction fields for the warm-rain calculations."""

    cloud_fraction_internal: Local = dataclasses.field(
        metadata={
            "name": "cloud_fraction_internal",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    dliquid_internal: Local = dataclasses.field(
        metadata={
            "name": "dliquid_internal",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    liquid_internal: Local = dataclasses.field(
        metadata={
            "name": "liquid_internal",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )


class WarmRain(NDSLRuntime):
    """Apply MP3 warm-rain conversion and accretion processes."""

    def __init__(
        self,
        stencil_factory: StencilFactory,
        quantity_factory: QuantityFactory,
        saturation_tables: GFDLMPV3Tables,
        mp_config: GFDLMPV3CloudMPConfig,
        mp_namelist: GFDLMPV3NamelistConfig,
        CONV_FACTOR: Float,
        DRIVER_DT: Float,
    ):
        # initialize NDSLRuntime parent class
        super().__init__(stencil_factory)

        # make config and saturation tables visible at runtime
        self._mp_config = mp_config
        self._mp_namelist = mp_namelist
        self._saturation_tables = saturation_tables
        # NOTE: This is an orchestration workaround. Direct call to `self._saturation_tables.X`
        # fails closure capture for argument reconstruction at call time.
        self._table_0 = self._saturation_tables.table_0
        self._dtable_0 = self._saturation_tables.dtable_0

        # initialize locals for warm rain
        self._warm_rain_locals = WarmRainLocals.make_locals(quantity_factory)

        # construct stencils
        self._evaporation = stencil_factory.from_dims_halo(
            func=evaporation,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "BLINR": mp_namelist.BLINR,
                "C1_ICE": mp_config.C1_ICE,
                "C1_LIQ": mp_config.C1_LIQ,
                "C1_VAP": mp_config.C1_VAP,
                "CONV_FACTOR": CONV_FACTOR,
                "D1_ICE": mp_config.D1_ICE,
                "D1_VAP": mp_config.D1_VAP,
                "DT": DRIVER_DT,
                "LI00": mp_config.LI00,
                "LI20": mp_config.LI20,
                "LV00": mp_config.LV00,
                "MUR": mp_namelist.MUR,
                "RHC_REVAP": mp_namelist.RHC_REVAP,
                "TAU_REVP": mp_namelist.TAU_REVP,
                "T_WFR": mp_config.T_WFR,
                "USE_ENHANCED_DRY_EVAP": mp_namelist.USE_ENHANCED_DRY_EVAP,
                "USE_RHC_REVAP": mp_namelist.USE_RHC_REVAP,
            },
        )
        self._accretion = stencil_factory.from_dims_halo(
            func=accretion,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "BLINR": mp_namelist.BLINR,
                "CONV_FACTOR": CONV_FACTOR,
                "CRACW": mp_config.CRACW,
                "DO_3D_ACC_CLIQ": mp_namelist.DO_3D_ACC_CLIQ,
                "DT": DRIVER_DT,
                "MUR": mp_namelist.MUR,
                "T_WFR": mp_config.T_WFR,
                "VDIFFFLAG": mp_namelist.VDIFFFLAG,
            },
        )
        self._autoconversion_part_1 = stencil_factory.from_dims_halo(
            func=autoconversion_part_1,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"IN_CLOUD_LIQ": mp_namelist.IN_CLOUD_LIQ},
        )
        self._linear_prof = stencil_factory.from_dims_halo(
            func=linear_prof,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"Z_SLOPE": mp_namelist.Z_SLOPE_LIQ},
        )
        self._autoconversion_part_2 = stencil_factory.from_dims_halo(
            func=autoconversion_part_2,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "CCN_EXPONENT": mp_config.CCN_EXPONENT,
                "CONV_FACTOR": CONV_FACTOR,
                "C_PAUT_SCHEME": mp_namelist.C_PAUT_SCHEME,
                "DO_PSD_WATER_NUM": mp_namelist.DO_PSD_WATER_NUM,
                "DT": DRIVER_DT,
                "IN_CLOUD_LIQ": mp_namelist.IN_CLOUD_LIQ,
                "IRAIN_F": mp_namelist.IRAIN_F,
                "LIQUID_EXPONENT": mp_config.LIQUID_EXPONENT,
                "MUW": mp_namelist.MUW,
                "PCAW": mp_config.PCAW,
                "PCBW": mp_config.PCBW,
                "QL0_MAX": mp_namelist.QL0_MAX,
                "T_WFR": mp_config.T_WFR,
            },
        )

    def __call__(
        self,
        state: GFDL1MState,
        gfdl_mp_v3_ccn: Quantity,
        gfdl_mp_v3_cloud_fraction: Quantity,
        gfdl_mp_v3_cpaut: Quantity,
        gfdl_mp_v3_density: Quantity,
        gfdl_mp_v3_density_factor: Quantity,
        gfdl_mp_v3_dry_dp: Quantity,
        gfdl_mp_v3_factor_rc: Quantity,
        gfdl_mp_v3_h_var: Quantity,
        gfdl_mp_v3_mixing_ratio_graupel: Quantity,
        gfdl_mp_v3_mixing_ratio_ice: Quantity,
        gfdl_mp_v3_mixing_ratio_liquid: Quantity,
        gfdl_mp_v3_mixing_ratio_rain: Quantity,
        gfdl_mp_v3_mixing_ratio_snow: Quantity,
        gfdl_mp_v3_mixing_ratio_vapor: Quantity,
        gfdl_mp_v3_mppar: Quantity,
        gfdl_mp_v3_mpper: Quantity,
        gfdl_mp_v3_mppxr: Quantity,
        gfdl_mp_v3_t: Quantity,
        mp_full_terminal_velocity_liquid: Quantity,
        mp_full_terminal_velocity_rain: Quantity,
    ):
        # -----------------------------------------------------------------------
        # rain evaporation to form water vapor
        # -----------------------------------------------------------------------
        self._evaporation(
            t=gfdl_mp_v3_t,
            dry_dp=gfdl_mp_v3_dry_dp,
            density=gfdl_mp_v3_density,
            density_factor=gfdl_mp_v3_density_factor,
            vapor=gfdl_mp_v3_mixing_ratio_vapor,
            ice=gfdl_mp_v3_mixing_ratio_ice,
            liquid=gfdl_mp_v3_mixing_ratio_liquid,
            graupel=gfdl_mp_v3_mixing_ratio_graupel,
            rain=gfdl_mp_v3_mixing_ratio_rain,
            snow=gfdl_mp_v3_mixing_ratio_snow,
            cloud_fraction=gfdl_mp_v3_cloud_fraction,
            h_var=gfdl_mp_v3_h_var,
            revap=state.non_anvil_large_scale.evaporation,
            mpper=gfdl_mp_v3_mpper,
            # tables
            CREVP=self._mp_config.CREVP,
            table_0=self._table_0,
            dtable_0=self._dtable_0,
        )

        # -----------------------------------------------------------------------
        # rain accretion with cloud water
        # -----------------------------------------------------------------------
        self._accretion(
            t=gfdl_mp_v3_t,
            dry_dp=gfdl_mp_v3_dry_dp,
            density=gfdl_mp_v3_density,
            density_factor=gfdl_mp_v3_density_factor,
            vapor=gfdl_mp_v3_mixing_ratio_vapor,
            ice=gfdl_mp_v3_mixing_ratio_ice,
            liquid=gfdl_mp_v3_mixing_ratio_liquid,
            graupel=gfdl_mp_v3_mixing_ratio_graupel,
            rain=gfdl_mp_v3_mixing_ratio_rain,
            snow=gfdl_mp_v3_mixing_ratio_snow,
            cloud_fraction=gfdl_mp_v3_cloud_fraction,
            terminal_fall_liquid=mp_full_terminal_velocity_liquid,
            terminal_fall_rain=mp_full_terminal_velocity_rain,
            mppxr=gfdl_mp_v3_mppxr,
            # tables
            ACC=self._mp_config.ACC,
            ACCO=self._mp_config.ACCO,
        )

        # -----------------------------------------------------------------------
        # cloud water to rain autoconversion
        # -----------------------------------------------------------------------
        self._autoconversion_part_1(
            liquid=gfdl_mp_v3_mixing_ratio_liquid,
            liquid_internal=self._warm_rain_locals.liquid_internal,
            cloud_fraction=gfdl_mp_v3_cloud_fraction,
            cloud_fraction_internal=self._warm_rain_locals.cloud_fraction_internal,
        )

        if self._mp_namelist.IRAIN_F == 0:
            self._linear_prof(
                precipitate=self._warm_rain_locals.liquid_internal,
                dm=self._warm_rain_locals.dliquid_internal,
                h_var=gfdl_mp_v3_h_var,
            )

        self._autoconversion_part_2(
            t=gfdl_mp_v3_t,
            dry_dp=gfdl_mp_v3_dry_dp,
            density=gfdl_mp_v3_density,
            vapor=gfdl_mp_v3_mixing_ratio_vapor,
            ice=gfdl_mp_v3_mixing_ratio_ice,
            liquid=gfdl_mp_v3_mixing_ratio_liquid,
            graupel=gfdl_mp_v3_mixing_ratio_graupel,
            rain=gfdl_mp_v3_mixing_ratio_rain,
            snow=gfdl_mp_v3_mixing_ratio_snow,
            cloud_fraction=gfdl_mp_v3_cloud_fraction,
            liquid_internal=self._warm_rain_locals.liquid_internal,
            dliquid_internal=self._warm_rain_locals.dliquid_internal,
            cloud_fraction_internal=self._warm_rain_locals.cloud_fraction_internal,
            ccn=gfdl_mp_v3_ccn,
            mppar=gfdl_mp_v3_mppar,
            cpaut=gfdl_mp_v3_cpaut,
            factor_rc=gfdl_mp_v3_factor_rc,
        )
