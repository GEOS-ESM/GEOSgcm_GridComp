import dataclasses

from ndsl import Local, LocalState, NDSLRuntime, Quantity, QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM
from ndsl.dsl.gt4py import FORWARD, computation, exp, float32, interval
from ndsl.dsl.typing import Float, Float64, FloatField, FloatField64, FloatFieldIJ

from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.config import GFDLMPV3CloudMPConfig, GFDLMPV3NamelistConfig
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.constants import CFMIN, QCMIN, QVMIN
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.saturation_table_functions import saturation_specific_humidity
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.saturation_tables import GFDLMPV3SaturationTable, GFDLMPV3Tables
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.shared import (
    calc_mhc_lhc_wrapper,
    moist_heat_capacity_3,
    p_bigg,
    p_complete_freezing,
    p_graupel_deposition_and_sublimation,
    p_ice_deposition_and_sublimation,
    p_snow_deposition_and_sublimation,
    p_wbf,
    update_hydrometeors_and_temperature,
)
from pyMoist.microphysics.gfdl_1m.state import GFDL1MState


def p_instant(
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
    h_var: FloatField,
    cvm: FloatField64,
    icpk: FloatField,
    lcpk: FloatField,
    tcpk: FloatField,
    tcp3: FloatField,
    total_energy: FloatField64,
    mppd1: FloatFieldIJ,
    mppe1: FloatFieldIJ,
    mpps1: FloatFieldIJ,
    one_minus_sigma: FloatFieldIJ,
    table_0: GFDLMPV3SaturationTable,
    table_2: GFDLMPV3SaturationTable,
    dtable_0: GFDLMPV3SaturationTable,
    dtable_2: GFDLMPV3SaturationTable,
):
    """instant processes (include deposition, evaporation, and sublimation)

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
        h_var (FloatField): Input field for horizontal moisture variance.
        cvm (FloatField64): Output field for moist-air heat capacity.
        icpk (FloatField): Output field for ice latent-heat coefficient.
        lcpk (FloatField): Output field for liquid latent-heat coefficient.
        tcpk (FloatField): Output field for temperature-dependent phase-change coefficient.
        tcp3 (FloatField): Output field for third temperature coefficient.
        total_energy (FloatField64)
        mppd1 (FloatFieldIJ)
        mppe1 (FloatFieldIJ)
        mpps1 (FloatFieldIJ)
        one_minus_sigma (FloatFieldIJ): Input field for scale-dependence factor.
        table_0 (GFDLMPV3SaturationTable): Input lookup table for saturation-table values.
        table_2 (GFDLMPV3SaturationTable): Input lookup table for saturation-table values.
        dtable_0 (GFDLMPV3SaturationTable): Input lookup table for saturation-table difference values.
        dtable_2 (GFDLMPV3SaturationTable): Input lookup table for saturation-table difference values.
    """
    from __externals__ import (
        C1_ICE,
        C1_LIQ,
        C1_VAP,
        CONV_FACTOR,
        D1_ICE,
        D1_VAP,
        DO_EVAP_TIMESCALE,
        DT,
        LI00,
        LI20,
        LV00,
        RH_FAC_EVAP,
        RH_INC,
        RHC_CEVAP,
        T_MIN,
        T_PSC,
        T_SUB,
        T_WFR,
        TAU_L2V,
        USE_RHC_CEVAP,
    )

    with computation(FORWARD), interval(0, 1):
        fac_l2v: FloatFieldIJ = 1.0 - exp(-DT / TAU_L2V)

    with computation(FORWARD), interval(...):
        # -----------------------------------------------------------------------
        # instant deposit all water vapor to cloud ice when temperature is super low
        # -----------------------------------------------------------------------

        if t < T_PSC:
            is_psc = t >= T_MIN

            subl = max(vapor - QCMIN, 0.0)
            mppd1 = mppd1 + subl * dry_dp * CONV_FACTOR

            t, vapor, ice, liquid, graupel, rain, snow, cloud_fraction, cvm, total_energy, lcpk, icpk, tcpk, tcp3 = update_hydrometeors_and_temperature(
                cloud_fraction=cloud_fraction,
                vapor=vapor,
                ice=ice,
                liquid=liquid,
                graupel=graupel,
                rain=rain,
                snow=snow,
                dvapor=-subl,
                dice=subl,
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
                C1_ICE=C1_ICE,
                C1_LIQ=C1_LIQ,
            )

            if is_psc:
                cloud_fraction = 1.0
            else:
                cloud_fraction = max(0.0, min(1.0, 1.0 - QCMIN / max(ice, QCMIN)))
                if cloud_fraction < CFMIN:
                    # remove clouds and qi if qa is too small
                    cloud_fraction = 0.0
                    subl = ice
                    mppd1 = mppd1 - subl * dry_dp * CONV_FACTOR
                    t, vapor, ice, liquid, graupel, rain, snow, cloud_fraction, cvm, total_energy, lcpk, icpk, tcpk, tcp3 = update_hydrometeors_and_temperature(
                        cloud_fraction=cloud_fraction,
                        vapor=vapor,
                        ice=ice,
                        liquid=liquid,
                        graupel=graupel,
                        rain=rain,
                        snow=snow,
                        dvapor=subl,
                        dice=-subl,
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
                        C1_ICE=C1_ICE,
                        C1_LIQ=C1_LIQ,
                    )

        # -----------------------------------------------------------------------
        # instant evaporation / sublimation of all clouds when rh < rh_adj
        # -----------------------------------------------------------------------

        combined_precip = vapor + liquid + ice
        t_in = float32(
            (total_energy - LV00 * combined_precip + LI00 * (snow + graupel)) / moist_heat_capacity_3(combined_precip, rain, snow + graupel, C1_VAP, C1_LIQ, C1_ICE)
        )

        if t_in > T_SUB + 6.0 and t >= T_PSC:

            # initialize to 0s
            evap = 0.0
            subl = 0.0

            rh_adj = 1.0 - h_var - RH_INC
            ice_saturation_humidity, _ = saturation_specific_humidity(t_in, density, table_2, dtable_2)
            rh = combined_precip / ice_saturation_humidity
            if rh < rh_adj:
                # instant evap of all liquid & ice
                evap = liquid
                subl = ice
            else:
                # partial evap of liquid
                t_in = float32(t)
                liquid_saturation_humidity, dliquid_saturation_humidity = saturation_specific_humidity(t_in, density, table_0, dtable_0)
                dliquid = liquid_saturation_humidity - vapor
                if dliquid > QVMIN:
                    if DO_EVAP_TIMESCALE:
                        factor = min(1.0, fac_l2v * (RH_FAC_EVAP * dliquid / liquid_saturation_humidity))
                    else:
                        factor = 1.0

                    evap = min(liquid, factor * liquid / (1.0 + tcp3 * dliquid_saturation_humidity))
                    # -----------------------------------------------------------------------
                    # use RH cap for cloud evaporation
                    # -----------------------------------------------------------------------
                    if USE_RHC_CEVAP:
                        rh_tem = combined_precip / liquid_saturation_humidity
                        if rh_tem >= RHC_CEVAP:
                            evap = 0.0
                    # endif
                # endif
                # nothing for ice
                subl = 0.0

            evap = evap * one_minus_sigma  # resolution dependent evap 0:1 coarse:fine
            subl = subl * one_minus_sigma  # resolution dependent subl 0:1 coarse:fine

            mppe1 = mppe1 + evap * dry_dp * CONV_FACTOR
            mpps1 = mpps1 + subl * dry_dp * CONV_FACTOR

            t, vapor, ice, liquid, graupel, rain, snow, cloud_fraction, cvm, total_energy, lcpk, icpk, tcpk, tcp3 = update_hydrometeors_and_temperature(
                cloud_fraction=cloud_fraction,
                vapor=vapor,
                ice=ice,
                liquid=liquid,
                graupel=graupel,
                rain=rain,
                snow=snow,
                dvapor=evap + subl,
                dice=-subl,
                dliquid=-evap,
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
                C1_ICE=C1_ICE,
                C1_LIQ=C1_LIQ,
            )


@dataclasses.dataclass
class SubgridProcessesLocals(LocalState):
    """Intermediate heat-capacity, latent-heat, and energy fields for MP3 subgrid processes."""

    cvm: Local = dataclasses.field(
        metadata={
            "name": "cvm",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float64,
        }
    )
    icpk: Local = dataclasses.field(
        metadata={
            "name": "icpk",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    lcpk: Local = dataclasses.field(
        metadata={
            "name": "lcpk",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    tcpk: Local = dataclasses.field(
        metadata={
            "name": "tcpk",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    tcp3: Local = dataclasses.field(
        metadata={
            "name": "tcp3",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    total_energy: Local = dataclasses.field(
        metadata={
            "name": "total_energy",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float64,
        }
    )
    total_liquid: Local = dataclasses.field(
        metadata={
            "name": "total_liquid",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    total_solid: Local = dataclasses.field(
        metadata={
            "name": "total_solid",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )


class SubgridProcesses(NDSLRuntime):
    """Apply MP3 subgrid deposition, evaporation, sublimation, and related phase-change processes."""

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

        # make config visible at runtime
        self._mp_config = mp_config
        self._mp_namelist = mp_namelist
        self._saturation_tables = saturation_tables
        # NOTE: This is an orchestration workaround. Direct call to `self._saturation_tables.X`
        # fails closure capture for argument reconstruction at call time.
        self._table_0 = self._saturation_tables.table_0
        self._table_2 = self._saturation_tables.table_2
        self._dtable_0 = self._saturation_tables.dtable_0
        self._dtable_2 = self._saturation_tables.dtable_2

        # initialize locals for ice cloud
        self._subgrid_processes_locals = SubgridProcessesLocals.make_locals(quantity_factory)

        # construct stencils
        self._calc_mhc_lhc_wrapper = stencil_factory.from_dims_halo(
            func=calc_mhc_lhc_wrapper,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "C1_ICE": mp_config.C1_ICE,
                "C1_LIQ": mp_config.C1_LIQ,
                "C1_VAP": mp_config.C1_VAP,
                "D1_ICE": mp_config.D1_ICE,
                "D1_VAP": mp_config.D1_VAP,
                "LI00": mp_config.LI00,
                "LI20": mp_config.LI20,
                "LV00": mp_config.LV00,
                "T_WFR": mp_config.T_WFR,
            },
        )
        self._p_bigg = stencil_factory.from_dims_halo(
            func=p_bigg,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "C1_ICE": mp_config.C1_ICE,
                "C1_LIQ": mp_config.C1_LIQ,
                "C1_VAP": mp_config.C1_VAP,
                "CONV_FACTOR": CONV_FACTOR,
                "D1_ICE": mp_config.D1_ICE,
                "D1_VAP": mp_config.D1_VAP,
                "DO_BIGG": mp_namelist.DO_BIGG,
                "DO_PSD_WATER_NUM": mp_namelist.DO_PSD_WATER_NUM,
                "DT": DRIVER_DT,
                "LI00": mp_config.LI00,
                "LI20": mp_config.LI20,
                "LV00": mp_config.LV00,
                "MUW": mp_namelist.MUW,
                "PCAW": mp_config.PCAW,
                "PCBW": mp_config.PCBW,
                "T_WFR": mp_config.T_WFR,
            },
        )
        self._p_complete_freezing = stencil_factory.from_dims_halo(
            func=p_complete_freezing,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "C1_ICE": mp_config.C1_ICE,
                "C1_LIQ": mp_config.C1_LIQ,
                "C1_VAP": mp_config.C1_VAP,
                "CONV_FACTOR": CONV_FACTOR,
                "D1_ICE": mp_config.D1_ICE,
                "D1_VAP": mp_config.D1_VAP,
                "LI00": mp_config.LI00,
                "LI20": mp_config.LI20,
                "LV00": mp_config.LV00,
                "T_WFR": mp_config.T_WFR,
            },
        )
        self._p_graupel_deposition_and_sublimation = stencil_factory.from_dims_halo(
            func=p_graupel_deposition_and_sublimation,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "C1_ICE": mp_config.C1_ICE,
                "C1_LIQ": mp_config.C1_LIQ,
                "C1_VAP": mp_config.C1_VAP,
                "BLING": mp_namelist.BLING,
                "BLINH": mp_namelist.BLINH,
                "CONV_FACTOR": CONV_FACTOR,
                "D1_ICE": mp_config.D1_ICE,
                "D1_VAP": mp_config.D1_VAP,
                "DO_HAIL": mp_namelist.DO_HAIL,
                "DT": DRIVER_DT,
                "GS_FAC": mp_namelist.GS_FAC,
                "LI00": mp_config.LI00,
                "LI20": mp_config.LI20,
                "LV00": mp_config.LV00,
                "MUG": mp_namelist.MUG,
                "MUH": mp_namelist.MUH,
                "T_SUB": mp_namelist.T_SUB,
                "T_WFR": mp_config.T_WFR,
            },
        )
        self._p_ice_deposition_and_sublimation = stencil_factory.from_dims_halo(
            func=p_ice_deposition_and_sublimation,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "C1_ICE": mp_config.C1_ICE,
                "C1_LIQ": mp_config.C1_LIQ,
                "C1_VAP": mp_config.C1_VAP,
                "CONV_FACTOR": CONV_FACTOR,
                "D1_ICE": mp_config.D1_ICE,
                "D1_VAP": mp_config.D1_VAP,
                "DO_PSD_ICE_NUM": mp_namelist.DO_PSD_ICE_NUM,
                "DT": DRIVER_DT,
                "IGFLAG": mp_namelist.IGFLAG,
                "INFLAG": mp_namelist.INFLAG,
                "IS_FAC": mp_namelist.IS_FAC,
                "LI00": mp_config.LI00,
                "LI20": mp_config.LI20,
                "LV00": mp_config.LV00,
                "MUI": mp_namelist.MUI,
                "PCAI": mp_config.PCAI,
                "PCBI": mp_config.PCBI,
                "PROG_CIN": mp_namelist.PROG_CIN,
                "QI_LIM": mp_namelist.QI_LIM,
                "T_SUB": mp_namelist.T_SUB,
                "T_WFR": mp_config.T_WFR,
            },
        )
        self._p_instant = stencil_factory.from_dims_halo(
            func=p_instant,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "C1_ICE": mp_config.C1_ICE,
                "C1_LIQ": mp_config.C1_LIQ,
                "C1_VAP": mp_config.C1_VAP,
                "CONV_FACTOR": CONV_FACTOR,
                "D1_ICE": mp_config.D1_ICE,
                "D1_VAP": mp_config.D1_VAP,
                "DO_EVAP_TIMESCALE": mp_namelist.DO_EVAP_TIMESCALE,
                "DT": DRIVER_DT,
                "LI00": mp_config.LI00,
                "LI20": mp_config.LI20,
                "LV00": mp_config.LV00,
                "RH_FAC_EVAP": mp_namelist.RH_FAC_EVAP,
                "RH_INC": mp_namelist.RH_INC,
                "RHC_CEVAP": mp_namelist.RHC_CEVAP,
                "TAU_L2V": mp_namelist.TAU_L2V,
                "T_MIN": mp_namelist.T_MIN,
                "T_PSC": mp_namelist.T_PSC,
                "T_SUB": mp_namelist.T_SUB,
                "T_WFR": mp_config.T_WFR,
                "USE_RHC_CEVAP": mp_namelist.USE_RHC_CEVAP,
            },
        )
        self._p_snow_deposition_and_sublimation = stencil_factory.from_dims_halo(
            func=p_snow_deposition_and_sublimation,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "C1_ICE": mp_config.C1_ICE,
                "C1_LIQ": mp_config.C1_LIQ,
                "C1_VAP": mp_config.C1_VAP,
                "BLINS": mp_namelist.BLINS,
                "CONV_FACTOR": CONV_FACTOR,
                "D1_ICE": mp_config.D1_ICE,
                "D1_VAP": mp_config.D1_VAP,
                "DT": DRIVER_DT,
                "LI00": mp_config.LI00,
                "LI20": mp_config.LI20,
                "LV00": mp_config.LV00,
                "MUS": mp_namelist.MUS,
                "SS_FAC": mp_namelist.SS_FAC,
                "T_SUB": mp_namelist.T_SUB,
                "T_WFR": mp_config.T_WFR,
            },
        )
        self._p_wbf = stencil_factory.from_dims_halo(
            func=p_wbf,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "C1_ICE": mp_config.C1_ICE,
                "C1_LIQ": mp_config.C1_LIQ,
                "C1_VAP": mp_config.C1_VAP,
                "CONV_FACTOR": CONV_FACTOR,
                "D1_ICE": mp_config.D1_ICE,
                "D1_VAP": mp_config.D1_VAP,
                "DO_WBF": mp_namelist.DO_WBF,
                "IN_CLOUD_ICE": mp_namelist.IN_CLOUD_ICE,
                "DT": DRIVER_DT,
                "LI00": mp_config.LI00,
                "LI20": mp_config.LI20,
                "LV00": mp_config.LV00,
                "PWBF_QI_CRT": mp_namelist.PWBF_QI_CRT,
                "TAU_WBF": mp_namelist.TAU_WBF,
                "T_WFR": mp_config.T_WFR,
            },
        )

    def __call__(
        self,
        state: GFDL1MState,
        gfdl_mp_v3_ccn: Quantity,
        gfdl_mp_v3_cin: Quantity,
        gfdl_mp_v3_cloud_fraction: Quantity,
        gfdl_mp_v3_density: Quantity,
        gfdl_mp_v3_density_factor: Quantity,
        gfdl_mp_v3_dry_dp: Quantity,
        gfdl_mp_v3_h_var: Quantity,
        gfdl_mp_v3_mixing_ratio_graupel: Quantity,
        gfdl_mp_v3_mixing_ratio_ice: Quantity,
        gfdl_mp_v3_mixing_ratio_liquid: Quantity,
        gfdl_mp_v3_mixing_ratio_rain: Quantity,
        gfdl_mp_v3_mixing_ratio_snow: Quantity,
        gfdl_mp_v3_mixing_ratio_vapor: Quantity,
        gfdl_mp_v3_mppd1: Quantity,
        gfdl_mp_v3_mppdg: Quantity,
        gfdl_mp_v3_mppdi: Quantity,
        gfdl_mp_v3_mppds: Quantity,
        gfdl_mp_v3_mppe1: Quantity,
        gfdl_mp_v3_mppfw: Quantity,
        gfdl_mp_v3_mpps1: Quantity,
        gfdl_mp_v3_mppsg: Quantity,
        gfdl_mp_v3_mppsi: Quantity,
        gfdl_mp_v3_mppss: Quantity,
        gfdl_mp_v3_one_minus_sigma: Quantity,
        gfdl_mp_v3_t: Quantity,
    ):
        # -----------------------------------------------------------------------
        # calculate heat capacities and latent heat coefficients
        # -----------------------------------------------------------------------
        self._calc_mhc_lhc_wrapper(
            t=gfdl_mp_v3_t,
            vapor=gfdl_mp_v3_mixing_ratio_vapor,
            ice=gfdl_mp_v3_mixing_ratio_ice,
            liquid=gfdl_mp_v3_mixing_ratio_liquid,
            graupel=gfdl_mp_v3_mixing_ratio_graupel,
            rain=gfdl_mp_v3_mixing_ratio_rain,
            snow=gfdl_mp_v3_mixing_ratio_snow,
            total_liquid=self._subgrid_processes_locals.total_liquid,
            total_solid=self._subgrid_processes_locals.total_solid,
            cvm=self._subgrid_processes_locals.cvm,
            total_energy=self._subgrid_processes_locals.total_energy,
            lcpk=self._subgrid_processes_locals.lcpk,
            icpk=self._subgrid_processes_locals.icpk,
            tcpk=self._subgrid_processes_locals.tcpk,
            tcp3=self._subgrid_processes_locals.tcp3,
        )

        if not self._mp_namelist.DO_WARM_RAIN_MP:
            # -----------------------------------------------------------------------
            # instant processes (include deposition, evaporation, and sublimation)
            # -----------------------------------------------------------------------
            self._p_instant(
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
                h_var=gfdl_mp_v3_h_var,
                cvm=self._subgrid_processes_locals.cvm,
                icpk=self._subgrid_processes_locals.icpk,
                lcpk=self._subgrid_processes_locals.lcpk,
                tcpk=self._subgrid_processes_locals.tcpk,
                tcp3=self._subgrid_processes_locals.tcp3,
                total_energy=self._subgrid_processes_locals.total_energy,
                mppd1=gfdl_mp_v3_mppd1,
                mppe1=gfdl_mp_v3_mppe1,
                mpps1=gfdl_mp_v3_mpps1,
                one_minus_sigma=gfdl_mp_v3_one_minus_sigma,
                table_0=self._table_0,
                table_2=self._table_2,
                dtable_0=self._dtable_0,
                dtable_2=self._dtable_2,
            )

            # Partial evaporation is handled by p_instant above.
            # The separate cloud water condensation/evaporation path is not yet ported.

            # -----------------------------------------------------------------------
            # enforce complete freezing below t_wfr
            # -----------------------------------------------------------------------
            self._p_complete_freezing(
                t=gfdl_mp_v3_t,
                dry_dp=gfdl_mp_v3_dry_dp,
                vapor=gfdl_mp_v3_mixing_ratio_vapor,
                ice=gfdl_mp_v3_mixing_ratio_ice,
                liquid=gfdl_mp_v3_mixing_ratio_liquid,
                graupel=gfdl_mp_v3_mixing_ratio_graupel,
                rain=gfdl_mp_v3_mixing_ratio_rain,
                snow=gfdl_mp_v3_mixing_ratio_snow,
                cloud_fraction=gfdl_mp_v3_cloud_fraction,
                cvm=self._subgrid_processes_locals.cvm,
                icpk=self._subgrid_processes_locals.icpk,
                lcpk=self._subgrid_processes_locals.lcpk,
                tcpk=self._subgrid_processes_locals.tcpk,
                tcp3=self._subgrid_processes_locals.tcp3,
                total_energy=self._subgrid_processes_locals.total_energy,
                mppfw=gfdl_mp_v3_mppfw,
            )

            # -----------------------------------------------------------------------
            # Wegener Bergeron Findeisen process
            # -----------------------------------------------------------------------
            self._p_wbf(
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
                cvm=self._subgrid_processes_locals.cvm,
                icpk=self._subgrid_processes_locals.icpk,
                lcpk=self._subgrid_processes_locals.lcpk,
                tcpk=self._subgrid_processes_locals.tcpk,
                tcp3=self._subgrid_processes_locals.tcp3,
                total_energy=self._subgrid_processes_locals.total_energy,
                one_minus_sigma=gfdl_mp_v3_one_minus_sigma,
                mppfw=gfdl_mp_v3_mppfw,
                table_0=self._table_0,
                table_2=self._table_2,
                dtable_0=self._dtable_0,
                dtable_2=self._dtable_2,
            )

            # -----------------------------------------------------------------------
            # Bigg freezing mechanism
            # -----------------------------------------------------------------------
            self._p_bigg(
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
                ccn=gfdl_mp_v3_ccn,
                cvm=self._subgrid_processes_locals.cvm,
                icpk=self._subgrid_processes_locals.icpk,
                lcpk=self._subgrid_processes_locals.lcpk,
                tcpk=self._subgrid_processes_locals.tcpk,
                tcp3=self._subgrid_processes_locals.tcp3,
                total_energy=self._subgrid_processes_locals.total_energy,
                mppfw=gfdl_mp_v3_mppfw,
            )

            # -----------------------------------------------------------------------
            # cloud ice deposition and sublimation
            # -----------------------------------------------------------------------
            self._p_ice_deposition_and_sublimation(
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
                cin=gfdl_mp_v3_cin,
                rsubl=state.non_anvil_large_scale.sublimation,
                cvm=self._subgrid_processes_locals.cvm,
                icpk=self._subgrid_processes_locals.icpk,
                lcpk=self._subgrid_processes_locals.lcpk,
                tcpk=self._subgrid_processes_locals.tcpk,
                tcp3=self._subgrid_processes_locals.tcp3,
                total_energy=self._subgrid_processes_locals.total_energy,
                one_minus_sigma=gfdl_mp_v3_one_minus_sigma,
                mppdi=gfdl_mp_v3_mppdi,
                mppsi=gfdl_mp_v3_mppsi,
                table_2=self._table_2,
                dtable_2=self._dtable_2,
            )

            # -----------------------------------------------------------------------
            # snow deposition and sublimation
            # -----------------------------------------------------------------------
            self._p_snow_deposition_and_sublimation(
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
                cvm=self._subgrid_processes_locals.cvm,
                icpk=self._subgrid_processes_locals.icpk,
                lcpk=self._subgrid_processes_locals.lcpk,
                tcpk=self._subgrid_processes_locals.tcpk,
                tcp3=self._subgrid_processes_locals.tcp3,
                total_energy=self._subgrid_processes_locals.total_energy,
                mppds=gfdl_mp_v3_mppds,
                mppss=gfdl_mp_v3_mppss,
                CSSUB=self._mp_config.CSSUB,
                table_2=self._table_2,
                dtable_2=self._dtable_2,
            )

            # -----------------------------------------------------------------------
            # graupel deposition and sublimation
            # -----------------------------------------------------------------------
            self._p_graupel_deposition_and_sublimation(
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
                cvm=self._subgrid_processes_locals.cvm,
                icpk=self._subgrid_processes_locals.icpk,
                lcpk=self._subgrid_processes_locals.lcpk,
                tcpk=self._subgrid_processes_locals.tcpk,
                tcp3=self._subgrid_processes_locals.tcp3,
                total_energy=self._subgrid_processes_locals.total_energy,
                mppdg=gfdl_mp_v3_mppdg,
                mppsg=gfdl_mp_v3_mppsg,
                CGSUB=self._mp_config.CGSUB,
                table_2=self._table_2,
                dtable_2=self._dtable_2,
            )
