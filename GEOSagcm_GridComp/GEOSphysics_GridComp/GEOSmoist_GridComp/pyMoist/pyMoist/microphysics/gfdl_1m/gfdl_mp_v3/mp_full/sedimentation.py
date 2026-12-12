import dataclasses

from ndsl import Local, LocalState, NDSLRuntime, Quantity, QuantityFactory, StencilFactory, ndsl_log
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.dsl.gt4py import BACKWARD, FORWARD, PARALLEL, computation, exp, float32, float64, interval, log, log10, max
from ndsl.dsl.typing import BoolFieldIJ, Float, Float64, FloatField, FloatField64, FloatFieldIJ, FloatFieldIJ64, Int
from ndsl.stencils.basic_operations import set_value
from ndsl.stencils.basic_operations_2d import set_value_2d

from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.config import GFDLMPV3CloudMPConfig, GFDLMPV3NamelistConfig
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.constants import C_ICE, C_LIQ, CV_AIR, CV_VAP, DZ_MIN, GRAV, QFMIN, RDGAS, TICE
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.shared import calc_mhc_lhc_wrapper, compute_terminal_velocity_graupel_rain_snow_wrapper, moist_total_energy
from pyMoist.shared.cloud_processes import cloud_effective_radius_ice


def compute_terminal_fall(
    t: FloatField64,
    ze: FloatField,
    zs: FloatFieldIJ,
    zt: FloatField,
    dz: FloatField,
    dry_dp: FloatField,
    vapor: FloatField,
    ice: FloatField,
    liquid: FloatField,
    graupel: FloatField,
    rain: FloatField,
    snow: FloatField,
    terminal_velocity: FloatField,
    precip_at_surface: FloatFieldIJ,
    precip: FloatField,
    dtotal_energy: FloatFieldIJ64,
    u: FloatField,
    v: FloatField,
    w: FloatField,
    mode: Int,
):
    """Sediment hydrometeors, updating fall fluxes, surface precipitation, and optional energy and momentum.

    Args:
        t (FloatField64): Input/output field for air temperature.
        ze (FloatField): Input field for edge height.
        zs (FloatFieldIJ): Input field for surface height.
        zt (FloatField): Input field for sedimentation trajectory height.
        dz (FloatField): Input field for thickness.
        dry_dp (FloatField): Input field for dry-air pressure thickness.
        vapor (FloatField): Input field for water-vapor mixing ratio.
        ice (FloatField): Input/output field for cloud-ice mixing ratio.
        liquid (FloatField): Input/output field for cloud-liquid mixing ratio.
        graupel (FloatField): Input/output field for graupel mixing ratio.
        rain (FloatField): Input/output field for rain mixing ratio.
        snow (FloatField): Input/output field for snow mixing ratio.
        terminal_velocity (FloatField): Input field for hydrometeor terminal velocity.
        precip_at_surface (FloatFieldIJ): Input/output field for surface precipitation flux.
        precip (FloatField): Output field for precipitation accumulation.
        dtotal_energy (FloatFieldIJ64): Input/output field for tendency of total energy.
        u (FloatField): Input/output field for zonal wind.
        v (FloatField): Input/output field for meridional wind.
        w (FloatField): Input/output field for vertical wind.
        mode (Int)
    """

    from __externals__ import C1_ICE, C1_LIQ, C1_VAP, C_AIR, DO_SEDI_HEAT, DO_SEDI_UV, DO_SEDI_W, DT, SEDFLAG

    with computation(FORWARD), interval(0, 1):
        # initialize 2d internals
        precip_fall: BoolFieldIJ = False
        sum_total_energy_1: FloatFieldIJ64 = 0.0
        sum_total_energy_2: FloatFieldIJ64 = 0.0

    with computation(PARALLEL), interval(...):
        # initialize 3d internals
        internal_dd = 0.0
        internal_dz = 0.0
        internal_condensate_modified = 0.0
        total_energy_1: float64 = 0.0
        total_energy_2: float64 = 0.0

    with computation(PARALLEL), interval(...):
        # reset 3D precip
        precip = 0.0

    with computation(PARALLEL), interval(...):
        internal_condensate = 0.0
        # determine which precipitate is being considered in this call
        if mode == 1:
            internal_condensate = ice
        if mode == 2:
            internal_condensate = liquid
        if mode == 3:
            internal_condensate = graupel
        if mode == 4:
            internal_condensate = rain
        if mode == 5:
            internal_condensate = snow

    with computation(FORWARD), interval(...):
        # check if precip will fall anywhere in the column
        # check_column function in original Fortran - inlined here as it was a three line function used only once
        if internal_condensate > QFMIN:
            precip_fall = True

    # all subsequent calculations should only occur if precip_fall is true for a particular column (should have "if precip_fall" guard)

    with computation(PARALLEL), interval(...):
        if precip_fall:
            if DO_SEDI_W:
                # momentum transportation during sedimentation
                dm = dry_dp * (1.0 + vapor + ice + liquid + graupel + rain + snow)

            # energy change during sedimentation
            total_energy_1 = moist_total_energy(t, vapor, liquid, rain, ice, snow, graupel, dry_dp, C_AIR, C1_VAP, C1_LIQ, C1_ICE, False)

    # sedimentation

    with computation(PARALLEL), interval(...):
        if precip_fall:
            internal_condensate = 0.0
            # determine which precipitate is being considered in this call
            if mode == 1:
                internal_condensate = ice
            if mode == 2:
                internal_condensate = liquid
            if mode == 3:
                internal_condensate = graupel
            if mode == 4:
                internal_condensate = rain
            if mode == 5:
                internal_condensate = snow

    with computation(PARALLEL), interval(...):
        if precip_fall:
            if SEDFLAG == 1:
                internal_dz = ze - ze[0, 0, 1]
                internal_dd = DT * terminal_velocity
                internal_condensate = internal_condensate * dry_dp

    with computation(FORWARD), interval(0, 1):
        if precip_fall:
            if SEDFLAG == 1:
                internal_condensate_modified = internal_condensate / (internal_dz + internal_dd)

    with computation(FORWARD), interval(1, None):
        if precip_fall:
            if SEDFLAG == 1:
                internal_condensate_modified = (internal_condensate + internal_condensate_modified[0, 0, -1] * internal_dd[0, 0, -1]) / (  # type: ignore[index]
                    internal_dz + internal_dd
                )

    with computation(PARALLEL), interval(...):
        if precip_fall:
            if SEDFLAG == 1:
                internal_condensate_modified = internal_condensate_modified * internal_dz

    with computation(FORWARD), interval(0, 1):
        if precip_fall:
            if SEDFLAG == 1:
                precip = internal_condensate - internal_condensate_modified

    with computation(FORWARD), interval(1, None):
        if precip_fall:
            if SEDFLAG == 1:
                precip = precip[0, 0, -1] + internal_condensate - internal_condensate_modified

    with computation(FORWARD), interval(-1, None):
        if precip_fall:
            if SEDFLAG == 1:
                precip_at_surface = precip_at_surface + precip

    with computation(PARALLEL), interval(...):
        if precip_fall:
            if SEDFLAG == 1:
                internal_condensate = internal_condensate_modified / dry_dp

    with computation(PARALLEL), interval(...):
        if precip_fall:
            if SEDFLAG == 2:
                option_not_implemented = True

            if SEDFLAG == 3:
                option_not_implemented = True

            if SEDFLAG == 4:
                option_not_implemented = True

    with computation(PARALLEL), interval(...):
        if precip_fall:
            # Copy the sedimented species back before momentum and energy updates.
            if mode == 1:
                ice = internal_condensate
            if mode == 2:
                liquid = internal_condensate
            if mode == 3:
                graupel = internal_condensate
            if mode == 4:
                rain = internal_condensate
            if mode == 5:
                snow = internal_condensate

    with computation(PARALLEL), interval(...):
        if precip_fall:
            # energy change during sedimentation
            total_energy_2 = moist_total_energy(t, vapor, liquid, rain, ice, snow, graupel, dry_dp, C_AIR, C1_VAP, C1_LIQ, C1_ICE, False)

    with computation(FORWARD), interval(...):
        if precip_fall:
            # energy change during sedimentation
            sum_total_energy_1 = sum_total_energy_1 + total_energy_1
            sum_total_energy_2 = sum_total_energy_2 + total_energy_2

    with computation(FORWARD), interval(0, 1):
        if precip_fall:
            # energy change during sedimentation
            dtotal_energy = dtotal_energy + sum_total_energy_1 - sum_total_energy_2

    with computation(FORWARD), interval(0, 1):
        # momentum transportation during sedimentation
        if precip_fall and DO_SEDI_W:
            w = w + precip * terminal_velocity / dm

    with computation(FORWARD), interval(1, None):
        # momentum transportation during sedimentation
        if precip_fall:
            if DO_SEDI_UV:
                u = (dry_dp * u + precip[0, 0, -1] * u[0, 0, -1]) / (dry_dp + precip[0, 0, -1])
                v = (dry_dp * v + precip[0, 0, -1] * v[0, 0, -1]) / (dry_dp + precip[0, 0, -1])

            if DO_SEDI_W:
                w = (dm * w + precip[0, 0, -1] * (w[0, 0, -1] - terminal_velocity[0, 0, -1]) + precip * terminal_velocity) / (dm + precip[0, 0, -1])

    with computation(PARALLEL), interval(...):
        if precip_fall:
            # energy change during sedimentation heating
            total_energy_1 = moist_total_energy(t, vapor, liquid, rain, ice, snow, graupel, dry_dp, C_AIR, C1_VAP, C1_LIQ, C1_ICE, False)

    with computation(FORWARD), interval(0, 1):
        sum_total_energy_1 = 0.0
        sum_total_energy_2 = 0.0

    with computation(FORWARD), interval(1, None):
        if precip_fall and DO_SEDI_HEAT:
            dgz = -0.5 * GRAV * (dz[0, 0, -1] + dz)
            cv0 = dry_dp * (CV_AIR + vapor * CV_VAP + (rain + liquid) * C_LIQ + (ice + snow + graupel) * C_ICE) + C_ICE * (precip - precip[0, 0, -1])

            t = (cv0 * t + precip[0, 0, -1] * (C_ICE * t[0, 0, -1] + dgz)) / (cv0 + C_ICE * precip[0, 0, -1])

    with computation(PARALLEL), interval(...):
        if precip_fall:
            # energy change during sedimentation heating
            total_energy_2 = moist_total_energy(t, vapor, liquid, rain, ice, snow, graupel, dry_dp, C_AIR, C1_VAP, C1_LIQ, C1_ICE, False)

    with computation(FORWARD), interval(...):
        if precip_fall:
            # energy change during sedimentation
            sum_total_energy_1 = sum_total_energy_1 + total_energy_1
            sum_total_energy_2 = sum_total_energy_2 + total_energy_2

    with computation(FORWARD), interval(0, 1):
        if precip_fall:
            # energy change during sedimentation
            dtotal_energy = dtotal_energy + sum_total_energy_1 - sum_total_energy_2


def compute_terminal_velocity_ice(
    t: FloatField64,
    ice: FloatField,
    density: FloatField,
    terminal_velocity_ice: FloatField,
    convection_fraction: FloatFieldIJ,
):
    """terminal velocity for cloud ice

    Args:
        t (FloatField64): Input field for air temperature.
        ice (FloatField): Input field for cloud-ice mixing ratio.
        density (FloatField): Input field for air density.
        terminal_velocity_ice (FloatField)
        convection_fraction (FloatFieldIJ): Input field for convective fraction.
    """
    from __externals__ import (
        CONST_VI,
        DO_ICE_PRES_SCALING,
        ICE_RADII_PARAM,
        IFFLAG,
        VI_FAC_CNV,
        VI_FAC_LSC,
        VI_MAX,
        VI_MIN,
        aaC,
        aaL,
        bbC,
        bbL,
        ccC,
        ccL,
        ddC,
        ddL,
        eeC,
        eeL,
    )

    with computation(PARALLEL), interval(...):
        # initialize t_internal and p_dry manually so that it gets the correct precision
        # NOTE once Float is a valid typehint, can use "t_internal: Float = t - TICE" below instead of initializing here
        t_internal = 0.0
        p_dry = 0.0

    with computation(PARALLEL), interval(...):
        if CONST_VI:
            terminal_velocity_ice = 0.5 * (VI_MIN + VI_MAX)
        elif ice < QFMIN:
            terminal_velocity_ice = 0.0
        else:
            t_internal = t - TICE

            # 1. Calculate Base Fall Speeds based on chosen formulation
            if IFFLAG == 1:
                # Pure Deng and Mace (2008)
                ice_density = ice * density * 1.0e3
                viLSC = 10.0 ** (log10(ice_density) * (t_internal * (aaL * t_internal + bbL) + ccL) + ddL * t_internal + eeL)
                viCNV = 10.0 ** (log10(ice_density) * (t_internal * (aaC * t_internal + bbC) + ccC) + ddC * t_internal + eeC)
                terminal_velocity_ice = 0.01 * (viLSC * VI_FAC_LSC * (1.0 - convection_fraction) + viCNV * VI_FAC_CNV * convection_fraction)

            elif IFFLAG == 2:
                # Pure Heymsfield and Donner (1990)
                ice_density = ice * density
                terminal_velocity_ice = 3.29 * exp(0.16 * log(ice_density))

            elif IFFLAG == 3:
                # Pure Mishra et al (2014, JGR)
                ice_density = ice * density * 1.0e3
                # Synoptic Vm: a=1.411, b=11.71, c=82.35
                viLSC = max(10.0, (1.411 * t_internal + 11.71 * log10(ice_density * 1.0e3) + 82.35))
                # Anvil Vm: a=1.119, b=14.21, c=68.85
                viCNV = max(10.0, (1.119 * t_internal + 14.21 * log10(ice_density * 1.0e3) + 68.85))
                terminal_velocity_ice = 0.01 * (viLSC * VI_FAC_LSC * (1.0 - convection_fraction) + viCNV * VI_FAC_CNV * convection_fraction)

            elif IFFLAG == 4:
                # Combination: Deng & Mace (2008) LSC + Mishra et al (2014) Anvil CNV
                ice_density = ice * density * 1.0e3
                viLSC = 10.0 ** (log10(ice_density) * (t_internal * (aaL * t_internal + bbL) + ccL) + ddL * t_internal + eeL)
                # Anvil Vm: a=1.119, b=14.21, c=68.85
                viCNV = max(10.0, (1.119 * t_internal + 14.21 * log10(ice_density * 1.0e3) + 68.85))
                terminal_velocity_ice = 0.01 * (viLSC * VI_FAC_LSC * (1.0 - convection_fraction) + viCNV * VI_FAC_CNV * convection_fraction)

            # 2. Apply Universal Pressure Scaling (Accelerates high-alt ice)
            if DO_ICE_PRES_SCALING:
                p_dry = density * RDGAS * t  # dry air pressure
                diam = 2.0 * cloud_effective_radius_ice(p_dry / 100.0, float32(t), ice, ICE_RADII_PARAM) * 1.0e6  # microns
                ln_p = log(p_dry / 100.0)
                c0 = -1.04 + 0.298 * ln_p
                c1 = 0.67 - 0.097 * ln_p
                # Apply pressure scaling multiplier
                terminal_velocity_ice = terminal_velocity_ice * (c0 + c1 * log(diam))

            # 3. Apply user multiplier and safety caps
            terminal_velocity_ice = min(VI_MAX, max(VI_MIN, terminal_velocity_ice))


def ensure_non_negative_at_toa(field: FloatField):
    """Prevent negative hydrometeor values at the top model level.

    Args:
        field (FloatField)
    """

    with computation(FORWARD), interval(0, 1):
        field = max(0.0, field)


def set_heights(
    ze: FloatField,
    zs: FloatFieldIJ,
    zt: FloatField,
    dz: FloatField,
    terminal_velocity: FloatField,
):
    """Compute edge and time-centered heights used by sedimentation.

    Args:
        ze (FloatField): Output field for edge height.
        zs (FloatFieldIJ): Output field for surface height.
        zt (FloatField): Output field for sedimentation trajectory height.
        dz (FloatField): Input field for thickness.
        terminal_velocity (FloatField): Input field for hydrometeor terminal velocity.
    """

    from __externals__ import DT

    with computation(FORWARD), interval(1, None):
        half_dt: FloatFieldIJ = 0.5 * DT
        zs = 0.0
        ze[0, 0, 1] = zs
    with computation(BACKWARD), interval(...):
        ze = ze[0, 0, 1] - dz

    with computation(FORWARD), interval(0, 1):
        zt = ze

    with computation(FORWARD), interval(1, None):
        zt = ze - half_dt * (terminal_velocity[0, 0, -1] + terminal_velocity)

    with computation(FORWARD), interval(1, None):
        zt[0, 0, 1] = zs - DT * terminal_velocity

    with computation(FORWARD), interval(...):
        if zt[0, 0, 1] >= zt:
            zt[0, 0, 1] = zt - DZ_MIN


@dataclasses.dataclass
class SedimentationLocals(LocalState):
    """Temporary thermodynamic and geometric fields for the sedimentation calculation."""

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
    ze: Local = dataclasses.field(
        metadata={
            "name": "ze",
            "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    zs: Local = dataclasses.field(
        metadata={
            "name": "zs",
            "dims": [I_DIM, J_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    zt: Local = dataclasses.field(
        metadata={
            "name": "zt",
            "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
            "units": "?",
            "dtype": Float,
        }
    )


class Sedimentation(NDSLRuntime):
    """Calculate hydrometeor fall speeds and sedimentation tendencies for one MP3 substep."""

    def __init__(
        self,
        stencil_factory: StencilFactory,
        quantity_factory: QuantityFactory,
        mp_config: GFDLMPV3CloudMPConfig,
        mp_namelist: GFDLMPV3NamelistConfig,
        DRIVER_DT: Float,
        ice_radii_param: Int,
    ):
        # initialize NDSLRuntime parent class
        super().__init__(stencil_factory)

        self._set_value_2d = stencil_factory.from_dims_halo(
            func=set_value_2d,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )
        self._set_value = stencil_factory.from_dims_halo(
            func=set_value,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )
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
        self._compute_terminal_velocity_graupel_rain_snow_wrapper = stencil_factory.from_dims_halo(
            func=compute_terminal_velocity_graupel_rain_snow_wrapper,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )
        self._compute_terminal_velocity_ice = stencil_factory.from_dims_halo(
            func=compute_terminal_velocity_ice,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "CONST_VI": mp_namelist.CONST_VI,
                "DO_ICE_PRES_SCALING": mp_namelist.DO_ICE_PRES_SCALING,
                "ICE_RADII_PARAM": ice_radii_param,
                "IFFLAG": mp_namelist.IFFLAG,
                "VI_FAC_CNV": mp_namelist.VI_FAC_CNV,
                "VI_FAC_LSC": mp_namelist.VI_FAC_LSC,
                "VI_MAX": mp_namelist.VI_MAX,
                "VI_MIN": mp_namelist.VI_MIN,
                "aaL": Float(-1.70704e-5),
                "bbL": Float(-0.00319109),
                "ccL": Float(-0.0169876),
                "ddL": Float(0.00410839),
                "eeL": Float(1.93644),
                "aaC": Float(-4.18334e-5),
                "bbC": Float(-0.00525867),
                "ccC": Float(-0.0486519),
                "ddC": Float(0.00251197),
                "eeC": Float(1.91523),
            },
        )
        self._set_heights = stencil_factory.from_dims_halo(
            func=set_heights,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"DT": DRIVER_DT},
        )
        self._compute_terminal_fall = stencil_factory.from_dims_halo(
            func=compute_terminal_fall,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "C_AIR": mp_config.C_AIR,
                "C1_ICE": mp_config.C1_ICE,
                "C1_LIQ": mp_config.C1_LIQ,
                "C1_VAP": mp_config.C1_VAP,
                "DO_SEDI_HEAT": mp_namelist.DO_SEDI_HEAT,
                "DO_SEDI_UV": mp_namelist.DO_SEDI_UV,
                "DO_SEDI_W": mp_namelist.DO_SEDI_W,
                "DT": DRIVER_DT,
                "SEDFLAG": mp_namelist.SEDFLAG,
            },
        )
        self._ensure_non_negative_at_toa = stencil_factory.from_dims_halo(
            func=ensure_non_negative_at_toa,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        # initialize locals for sedimentation
        self._sedimentation_locals = SedimentationLocals.make_locals(quantity_factory)

        # make config visible at runtime
        self._mp_config = mp_config
        self._mp_namelist = mp_namelist

    def __call__(
        self,
        gfdl_mp_v3_convection_fraction: Quantity,
        gfdl_mp_v3_density: Quantity,
        gfdl_mp_v3_density_factor: Quantity,
        gfdl_mp_v3_dry_dp: Quantity,
        gfdl_mp_v3_dz: Quantity,
        gfdl_mp_v3_mixing_ratio_graupel: Quantity,
        gfdl_mp_v3_mixing_ratio_ice: Quantity,
        gfdl_mp_v3_mixing_ratio_liquid: Quantity,
        gfdl_mp_v3_mixing_ratio_rain: Quantity,
        gfdl_mp_v3_mixing_ratio_snow: Quantity,
        gfdl_mp_v3_mixing_ratio_vapor: Quantity,
        gfdl_mp_v3_t: Quantity,
        gfdl_mp_v3_total_energy_delta: Quantity,
        gfdl_mp_v3_u: Quantity,
        gfdl_mp_v3_v: Quantity,
        gfdl_mp_v3_w: Quantity,
        mp_full_precip_graupel: Quantity,
        mp_full_precip_ice: Quantity,
        mp_full_precip_liquid: Quantity,
        mp_full_precip_rain: Quantity,
        mp_full_precip_snow: Quantity,
        mp_full_surface_precip_graupel: Quantity,
        mp_full_surface_precip_ice: Quantity,
        mp_full_surface_precip_liquid: Quantity,
        mp_full_surface_precip_rain: Quantity,
        mp_full_surface_precip_snow: Quantity,
        mp_full_terminal_velocity_graupel: Quantity,
        mp_full_terminal_velocity_ice: Quantity,
        mp_full_terminal_velocity_liquid: Quantity,
        mp_full_terminal_velocity_rain: Quantity,
        mp_full_terminal_velocity_snow: Quantity,
    ):

        # reset locals
        self._set_value_2d(mp_full_surface_precip_ice, Float(0.0))
        self._set_value_2d(mp_full_surface_precip_liquid, Float(0.0))
        self._set_value_2d(mp_full_surface_precip_graupel, Float(0.0))
        self._set_value_2d(mp_full_surface_precip_rain, Float(0.0))
        self._set_value_2d(mp_full_surface_precip_snow, Float(0.0))

        self._set_value(mp_full_precip_ice, Float(0.0))
        self._set_value(mp_full_precip_liquid, Float(0.0))
        self._set_value(mp_full_precip_graupel, Float(0.0))
        self._set_value(mp_full_precip_rain, Float(0.0))
        self._set_value(mp_full_precip_snow, Float(0.0))

        self._set_value(mp_full_terminal_velocity_ice, Float(0.0))
        self._set_value(mp_full_terminal_velocity_liquid, Float(0.0))
        self._set_value(mp_full_terminal_velocity_graupel, Float(0.0))
        self._set_value(mp_full_terminal_velocity_rain, Float(0.0))
        self._set_value(mp_full_terminal_velocity_snow, Float(0.0))

        # --------------------------------------------------
        # calculate heat capacities and latent heat coefficients
        # --------------------------------------------------
        self._calc_mhc_lhc_wrapper(
            t=gfdl_mp_v3_t,
            vapor=gfdl_mp_v3_mixing_ratio_vapor,
            ice=gfdl_mp_v3_mixing_ratio_ice,
            liquid=gfdl_mp_v3_mixing_ratio_liquid,
            graupel=gfdl_mp_v3_mixing_ratio_graupel,
            rain=gfdl_mp_v3_mixing_ratio_rain,
            snow=gfdl_mp_v3_mixing_ratio_snow,
            total_liquid=self._sedimentation_locals.total_liquid,
            total_solid=self._sedimentation_locals.total_solid,
            cvm=self._sedimentation_locals.cvm,
            total_energy=self._sedimentation_locals.total_energy,
            lcpk=self._sedimentation_locals.lcpk,
            icpk=self._sedimentation_locals.icpk,
            tcpk=self._sedimentation_locals.tcpk,
            tcp3=self._sedimentation_locals.tcp3,
        )

        # --------------------------------------------------
        # terminal fall and melting of falling cloud ice into rain
        # --------------------------------------------------
        if self._mp_namelist.DO_PSD_ICE_FALL:
            self._compute_terminal_velocity_graupel_rain_snow_wrapper(
                condensate=gfdl_mp_v3_mixing_ratio_ice,
                density=gfdl_mp_v3_density,
                density_factor=gfdl_mp_v3_density_factor,
                terminal_velocity=mp_full_terminal_velocity_ice,
                tva=self._mp_config.TVAI,
                tvb=self._mp_config.TVBI,
                blin=self._mp_namelist.BLINI,
                mu=self._mp_namelist.MUI,
                v_min=self._mp_namelist.VI_MIN,
                v_max=self._mp_namelist.VI_MAX,
                v_fac=Float(0.5) * (self._mp_namelist.VI_FAC_CNV + self._mp_namelist.VI_FAC_LSC),
                const_v=self._mp_namelist.CONST_VI,
            )
        else:
            self._compute_terminal_velocity_ice(
                t=gfdl_mp_v3_t,
                ice=gfdl_mp_v3_mixing_ratio_ice,
                density=gfdl_mp_v3_density,
                terminal_velocity_ice=mp_full_terminal_velocity_ice,
                convection_fraction=gfdl_mp_v3_convection_fraction,
            )

        if self._mp_namelist.DO_SEDI_MELT_QI:
            ndsl_log.error(
                "[GFDL1M Microphysics] NDSL version of GFDLMPV3 with DO_SEDI_MELT_QI = True has not been implemented. "
                "This value should have been caught by the configuration checker, and this error should never be triggered. Other problems exist."
            )
            raise ValueError(
                "[GFDL1M Microphysics] NDSL version of GFDLMPV3 with DO_SEDI_MELT_QI = True has not been implemented. "
                "This value should have been caught by the configuration checker, and this error should never be triggered. Other problems exist."
            )

        self._set_heights(
            ze=self._sedimentation_locals.ze,
            zs=self._sedimentation_locals.zs,
            zt=self._sedimentation_locals.zt,
            dz=gfdl_mp_v3_dz,
            terminal_velocity=mp_full_terminal_velocity_ice,
        )

        self._compute_terminal_fall(
            t=gfdl_mp_v3_t,
            ze=self._sedimentation_locals.ze,
            zs=self._sedimentation_locals.zs,
            zt=self._sedimentation_locals.zt,
            dz=gfdl_mp_v3_dz,
            dry_dp=gfdl_mp_v3_dry_dp,
            vapor=gfdl_mp_v3_mixing_ratio_vapor,
            ice=gfdl_mp_v3_mixing_ratio_ice,
            liquid=gfdl_mp_v3_mixing_ratio_liquid,
            graupel=gfdl_mp_v3_mixing_ratio_graupel,
            rain=gfdl_mp_v3_mixing_ratio_rain,
            snow=gfdl_mp_v3_mixing_ratio_snow,
            terminal_velocity=mp_full_terminal_velocity_ice,
            precip_at_surface=mp_full_surface_precip_ice,
            precip=mp_full_precip_ice,
            dtotal_energy=gfdl_mp_v3_total_energy_delta,
            u=gfdl_mp_v3_u,
            v=gfdl_mp_v3_v,
            w=gfdl_mp_v3_w,
            mode=Int(1),
        )

        self._ensure_non_negative_at_toa(field=mp_full_precip_ice)

        # --------------------------------------------------
        # terminal fall and melting of falling snow into rain
        # --------------------------------------------------
        self._compute_terminal_velocity_graupel_rain_snow_wrapper(
            condensate=gfdl_mp_v3_mixing_ratio_snow,
            density=gfdl_mp_v3_density,
            density_factor=gfdl_mp_v3_density_factor,
            terminal_velocity=mp_full_terminal_velocity_snow,
            tva=self._mp_config.TVAS,
            tvb=self._mp_config.TVBS,
            blin=self._mp_namelist.BLINS,
            mu=self._mp_namelist.MUS,
            v_min=self._mp_namelist.VS_MIN,
            v_max=self._mp_namelist.VS_MAX,
            v_fac=self._mp_namelist.VS_FAC,
            const_v=self._mp_namelist.CONST_VS,
        )

        if self._mp_namelist.DO_SEDI_MELT_QS:
            ndsl_log.error(
                "[GFDL1M Microphysics] NDSL version of GFDLMPV3 with DO_SEDI_MELT_QS = True has not been implemented. "
                "This value should have been caught by the configuration checker, and this error should never be triggered. Other problems exist."
            )
            raise ValueError(
                "[GFDL1M Microphysics] NDSL version of GFDLMPV3 with DO_SEDI_MELT_QS = True has not been implemented. "
                "This value should have been caught by the configuration checker, and this error should never be triggered. Other problems exist."
            )

        self._set_heights(
            ze=self._sedimentation_locals.ze,
            zs=self._sedimentation_locals.zs,
            zt=self._sedimentation_locals.zt,
            dz=gfdl_mp_v3_dz,
            terminal_velocity=mp_full_terminal_velocity_snow,
        )

        self._compute_terminal_fall(
            t=gfdl_mp_v3_t,
            ze=self._sedimentation_locals.ze,
            zs=self._sedimentation_locals.zs,
            zt=self._sedimentation_locals.zt,
            dz=gfdl_mp_v3_dz,
            dry_dp=gfdl_mp_v3_dry_dp,
            vapor=gfdl_mp_v3_mixing_ratio_vapor,
            ice=gfdl_mp_v3_mixing_ratio_ice,
            liquid=gfdl_mp_v3_mixing_ratio_liquid,
            graupel=gfdl_mp_v3_mixing_ratio_graupel,
            rain=gfdl_mp_v3_mixing_ratio_rain,
            snow=gfdl_mp_v3_mixing_ratio_snow,
            terminal_velocity=mp_full_terminal_velocity_snow,
            precip_at_surface=mp_full_surface_precip_snow,
            precip=mp_full_precip_snow,
            dtotal_energy=gfdl_mp_v3_total_energy_delta,
            u=gfdl_mp_v3_u,
            v=gfdl_mp_v3_v,
            w=gfdl_mp_v3_w,
            mode=Int(5),
        )

        self._ensure_non_negative_at_toa(field=mp_full_precip_snow)

        # --------------------------------------------------
        # terminal fall and melting of falling graupel into rain
        # --------------------------------------------------
        if self._mp_namelist.DO_HAIL:
            self._compute_terminal_velocity_graupel_rain_snow_wrapper(
                condensate=gfdl_mp_v3_mixing_ratio_graupel,
                density=gfdl_mp_v3_density,
                density_factor=gfdl_mp_v3_density_factor,
                terminal_velocity=mp_full_terminal_velocity_graupel,
                tva=self._mp_config.TVAG,
                tvb=self._mp_config.TVBG,
                blin=self._mp_namelist.BLING,
                mu=self._mp_namelist.MUG,
                v_min=self._mp_namelist.VG_MIN,
                v_max=self._mp_namelist.VG_MAX,
                v_fac=self._mp_namelist.VG_FAC,
                const_v=self._mp_namelist.CONST_VG,
            )
        else:
            self._compute_terminal_velocity_graupel_rain_snow_wrapper(
                condensate=gfdl_mp_v3_mixing_ratio_graupel,
                density=gfdl_mp_v3_density,
                density_factor=gfdl_mp_v3_density_factor,
                terminal_velocity=mp_full_terminal_velocity_graupel,
                tva=self._mp_config.TVAG,
                tvb=self._mp_config.TVBG,
                blin=self._mp_namelist.BLING,
                mu=self._mp_namelist.MUG,
                v_min=self._mp_namelist.VG_MIN,
                v_max=self._mp_namelist.VG_MAX,
                v_fac=self._mp_namelist.VG_FAC,
                const_v=self._mp_namelist.CONST_VG,
            )

        if self._mp_namelist.DO_SEDI_MELT_QG:
            ndsl_log.error(
                "[GFDL1M Microphysics] NDSL version of GFDLMPV3 with DO_SEDI_MELT_QG = True has not been implemented. "
                "This value should have been caught by the configuration checker, and this error should never be triggered. Other problems exist."
            )
            raise ValueError(
                "[GFDL1M Microphysics] NDSL version of GFDLMPV3 with DO_SEDI_MELT_QG = True has not been implemented. "
                "This value should have been caught by the configuration checker, and this error should never be triggered. Other problems exist."
            )

        self._set_heights(
            ze=self._sedimentation_locals.ze,
            zs=self._sedimentation_locals.zs,
            zt=self._sedimentation_locals.zt,
            dz=gfdl_mp_v3_dz,
            terminal_velocity=mp_full_terminal_velocity_graupel,
        )

        self._compute_terminal_fall(
            t=gfdl_mp_v3_t,
            ze=self._sedimentation_locals.ze,
            zs=self._sedimentation_locals.zs,
            zt=self._sedimentation_locals.zt,
            dz=gfdl_mp_v3_dz,
            dry_dp=gfdl_mp_v3_dry_dp,
            vapor=gfdl_mp_v3_mixing_ratio_vapor,
            ice=gfdl_mp_v3_mixing_ratio_ice,
            liquid=gfdl_mp_v3_mixing_ratio_liquid,
            graupel=gfdl_mp_v3_mixing_ratio_graupel,
            rain=gfdl_mp_v3_mixing_ratio_rain,
            snow=gfdl_mp_v3_mixing_ratio_snow,
            terminal_velocity=mp_full_terminal_velocity_graupel,
            precip_at_surface=mp_full_surface_precip_graupel,
            precip=mp_full_precip_graupel,
            dtotal_energy=gfdl_mp_v3_total_energy_delta,
            u=gfdl_mp_v3_u,
            v=gfdl_mp_v3_v,
            w=gfdl_mp_v3_w,
            mode=Int(3),
        )

        self._ensure_non_negative_at_toa(field=mp_full_precip_graupel)

        # --------------------------------------------------
        # terminal fall of cloud water
        # --------------------------------------------------
        if self._mp_namelist.DO_PSD_WATER_FALL:
            self._compute_terminal_velocity_graupel_rain_snow_wrapper(
                condensate=gfdl_mp_v3_mixing_ratio_liquid,
                density=gfdl_mp_v3_density,
                density_factor=gfdl_mp_v3_density_factor,
                terminal_velocity=mp_full_terminal_velocity_liquid,
                tva=self._mp_config.TVAW,
                tvb=self._mp_config.TVBW,
                blin=self._mp_namelist.BLINW,
                mu=self._mp_namelist.MUW,
                v_min=self._mp_namelist.VW_MIN,
                v_max=self._mp_namelist.VW_MAX,
                v_fac=self._mp_namelist.VW_FAC,
                const_v=self._mp_namelist.CONST_VW,
            )
            self._set_heights(
                ze=self._sedimentation_locals.ze,
                zs=self._sedimentation_locals.zs,
                zt=self._sedimentation_locals.zt,
                dz=gfdl_mp_v3_dz,
                terminal_velocity=mp_full_terminal_velocity_liquid,
            )

            self._compute_terminal_fall(
                t=gfdl_mp_v3_t,
                ze=self._sedimentation_locals.ze,
                zs=self._sedimentation_locals.zs,
                zt=self._sedimentation_locals.zt,
                dz=gfdl_mp_v3_dz,
                dry_dp=gfdl_mp_v3_dry_dp,
                vapor=gfdl_mp_v3_mixing_ratio_vapor,
                ice=gfdl_mp_v3_mixing_ratio_ice,
                liquid=gfdl_mp_v3_mixing_ratio_liquid,
                graupel=gfdl_mp_v3_mixing_ratio_graupel,
                rain=gfdl_mp_v3_mixing_ratio_rain,
                snow=gfdl_mp_v3_mixing_ratio_snow,
                terminal_velocity=mp_full_terminal_velocity_liquid,
                precip_at_surface=mp_full_surface_precip_liquid,
                precip=mp_full_precip_liquid,
                dtotal_energy=gfdl_mp_v3_total_energy_delta,
                u=gfdl_mp_v3_u,
                v=gfdl_mp_v3_v,
                w=gfdl_mp_v3_w,
                mode=Int(2),
            )

            self._ensure_non_negative_at_toa(field=mp_full_precip_liquid)

        # --------------------------------------------------
        # terminal fall of rain
        # --------------------------------------------------
        self._compute_terminal_velocity_graupel_rain_snow_wrapper(
            condensate=gfdl_mp_v3_mixing_ratio_rain,
            density=gfdl_mp_v3_density,
            density_factor=gfdl_mp_v3_density_factor,
            terminal_velocity=mp_full_terminal_velocity_rain,
            tva=self._mp_config.TVAR,
            tvb=self._mp_config.TVBR,
            blin=self._mp_namelist.BLINR,
            mu=self._mp_namelist.MUR,
            v_min=self._mp_namelist.VR_MIN,
            v_max=self._mp_namelist.VR_MAX,
            v_fac=self._mp_namelist.VR_FAC,
            const_v=self._mp_namelist.CONST_VR,
        )

        self._set_heights(
            ze=self._sedimentation_locals.ze,
            zs=self._sedimentation_locals.zs,
            zt=self._sedimentation_locals.zt,
            dz=gfdl_mp_v3_dz,
            terminal_velocity=mp_full_terminal_velocity_rain,
        )

        self._compute_terminal_fall(
            t=gfdl_mp_v3_t,
            ze=self._sedimentation_locals.ze,
            zs=self._sedimentation_locals.zs,
            zt=self._sedimentation_locals.zt,
            dz=gfdl_mp_v3_dz,
            dry_dp=gfdl_mp_v3_dry_dp,
            vapor=gfdl_mp_v3_mixing_ratio_vapor,
            ice=gfdl_mp_v3_mixing_ratio_ice,
            liquid=gfdl_mp_v3_mixing_ratio_liquid,
            graupel=gfdl_mp_v3_mixing_ratio_graupel,
            rain=gfdl_mp_v3_mixing_ratio_rain,
            snow=gfdl_mp_v3_mixing_ratio_snow,
            terminal_velocity=mp_full_terminal_velocity_rain,
            precip_at_surface=mp_full_surface_precip_rain,
            precip=mp_full_precip_rain,
            dtotal_energy=gfdl_mp_v3_total_energy_delta,
            u=gfdl_mp_v3_u,
            v=gfdl_mp_v3_v,
            w=gfdl_mp_v3_w,
            mode=Int(4),
        )

        self._ensure_non_negative_at_toa(field=mp_full_precip_rain)
