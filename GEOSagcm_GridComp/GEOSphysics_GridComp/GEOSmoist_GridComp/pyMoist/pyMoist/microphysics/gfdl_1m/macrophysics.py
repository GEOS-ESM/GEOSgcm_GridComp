import dataclasses

from ndsl import Local, LocalState, NDSLRuntime, Quantity, QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM
from ndsl.dsl.gt4py import FORWARD, PARALLEL, computation, interval, sqrt
from ndsl.dsl.typing import Float, FloatField, FloatFieldIJ, Int, IntFieldIJ
from ndsl.stencils.basic_operations import add, copy, set_value

from pyMoist.microphysics.gfdl_1m.config import GFDL1MConfig
from pyMoist.microphysics.gfdl_1m.state import GFDL1MState
from pyMoist.microphysics.state import LiquidWaterStaticEnergy, TotalWater, VerticalMotion
from pyMoist.saturation_tables import GlobalTable_saturation_tables, SaturationVaporPressureTable, saturation_specific_humidity
from pyMoist.shared.atmos_recipes import compute_estimated_inversion_strength_factor, fill_negative_q
from pyMoist.shared.cloud_processes import evaporate, fix_up_clouds, hydrostatic_pdf, melt_freeze, sublimate
from pyMoist.state import CloudFraction, Concentration, Grid, MixingRatio


def compute_macrophysics_factors(
    estimated_inversion_strength: FloatFieldIJ,
    surface_type: IntFieldIJ,
    layer_height_above_surface: FloatField,
    boundary_layer_level_for_uw_shallow_conv: FloatFieldIJ,
    min_rh_crit: FloatFieldIJ,
    turn_rh_crit: FloatFieldIJ,
):
    """Compute macrophysics factors based on estimated inversion strength and surface conditions.

    Args:
        estimated_inversion_strength (FloatFieldIJ)
        surface_type (IntFieldIJ)
        layer_height_above_surface (FloatField): Input field for height above the surface.
        boundary_layer_level_for_uw_shallow_conv (FloatFieldIJ): Input field for UW shallow-convection boundary-layer level.
        min_rh_crit (FloatFieldIJ): Output field for minimum critical relative humidity.
        turn_rh_crit (FloatFieldIJ): Output field for critical-relative-humidity transition height.
    """
    from __externals__ import MIN_RH_STABLE, MIN_RH_UNSTABLE, TURNRHCRIT_SFC

    with computation(FORWARD), interval(0, 1):
        fac_eis = compute_estimated_inversion_strength_factor(estimated_inversion_strength)
        min_rh_crit = MIN_RH_UNSTABLE * (1.0 - fac_eis) + MIN_RH_STABLE * fac_eis
        min_rh_crit = max(0.7, min_rh_crit)

        if TURNRHCRIT_SFC <= 0.0:
            # KPBLSC is converted to zero-based indexing by the Python interface.
            turn_rh_crit = layer_height_above_surface.at(K=int(boundary_layer_level_for_uw_shallow_conv + 0.5))
        else:
            turn_rh_crit = TURNRHCRIT_SFC


def compute_critical_relative_humidity(
    area: FloatFieldIJ,
    layer_height_above_surface: FloatField,
    min_rh_crit: FloatFieldIJ,
    turn_rh_crit: FloatFieldIJ,
    rh_crit: FloatField,
    alpha: FloatField,
    one_minus_alpha: FloatField,
):
    """Compute the critical relative humidity based on area, pressure, and threshold values.

    Args:
        area (FloatFieldIJ): Input field for horizontal grid-cell area.
        layer_height_above_surface (FloatField): Input field for height above the surface.
        min_rh_crit (FloatFieldIJ): Input field for minimum critical relative humidity.
        turn_rh_crit (FloatFieldIJ): Input field for critical-relative-humidity transition height.
        rh_crit (FloatField): Output field for critical relative humidity.
        alpha (FloatField): Output field for subgrid distribution parameter.
        one_minus_alpha (FloatField): Output field for complement of the subgrid distribution parameter.
    """
    from __externals__ import MAX_RH_CRIT, MIN_RH_CRIT, TURNRHCRIT_TOP

    with computation(PARALLEL), interval(...):
        transition_thickness = 0.25 * turn_rh_crit
        start_height = turn_rh_crit - transition_thickness
        min_rh_free = min(min_rh_crit, MIN_RH_CRIT + 0.05)
        if layer_height_above_surface >= turn_rh_crit:
            if layer_height_above_surface < TURNRHCRIT_TOP:
                upper_scale = (layer_height_above_surface - turn_rh_crit) / (TURNRHCRIT_TOP - turn_rh_crit)
                rh_crit = min_rh_crit - (min_rh_crit - min_rh_free) * upper_scale
            else:
                rh_crit = min_rh_free
        elif layer_height_above_surface <= start_height:
            rh_crit = MAX_RH_CRIT
        else:
            x_norm = (turn_rh_crit - layer_height_above_surface) / transition_thickness
            x_norm = max(0.0, min(1.0, x_norm))
            rh_crit = min_rh_crit + (MAX_RH_CRIT - min_rh_crit) * (x_norm * x_norm * (3.0 - 2.0 * x_norm))

        rh_crit = MAX_RH_CRIT + (rh_crit - MAX_RH_CRIT) * sqrt(sqrt(area / 1.0e10))
        # limit alpha to < 30 %
        alpha = max(0.0, min(0.30, (1.0 - rh_crit)))
        one_minus_alpha = 1.0 - alpha


def relative_humidity_after_pdf(t: FloatField, p_mb: FloatField, vapor: FloatField, esx: GlobalTable_saturation_tables, rh: FloatField):
    """Diagnose relative humidity from vapor mixing ratio and saturation specific humidity.

    Args:
        t (FloatField): Input field for air temperature.
        p_mb (FloatField): Input field for pressure in millibars.
        vapor (FloatField): Input field for water-vapor mixing ratio.
        esx (GlobalTable_saturation_tables)
        rh (FloatField): Output field for relative humidity.
    """

    with computation(PARALLEL), interval(...):
        qsat, dqsat = saturation_specific_humidity(t, p_mb * 100.0, esx)
        rh = vapor / qsat


def update_output_by_dt(input: FloatField, output: FloatField):
    """Update the output field based on the time derivative of the input field.

    Args:
        input (FloatField)
        output (FloatField)
    """
    from __externals__ import DTIME

    with computation(PARALLEL), interval(...):
        output = (input - output) / DTIME


@dataclasses.dataclass
class GFDL1MMacrophysicsLocals(LocalState):
    """Temporary fields for relative humidity profiles and the macrophysical cloud calculations."""

    min_rh_crit: Local = dataclasses.field(
        metadata={
            "name": "min_rh_crit",
            "dims": [I_DIM, J_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    turn_rh_crit: Local = dataclasses.field(
        metadata={
            "name": "turn_rh_crit",
            "dims": [I_DIM, J_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    rh_crit: Local = dataclasses.field(
        metadata={
            "name": "rh_crit",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    alpha: Local = dataclasses.field(
        metadata={
            "name": "alpha",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    one_minus_alpha: Local = dataclasses.field(
        metadata={
            "name": "one_minus_alpha",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    temporary_3d: Local = dataclasses.field(
        metadata={
            "name": "temporary_3d",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )
    dummy_field_no_read_write: Local = dataclasses.field(
        metadata={
            "name": "dummy_field_no_read_write",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )


class GFDL1MMacrophysics(NDSLRuntime):
    """Apply macrophysical cloud and phase-change processes to GFDL 1M state.

    Computes critical-relative-humidity fields, evolves cloud fraction and
    condensate with the hydrostatic PDF, applies configured evaporation,
    sublimation, and melt/freeze processes, and records macrophysics tendencies.
    """

    def __init__(
        self,
        stencil_factory: StencilFactory,
        quantity_factory: QuantityFactory,
        config: GFDL1MConfig,
        saturation_tables: SaturationVaporPressureTable,
        lid_level: int,
    ):
        # init NDSLRuntime
        super().__init__(stencil_factory)

        # make saturation tables visible at runtime
        self._saturation_tables = saturation_tables
        # NOTE: This is an orchestration workaround. Direct call to `self._saturation_tables.X`
        # fails closure capture for argument reconstruction at call time.
        self._esx = self._saturation_tables.esx
        self._esw = self._saturation_tables.esw
        self._lqu = self._saturation_tables.lqu
        self._ese = self._saturation_tables.ese
        self._frz = self._saturation_tables.frz

        # make config and fields visible at runtime
        self._config = config

        # initialize class specific locals
        self._locals = GFDL1MMacrophysicsLocals.make_locals(quantity_factory)

        # construct stencils

        # Fortran runs cloud macro only at/below the pressure lid.
        macro_factory = stencil_factory.restrict_vertical(k_start=lid_level)

        self._add = stencil_factory.from_dims_halo(
            func=add,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )
        self._compute_critical_relative_humidity = stencil_factory.from_dims_halo(
            func=compute_critical_relative_humidity,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "MAX_RH_CRIT": config.MAX_RH_CRIT,
                "MIN_RH_CRIT": config.MIN_RH_CRIT,
                "TURNRHCRIT_TOP": config.TURNRHCRIT_TOP,
            },
        )
        self._compute_macrophysics_factors = stencil_factory.from_dims_halo(
            func=compute_macrophysics_factors,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "MIN_RH_UNSTABLE": config.MIN_RH_UNSTABLE,
                "MIN_RH_STABLE": config.MIN_RH_STABLE,
                "TURNRHCRIT_SFC": config.TURNRHCRIT_SFC,
            },
        )
        self._copy = stencil_factory.from_dims_halo(
            func=copy,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )
        self._set_value = stencil_factory.from_dims_halo(
            func=set_value,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )
        self._evaporate = macro_factory.from_dims_halo(
            func=evaporate,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "DTIME": config.DT,
                "CCW_EVAP_EFF": config.CCW_EVAP_EFF,
                "LIQ_RADII_PARAM": config.LIQ_RADII_PARAM,
            },
        )
        self._fill_negative_q = stencil_factory.from_dims_halo(
            func=fill_negative_q,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"DTIME": config.DT},
        )
        self._fix_up_clouds = stencil_factory.from_dims_halo(
            func=fix_up_clouds,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"LID_LEVEL": lid_level},
        )
        self._relative_humidity_after_pdf = macro_factory.from_dims_halo(
            func=relative_humidity_after_pdf,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )
        self._hydrostatic_pdf = macro_factory.from_dims_halo(
            func=hydrostatic_pdf,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "DTIME": config.DT,
                "PDFSHAPE": config.PDFSHAPE,
                "USE_BERGERON": config.USE_BERGERON,
            },
        )
        self._melt_freeze = macro_factory.from_dims_halo(
            func=melt_freeze,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"DTIME": config.DT},
        )
        self._sublimate = macro_factory.from_dims_halo(
            func=sublimate,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "DTIME": config.DT,
                "CCI_EVAP_EFF": config.CCI_EVAP_EFF,
                "ICE_RADII_PARAM": config.ICE_RADII_PARAM,
            },
        )
        self._update_output_by_dt = stencil_factory.from_dims_halo(
            func=update_output_by_dt,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"DTIME": config.DT},
        )

    def __call__(
        self,
        atmos_t: Quantity,
        atmos_u: Quantity,
        atmos_v: Quantity,
        boundary_layer_boundary_layer_level_for_uw_shallow_conv: Quantity | None,
        boundary_layer_estimated_inversion_strength: Quantity,
        cloud_buoyancy_flux: Quantity,
        cloud_cloud_ice_sublimation: Quantity,
        cloud_cloud_liquid_evaporation: Quantity,
        cloud_covariance_liquid_water_static_energy_and_total_water_specific_humidity: Quantity,
        cloud_critical_relative_humidity_for_pdf: Quantity,
        cloud_hydrostatic_pdf_iterations: Quantity,
        cloud_liquid_water_flux: Quantity,
        cloud_pdf_first_plume_fractional_area: Quantity,
        cloud_relative_humidity_after_pdf: Quantity,
        cloud_fraction: CloudFraction,
        concentration: Concentration,
        gfdl1m_fill_negative_tendency_cloud_macro: GFDL1MState.FillNegativeTendencyCloudMacro,
        grid_data: Grid,
        liquid_water_static_energy: LiquidWaterStaticEnergy,
        mixing_ratio: MixingRatio,
        tendencies_dcloud_fraction_dt_macro: Quantity,
        tendencies_dgraupel_dt_macro: Quantity,
        tendencies_dice_dt_macro: Quantity,
        tendencies_dliquid_dt_macro: Quantity,
        tendencies_drain_dt_macro: Quantity,
        tendencies_dsnow_dt_macro: Quantity,
        tendencies_dt_dt_macro: Quantity,
        tendencies_du_dt_macro: Quantity,
        tendencies_dv_dt_macro: Quantity,
        tendencies_dvapor_dt_macro: Quantity,
        total_water: TotalWater,
        vertical_motion: VerticalMotion,
        gfdl_1m_layer_height_above_surface: Quantity,
        gfdl_1m_mass: Quantity,
        gfdl_1m_p_mb: Quantity,
        gfdl_1m_saturation_specific_humidity_ice: Quantity,
        gfdl_1m_saturation_specific_humidity_liquid: Quantity,
    ):

        # Snapshot the phase inputs before updating macrophysics tendencies.
        self._copy(input=atmos_u, output=tendencies_du_dt_macro)
        self._copy(input=atmos_v, output=tendencies_dv_dt_macro)
        self._copy(input=atmos_t, output=tendencies_dt_dt_macro)
        self._copy(input=mixing_ratio.vapor, output=tendencies_dvapor_dt_macro)
        self._add(summand_1=mixing_ratio.convective_liquid, summand_2=mixing_ratio.large_scale_liquid, sum=self._locals.temporary_3d)
        self._copy(input=self._locals.temporary_3d, output=tendencies_dliquid_dt_macro)
        self._add(summand_1=mixing_ratio.convective_ice, summand_2=mixing_ratio.large_scale_ice, sum=self._locals.temporary_3d)
        self._copy(input=self._locals.temporary_3d, output=tendencies_dice_dt_macro)
        self._add(summand_1=cloud_fraction.convective, summand_2=cloud_fraction.large_scale, sum=self._locals.temporary_3d)
        self._copy(input=self._locals.temporary_3d, output=tendencies_dcloud_fraction_dt_macro)
        self._copy(input=mixing_ratio.graupel, output=tendencies_dgraupel_dt_macro)
        self._copy(input=mixing_ratio.rain, output=tendencies_drain_dt_macro)
        self._copy(input=mixing_ratio.snow, output=tendencies_dsnow_dt_macro)
        self._set_value(field=cloud_cloud_liquid_evaporation, value=Float(0.0))
        self._set_value(field=cloud_cloud_ice_sublimation, value=Float(0.0))
        self._set_value(field=cloud_hydrostatic_pdf_iterations, value=Float(0.0))
        self._set_value(field=cloud_relative_humidity_after_pdf, value=Float(0.0))

        # compute miscellaneous factors used later in macrophysics
        self._compute_macrophysics_factors(
            estimated_inversion_strength=boundary_layer_estimated_inversion_strength,
            surface_type=grid_data.surface_type,
            layer_height_above_surface=gfdl_1m_layer_height_above_surface,
            boundary_layer_level_for_uw_shallow_conv=boundary_layer_boundary_layer_level_for_uw_shallow_conv,
            min_rh_crit=self._locals.min_rh_crit,
            turn_rh_crit=self._locals.turn_rh_crit,
        )

        # ensure physically reasonable values before macrophysics
        self._fix_up_clouds(
            t=atmos_t,
            vapor=mixing_ratio.vapor,
            type_one_ice=mixing_ratio.large_scale_ice,
            type_one_liquid=mixing_ratio.large_scale_liquid,
            type_one_cloud_fraction=cloud_fraction.large_scale,
            type_two_ice=mixing_ratio.convective_ice,
            type_two_liquid=mixing_ratio.convective_liquid,
            type_two_cloud_fraction=cloud_fraction.convective,
        )

        self._compute_critical_relative_humidity(
            area=grid_data.area,
            layer_height_above_surface=gfdl_1m_layer_height_above_surface,
            min_rh_crit=self._locals.min_rh_crit,
            turn_rh_crit=self._locals.turn_rh_crit,
            rh_crit=self._locals.rh_crit,
            alpha=self._locals.alpha,
            one_minus_alpha=self._locals.one_minus_alpha,
        )

        # export critical relative humidity if the state variable exists
        if cloud_critical_relative_humidity_for_pdf is not None:
            self._copy(input=self._locals.one_minus_alpha, output=cloud_critical_relative_humidity_for_pdf)

        # macrophysics core - hyrostatic pdf
        self._hydrostatic_pdf(
            convection_fraction=grid_data.convection_fraction,
            surface_type=grid_data.surface_type,
            p_mb=gfdl_1m_p_mb,
            layer_height_above_surface=gfdl_1m_layer_height_above_surface,
            t=atmos_t,
            alpha=self._locals.alpha,
            vapor=mixing_ratio.vapor,
            large_scale_cloud_fraction=cloud_fraction.large_scale,
            large_scale_ice=mixing_ratio.large_scale_ice,
            large_scale_liquid=mixing_ratio.large_scale_liquid,
            convective_cloud_fraction=cloud_fraction.convective,
            convective_ice=mixing_ratio.convective_ice,
            convective_liquid=mixing_ratio.convective_liquid,
            concentration_ice=concentration.ice,
            concentration_liquid=concentration.liquid,
            liquid_water_static_energy_flux=liquid_water_static_energy.flux,
            liquid_water_static_energy_variance=liquid_water_static_energy.variance,
            liquid_water_static_energy_third_moment=liquid_water_static_energy.third_moment,
            total_water_flux=total_water.flux,
            total_water_variance=total_water.variance,
            total_water_third_moment=total_water.third_moment,
            covariance_liquid_water_static_energy_and_total_water_specific_humidity=cloud_covariance_liquid_water_static_energy_and_total_water_specific_humidity,
            vertical_motion_variance=vertical_motion.variance,
            vertical_motion_third_moment=vertical_motion.third_moment,
            pdf_first_plume_fractional_area=cloud_pdf_first_plume_fractional_area,
            hydrostatic_pdf_iterations=cloud_hydrostatic_pdf_iterations,
            buoyancy_flux=cloud_buoyancy_flux,
            liquid_water_flux=cloud_liquid_water_flux,
            bergeron_needs_preexisting=False,
            use_sc_ice=False,
            sc_ice=self._locals.dummy_field_no_read_write,
            iteration_method=Int(1),
            ese=self._ese,
            esw=self._esw,
            esx=self._esx,
            estfrz=self._frz,
            estlqu=self._lqu,
        )

        self._relative_humidity_after_pdf(
            t=atmos_t,
            p_mb=gfdl_1m_p_mb,
            vapor=mixing_ratio.vapor,
            esx=self._esx,
            rh=cloud_relative_humidity_after_pdf,
        )

        # melt/freeze particles if enabled
        if self._config.MELTFRZ_CLDMACRO:
            self._melt_freeze(
                convection_fraction=grid_data.convection_fraction,
                surface_type=grid_data.surface_type,
                t=atmos_t,
                liquid=mixing_ratio.convective_liquid,
                ice=mixing_ratio.convective_ice,
            )

        # cloud water evaporation - if enabled, else done in the GFDL microphysics core
        if self._config.CCW_EVAP_EFF > 0.0:
            self._copy(input=mixing_ratio.vapor, output=cloud_cloud_liquid_evaporation)

            self._evaporate(
                convection_fraction=grid_data.convection_fraction,
                p_mb=gfdl_1m_p_mb,
                t=atmos_t,
                vapor=mixing_ratio.vapor,
                rh_crit=self._locals.one_minus_alpha,
                liquid=mixing_ratio.convective_liquid,
                ice=mixing_ratio.convective_ice,
                cloud_fraction=cloud_fraction.convective,
                concentration_liquid=concentration.liquid,
                saturation_specific_humidity=gfdl_1m_saturation_specific_humidity_liquid,
            )

            self._update_output_by_dt(input=mixing_ratio.vapor, output=cloud_cloud_liquid_evaporation)

        # cloud ice sublimation - if enabled, else done in the GFDL microphysics core
        if self._config.CCI_EVAP_EFF > 0.0:
            self._copy(input=mixing_ratio.vapor, output=cloud_cloud_ice_sublimation)

            self._sublimate(
                convection_fraction=grid_data.convection_fraction,
                p_mb=gfdl_1m_p_mb,
                t=atmos_t,
                vapor=mixing_ratio.vapor,
                rh_crit=self._locals.one_minus_alpha,
                liquid=mixing_ratio.convective_liquid,
                ice=mixing_ratio.convective_ice,
                cloud_fraction=cloud_fraction.convective,
                saturation_specific_humidity=gfdl_1m_saturation_specific_humidity_ice,
                concentration_ice=concentration.ice,
            )

            self._update_output_by_dt(input=mixing_ratio.vapor, output=cloud_cloud_ice_sublimation)

        # repair any remaining non-physical values
        self._fix_up_clouds(
            t=atmos_t,
            vapor=mixing_ratio.vapor,
            type_one_ice=mixing_ratio.large_scale_ice,
            type_one_liquid=mixing_ratio.large_scale_liquid,
            type_one_cloud_fraction=cloud_fraction.large_scale,
            type_two_ice=mixing_ratio.convective_ice,
            type_two_liquid=mixing_ratio.convective_liquid,
            type_two_cloud_fraction=cloud_fraction.convective,
        )

        # eliminate any negative values in the following quantities
        if gfdl1m_fill_negative_tendency_cloud_macro.vapor is not None:
            self._fill_negative_q(q=mixing_ratio.vapor, dqdt=gfdl1m_fill_negative_tendency_cloud_macro.vapor, mass=gfdl_1m_mass, fill_dqdt=True)
        else:
            self._fill_negative_q(q=mixing_ratio.vapor, dqdt=self._locals.dummy_field_no_read_write, mass=gfdl_1m_mass, fill_dqdt=False)
        if gfdl1m_fill_negative_tendency_cloud_macro.large_scale_ice is not None:
            self._fill_negative_q(
                q=mixing_ratio.large_scale_ice,
                dqdt=gfdl1m_fill_negative_tendency_cloud_macro.large_scale_ice,
                mass=gfdl_1m_mass,
                fill_dqdt=True,
            )
        else:
            self._fill_negative_q(q=mixing_ratio.large_scale_ice, dqdt=self._locals.dummy_field_no_read_write, mass=gfdl_1m_mass, fill_dqdt=False)
        if gfdl1m_fill_negative_tendency_cloud_macro.large_scale_liquid is not None:
            self._fill_negative_q(
                q=mixing_ratio.large_scale_liquid,
                dqdt=gfdl1m_fill_negative_tendency_cloud_macro.large_scale_liquid,
                mass=gfdl_1m_mass,
                fill_dqdt=True,
            )
        else:
            self._fill_negative_q(q=mixing_ratio.large_scale_liquid, dqdt=self._locals.dummy_field_no_read_write, mass=gfdl_1m_mass, fill_dqdt=False)
        if gfdl1m_fill_negative_tendency_cloud_macro.convective_ice is not None:
            self._fill_negative_q(
                q=mixing_ratio.convective_ice,
                dqdt=gfdl1m_fill_negative_tendency_cloud_macro.convective_ice,
                mass=gfdl_1m_mass,
                fill_dqdt=True,
            )
        else:
            self._fill_negative_q(q=mixing_ratio.convective_ice, dqdt=self._locals.dummy_field_no_read_write, mass=gfdl_1m_mass, fill_dqdt=False)
        if gfdl1m_fill_negative_tendency_cloud_macro.convective_liquid is not None:
            self._fill_negative_q(
                q=mixing_ratio.convective_liquid,
                dqdt=gfdl1m_fill_negative_tendency_cloud_macro.convective_liquid,
                mass=gfdl_1m_mass,
                fill_dqdt=True,
            )
        else:
            self._fill_negative_q(q=mixing_ratio.convective_liquid, dqdt=self._locals.dummy_field_no_read_write, mass=gfdl_1m_mass, fill_dqdt=False)
        if gfdl1m_fill_negative_tendency_cloud_macro.graupel is not None:
            self._fill_negative_q(q=mixing_ratio.graupel, dqdt=gfdl1m_fill_negative_tendency_cloud_macro.graupel, mass=gfdl_1m_mass, fill_dqdt=True)
        else:
            self._fill_negative_q(q=mixing_ratio.graupel, dqdt=self._locals.dummy_field_no_read_write, mass=gfdl_1m_mass, fill_dqdt=False)
        if gfdl1m_fill_negative_tendency_cloud_macro.rain is not None:
            self._fill_negative_q(q=mixing_ratio.rain, dqdt=gfdl1m_fill_negative_tendency_cloud_macro.rain, mass=gfdl_1m_mass, fill_dqdt=True)
        else:
            self._fill_negative_q(q=mixing_ratio.rain, dqdt=self._locals.dummy_field_no_read_write, mass=gfdl_1m_mass, fill_dqdt=False)
        if gfdl1m_fill_negative_tendency_cloud_macro.snow is not None:
            self._fill_negative_q(q=mixing_ratio.snow, dqdt=gfdl1m_fill_negative_tendency_cloud_macro.snow, mass=gfdl_1m_mass, fill_dqdt=True)
        else:
            self._fill_negative_q(q=mixing_ratio.snow, dqdt=self._locals.dummy_field_no_read_write, mass=gfdl_1m_mass, fill_dqdt=False)

        # update macrophysics tendencies
        self._update_output_by_dt(input=atmos_u, output=tendencies_du_dt_macro)
        self._update_output_by_dt(input=atmos_v, output=tendencies_dv_dt_macro)
        self._update_output_by_dt(input=atmos_t, output=tendencies_dt_dt_macro)
        self._update_output_by_dt(input=mixing_ratio.vapor, output=tendencies_dvapor_dt_macro)
        self._add(summand_1=mixing_ratio.convective_liquid, summand_2=mixing_ratio.large_scale_liquid, sum=self._locals.temporary_3d)
        self._update_output_by_dt(input=self._locals.temporary_3d, output=tendencies_dliquid_dt_macro)
        self._add(summand_1=mixing_ratio.convective_ice, summand_2=mixing_ratio.large_scale_ice, sum=self._locals.temporary_3d)
        self._update_output_by_dt(input=self._locals.temporary_3d, output=tendencies_dice_dt_macro)
        self._add(summand_1=cloud_fraction.convective, summand_2=cloud_fraction.large_scale, sum=self._locals.temporary_3d)
        self._update_output_by_dt(input=self._locals.temporary_3d, output=tendencies_dcloud_fraction_dt_macro)
        self._update_output_by_dt(input=mixing_ratio.graupel, output=tendencies_dgraupel_dt_macro)
        self._update_output_by_dt(input=mixing_ratio.rain, output=tendencies_drain_dt_macro)
        self._update_output_by_dt(input=mixing_ratio.snow, output=tendencies_dsnow_dt_macro)
