from ndsl import NDSLRuntime, Quantity, QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM
from ndsl.dsl.gt4py import FORWARD, computation, interval
from ndsl.dsl.typing import FloatField, FloatFieldIJ
from ndsl.stencils.basic_operations import add, copy

from pyMoist.microphysics.gfdl_1m.config import GFDL1MConfig
from pyMoist.microphysics.state import MassFraction
from pyMoist.shared.atmos_recipes import dissipative_kinetic_energy_heating
from pyMoist.shared.radar import RadarDiagnostics
from pyMoist.state import MixingRatio


def compute_ice_water_path(
    convective_ice: FloatField,
    large_scale_ice: FloatField,
    graupel: FloatField,
    snow: FloatField,
    mass: FloatField,
    ice_water_path: FloatFieldIJ,
):
    """Compute ice water path throughout a column.

    Args:
        convective_ice (FloatField)
        large_scale_ice (FloatField)
        graupel (FloatField): Input field for graupel mixing ratio.
        snow (FloatField): Input field for snow mixing ratio.
        mass (FloatField)
        ice_water_path (FloatFieldIJ)
    """
    with computation(FORWARD), interval(0, 1):
        ice_water_path = 0.0

    with computation(FORWARD), interval(...):
        ice_water_path += (convective_ice + large_scale_ice + snow + graupel) * mass


def compute_liquid_water_path(
    convective_liquid: FloatField,
    large_scale_liquid: FloatField,
    rain: FloatField,
    mass: FloatField,
    liquid_water_path: FloatFieldIJ,
):
    """Compute liquid water path throughout a column.

    Args:
        convective_liquid (FloatField)
        large_scale_liquid (FloatField)
        rain (FloatField): Input field for rain mixing ratio.
        mass (FloatField)
        liquid_water_path (FloatFieldIJ)
    """
    with computation(FORWARD), interval(0, 1):
        liquid_water_path = 0.0

    with computation(FORWARD), interval(...):
        liquid_water_path += (convective_liquid + large_scale_liquid + rain) * mass


class GFDL1MDiagnostics(NDSLRuntime):
    """Compute diagnostic products from the GFDL 1M state and tendencies.

    Runs radar diagnostics and fills enabled outputs for dissipative heating,
    large-scale rainwater sources, suspended precipitation mass fractions, and
    ice and liquid water paths.
    """

    def __init__(
        self,
        stencil_factory: StencilFactory,
        quantity_factory: QuantityFactory,
        config: GFDL1MConfig,
    ):
        super().__init__(stencil_factory)

        # make config and fields visible at runtime
        self._config = config

        self._add = stencil_factory.from_dims_halo(func=add, compute_dims=[I_DIM, J_DIM, K_DIM])
        self._compute_ice_water_path = stencil_factory.from_dims_halo(
            func=compute_ice_water_path,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )
        self._compute_liquid_water_path = stencil_factory.from_dims_halo(
            func=compute_liquid_water_path,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )
        self._copy = stencil_factory.from_dims_halo(func=copy, compute_dims=[I_DIM, J_DIM, K_DIM])
        self._dissipative_kinetic_energy_heating = stencil_factory.from_dims_halo(
            func=dissipative_kinetic_energy_heating,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )
        self._radar_diagnostics = RadarDiagnostics(stencil_factory, quantity_factory)

    def __call__(
        self,
        atmos_t: Quantity,
        atmos_w: Quantity,
        cloud_ice_water_path: Quantity,  # Optional in host state.
        cloud_large_scale_rainwater_source: Quantity,  # Optional in host state.
        cloud_liquid_water_path: Quantity,  # Optional in host state.
        mass_fraction: MassFraction,
        mixing_ratio: MixingRatio,
        radar_height_echo_top: Quantity,  # Optional in host state.
        radar_rain_number_concentration: Quantity,  # Optional in host state.
        radar_reflectivity_1km_agl: Quantity,  # Optional in host state.
        radar_reflectivity_max: Quantity,  # Optional in host state.
        radar_reflectivity_maximum_composite_10cm: Quantity,  # Optional in host state.
        radar_reflectivity_minus_10_c: Quantity,  # Optional in host state.
        tendencies_drain_dt_macro: Quantity,
        tendencies_drain_dt_micro: Quantity,
        tendencies_dt_dt_friction_pressure_weighted: Quantity,  # Optional in host state.
        tendencies_du_dt_macro: Quantity,
        tendencies_du_dt_micro: Quantity,
        tendencies_dv_dt_macro: Quantity,
        tendencies_dv_dt_micro: Quantity,
        edge_height_above_surface: Quantity,
        layer_thickness: Quantity,
        mass: Quantity,
        p_mb: Quantity,
        reflectivity: Quantity,
        temporary_3d: Quantity,
        temporary_3d_2: Quantity,
        u_unmodified: Quantity,
        v_unmodified: Quantity,
    ):
        """Compute various diagnostic terms outputs."""
        if cloud_large_scale_rainwater_source is not None:
            self._add(
                summand_1=tendencies_drain_dt_macro,
                summand_2=tendencies_drain_dt_micro,
                sum=cloud_large_scale_rainwater_source,
            )

        if tendencies_dt_dt_friction_pressure_weighted is not None:
            # Dissipative heating tendency from kinetic energy across the macro/micro physics
            self._add(
                summand_1=tendencies_du_dt_macro,
                summand_2=tendencies_du_dt_micro,
                sum=temporary_3d,
            )
            self._add(
                summand_1=tendencies_dv_dt_macro,
                summand_2=tendencies_dv_dt_micro,
                sum=temporary_3d_2,
            )
            self._dissipative_kinetic_energy_heating(
                mass=mass,
                u=u_unmodified,
                v=v_unmodified,
                du=temporary_3d,
                dv=temporary_3d_2,
                dt=tendencies_dt_dt_friction_pressure_weighted,
            )

        # call the shared radar diagnostics
        self._radar_diagnostics(
            atmos_t=atmos_t,
            atmos_w=atmos_w,
            mixing_ratio_graupel=mixing_ratio.graupel,
            mixing_ratio_rain=mixing_ratio.rain,
            mixing_ratio_snow=mixing_ratio.snow,
            mixing_ratio_vapor=mixing_ratio.vapor,
            radar_height_echo_top=radar_height_echo_top,
            radar_rain_number_concentration=radar_rain_number_concentration,
            radar_reflectivity_1km_agl=radar_reflectivity_1km_agl,
            radar_reflectivity_max=radar_reflectivity_max,
            radar_reflectivity_maximum_composite_10cm=radar_reflectivity_maximum_composite_10cm,
            radar_reflectivity_minus_10_c=radar_reflectivity_minus_10_c,
            gfdl_1m_edge_height_above_surface=edge_height_above_surface,
            gfdl_1m_layer_thickness=layer_thickness,
            gfdl_1m_p_mb=p_mb,
            gfdl_1m_reflectivity=reflectivity,
            gfdl_1m_temporary_3d_2=temporary_3d_2,
        )

        if mass_fraction.suspended_graupel is not None:
            self._copy(input=mixing_ratio.graupel, output=mass_fraction.suspended_graupel)
        if mass_fraction.suspended_rain is not None:
            self._copy(input=mixing_ratio.rain, output=mass_fraction.suspended_rain)
        if mass_fraction.suspended_snow is not None:
            self._copy(input=mixing_ratio.snow, output=mass_fraction.suspended_snow)

        if cloud_ice_water_path is not None:
            self._compute_ice_water_path(
                convective_ice=mixing_ratio.convective_ice,
                large_scale_ice=mixing_ratio.large_scale_ice,
                graupel=mixing_ratio.graupel,
                snow=mixing_ratio.snow,
                mass=mass,
                ice_water_path=cloud_ice_water_path,
            )

        if cloud_liquid_water_path is not None:
            self._compute_liquid_water_path(
                convective_liquid=mixing_ratio.convective_liquid,
                large_scale_liquid=mixing_ratio.large_scale_liquid,
                rain=mixing_ratio.rain,
                mass=mass,
                liquid_water_path=cloud_liquid_water_path,
            )
