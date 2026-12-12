from ndsl import NDSLRuntime, Quantity, QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM
from ndsl.dsl.gt4py import FORWARD, computation, interval
from ndsl.dsl.typing import FloatField, FloatFieldIJ
from ndsl.stencils.basic_operations import add, copy

from pyMoist.microphysics.gfdl_1m.config import GFDL1MConfig
from pyMoist.microphysics.gfdl_1m.state import GFDL1MState
from pyMoist.shared.atmos_recipes import dissipative_kinetic_energy_heating
from pyMoist.shared.radar import RadarDiagnostics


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
        state: GFDL1MState,
        gfdl_1m_edge_height_above_surface: Quantity,
        gfdl_1m_layer_thickness: Quantity,
        gfdl_1m_mass: Quantity,
        gfdl_1m_p_mb: Quantity,
        gfdl_1m_reflectivity: Quantity,
        gfdl_1m_temporary_3d: Quantity,
        gfdl_1m_temporary_3d_2: Quantity,
        gfdl_1m_u_unmodified: Quantity,
        gfdl_1m_v_unmodified: Quantity,
    ):
        """Compute various diagnostic terms outputs."""
        if state.large_scale_rainwater_source is not None:
            self._add(
                summand_1=state.tendencies.drain_dt_macro,
                summand_2=state.tendencies.drain_dt_micro,
                sum=state.large_scale_rainwater_source,
            )

        if state.tendencies.dt_dt_friction_pressure_weighted is not None:
            # Dissipative heating tendency from kinetic energy across the macro/micro physics
            self._add(
                summand_1=state.tendencies.du_dt_macro,
                summand_2=state.tendencies.du_dt_micro,
                sum=gfdl_1m_temporary_3d,
            )
            self._add(
                summand_1=state.tendencies.dv_dt_macro,
                summand_2=state.tendencies.dv_dt_micro,
                sum=gfdl_1m_temporary_3d_2,
            )
            self._dissipative_kinetic_energy_heating(
                mass=gfdl_1m_mass,
                u=gfdl_1m_u_unmodified,
                v=gfdl_1m_v_unmodified,
                du=gfdl_1m_temporary_3d,
                dv=gfdl_1m_temporary_3d_2,
                dt=state.tendencies.dt_dt_friction_pressure_weighted,
            )

        # call the shared radar diagnostics
        self._radar_diagnostics(
            state=state,
            gfdl_1m_edge_height_above_surface=gfdl_1m_edge_height_above_surface,
            gfdl_1m_layer_thickness=gfdl_1m_layer_thickness,
            gfdl_1m_p_mb=gfdl_1m_p_mb,
            gfdl_1m_reflectivity=gfdl_1m_reflectivity,
            gfdl_1m_temporary_3d_2=gfdl_1m_temporary_3d_2,
        )

        if state.mass_fraction.suspended_graupel is not None:
            self._copy(input=state.mixing_ratio.graupel, output=state.mass_fraction.suspended_graupel)
        if state.mass_fraction.suspended_rain is not None:
            self._copy(input=state.mixing_ratio.rain, output=state.mass_fraction.suspended_rain)
        if state.mass_fraction.suspended_snow is not None:
            self._copy(input=state.mixing_ratio.snow, output=state.mass_fraction.suspended_snow)

        if state.ice_water_path is not None:
            self._compute_ice_water_path(
                convective_ice=state.mixing_ratio.convective_ice,
                large_scale_ice=state.mixing_ratio.large_scale_ice,
                graupel=state.mixing_ratio.graupel,
                snow=state.mixing_ratio.snow,
                mass=gfdl_1m_mass,
                ice_water_path=state.ice_water_path,
            )

        if state.liquid_water_path is not None:
            self._compute_liquid_water_path(
                convective_liquid=state.mixing_ratio.convective_liquid,
                large_scale_liquid=state.mixing_ratio.large_scale_liquid,
                rain=state.mixing_ratio.rain,
                mass=gfdl_1m_mass,
                liquid_water_path=state.liquid_water_path,
            )
