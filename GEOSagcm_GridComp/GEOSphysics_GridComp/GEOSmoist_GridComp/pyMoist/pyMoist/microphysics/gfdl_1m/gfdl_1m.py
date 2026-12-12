from ndsl import NDSLRuntime, QuantityFactory, StencilFactory

from pyMoist.microphysics.gfdl_1m.config import GFDL1MConfig
from pyMoist.microphysics.gfdl_1m.diagnostics import GFDL1MDiagnostics
from pyMoist.microphysics.gfdl_1m.locals import GFDL1MLocals
from pyMoist.microphysics.gfdl_1m.macrophysics import GFDL1MMacrophysics
from pyMoist.microphysics.gfdl_1m.microphysics import GFDL1MMicrophysics
from pyMoist.microphysics.gfdl_1m.preprocessing import GFDL1MPreprocessing
from pyMoist.saturation_tables import get_saturation_vapor_pressure_table
from pyMoist.state import PhysicsState


class GFDL1M(NDSLRuntime):
    """Coordinate the four stages of a GFDL 1M microphysics timestep.

    Each call prepares derived fields, applies macrophysics and cloud microphysics,
    then computes diagnostics. See subclasses for more details on each stage.
    """

    def __init__(
        self,
        stencil_factory: StencilFactory,
        quantity_factory: QuantityFactory,
        config: GFDL1MConfig,
    ):
        super().__init__(stencil_factory)

        saturation_tables = get_saturation_vapor_pressure_table(stencil_factory)
        self._locals = GFDL1MLocals.make_locals(quantity_factory)

        self._preprocessing = GFDL1MPreprocessing(
            stencil_factory=stencil_factory,
            quantity_factory=quantity_factory,
            config=config,
            saturation_tables=saturation_tables,
        )
        self._macrophysics = GFDL1MMacrophysics(
            stencil_factory=stencil_factory,
            quantity_factory=quantity_factory,
            config=config,
            saturation_tables=saturation_tables,
            lid_level=self._preprocessing.lid_level,
        )
        self._microphysics = GFDL1MMicrophysics(
            stencil_factory=stencil_factory,
            quantity_factory=quantity_factory,
            config=config,
            lid_level=self._preprocessing.lid_level,
        )
        self._diagnostics = GFDL1MDiagnostics(
            stencil_factory=stencil_factory,
            quantity_factory=quantity_factory,
            config=config,
        )

    def __call__(
        self,
        state: PhysicsState,
    ):
        self._preprocessing(
            atmos_p_interface=state.atmos.p_interface,
            atmos_t=state.atmos.t,
            atmos_u=state.atmos.u,
            atmos_v=state.atmos.v,
            atmos_z_interface=state.atmos.z_interface,
            cloud_cloud_ice_sublimation=state.microphysics_state.cloud.cloud_ice_sublimation,
            cloud_cloud_liquid_evaporation=state.microphysics_state.cloud.cloud_liquid_evaporation,
            cloud_hydrostatic_pdf_iterations=state.microphysics_state.cloud.hydrostatic_pdf_iterations,
            cloud_relative_humidity_after_pdf=state.microphysics_state.cloud.relative_humidity_after_pdf,
            cloud_fraction=state.cloud_fraction,
            convection_shallow_convection_rain=state.convection_state.shallow_precipitation.rain,
            convection_shallow_convection_snow=state.convection_state.shallow_precipitation.snow,
            mixing_ratio=state.mixing_ratio,
            precipitation_at_surface_anvil_precipitation=state.microphysics_state.precipitation_at_surface.anvil_precipitation,
            precipitation_at_surface_anvil_snow=state.microphysics_state.precipitation_at_surface.anvil_snow,
            precipitation_at_surface_deep_convective_precipitation=state.microphysics_state.precipitation_at_surface.deep_convective_precipitation,
            precipitation_at_surface_deep_convective_snow=state.microphysics_state.precipitation_at_surface.deep_convective_snow,
            precipitation_at_surface_shallow_convective_precipitation=state.microphysics_state.precipitation_at_surface.shallow_convective_precipitation,
            precipitation_at_surface_shallow_convective_snow=state.microphysics_state.precipitation_at_surface.shallow_convective_snow,
            tendencies_dcloud_fraction_dt_macro=state.microphysics_state.tendencies.dcloud_fraction_dt_macro,
            tendencies_dgraupel_dt_macro=state.microphysics_state.tendencies.dgraupel_dt_macro,
            tendencies_dice_dt_macro=state.microphysics_state.tendencies.dice_dt_macro,
            tendencies_dliquid_dt_macro=state.microphysics_state.tendencies.dliquid_dt_macro,
            tendencies_drain_dt_macro=state.microphysics_state.tendencies.drain_dt_macro,
            tendencies_dsnow_dt_macro=state.microphysics_state.tendencies.dsnow_dt_macro,
            tendencies_dt_dt_macro=state.microphysics_state.tendencies.dt_dt_macro,
            tendencies_du_dt_macro=state.microphysics_state.tendencies.du_dt_macro,
            tendencies_dv_dt_macro=state.microphysics_state.tendencies.dv_dt_macro,
            tendencies_dvapor_dt_macro=state.microphysics_state.tendencies.dvapor_dt_macro,
            gfdl_1m_dp=self._locals.dp,
            gfdl_1m_dsaturation_specific_humidity=self._locals.dsaturation_specific_humidity,
            gfdl_1m_edge_height_above_surface=self._locals.edge_height_above_surface,
            gfdl_1m_layer_height_above_surface=self._locals.layer_height_above_surface,
            gfdl_1m_layer_thickness=self._locals.layer_thickness,
            gfdl_1m_lcl_level=self._locals.lcl_level,
            gfdl_1m_mass=self._locals.mass,
            gfdl_1m_mass_inverse=self._locals.mass_inverse,
            gfdl_1m_p_interface_mb=self._locals.p_interface_mb,
            gfdl_1m_p_mb=self._locals.p_mb,
            gfdl_1m_reflectivity=self._locals.reflectivity,
            gfdl_1m_saturation_specific_humidity=self._locals.saturation_specific_humidity,
            gfdl_1m_saturation_specific_humidity_ice=self._locals.saturation_specific_humidity_ice,
            gfdl_1m_saturation_specific_humidity_liquid=self._locals.saturation_specific_humidity_liquid,
            gfdl_1m_u_unmodified=self._locals.u_unmodified,
            gfdl_1m_v_unmodified=self._locals.v_unmodified,
        )
        self._macrophysics(
            atmos_t=state.atmos.t,
            atmos_u=state.atmos.u,
            atmos_v=state.atmos.v,
            boundary_layer_boundary_layer_level_for_uw_shallow_conv=state.boundary_layer.boundary_layer_level_for_uw_shallow_conv,
            boundary_layer_estimated_inversion_strength=state.boundary_layer.estimated_inversion_strength,
            cloud_buoyancy_flux=state.microphysics_state.cloud.buoyancy_flux,
            cloud_cloud_ice_sublimation=state.microphysics_state.cloud.cloud_ice_sublimation,
            cloud_cloud_liquid_evaporation=state.microphysics_state.cloud.cloud_liquid_evaporation,
            cloud_covariance_liquid_water_static_energy_and_total_water_specific_humidity=(
                state.microphysics_state.cloud.covariance_liquid_water_static_energy_and_total_water_specific_humidity
            ),
            cloud_critical_relative_humidity_for_pdf=state.microphysics_state.cloud.critical_relative_humidity_for_pdf,
            cloud_hydrostatic_pdf_iterations=state.microphysics_state.cloud.hydrostatic_pdf_iterations,
            cloud_liquid_water_flux=state.microphysics_state.cloud.liquid_water_flux,
            cloud_pdf_first_plume_fractional_area=state.microphysics_state.cloud.pdf_first_plume_fractional_area,
            cloud_relative_humidity_after_pdf=state.microphysics_state.cloud.relative_humidity_after_pdf,
            cloud_fraction=state.cloud_fraction,
            concentration=state.concentration,
            gfdl1m_fill_negative_tendency_cloud_macro=state.microphysics_state.gfdl1m_state.fill_negative_tendency_cloud_macro,
            grid_data=state.grid_data,
            liquid_water_static_energy=state.microphysics_state.liquid_water_static_energy,
            mixing_ratio=state.mixing_ratio,
            tendencies_dcloud_fraction_dt_macro=state.microphysics_state.tendencies.dcloud_fraction_dt_macro,
            tendencies_dgraupel_dt_macro=state.microphysics_state.tendencies.dgraupel_dt_macro,
            tendencies_dice_dt_macro=state.microphysics_state.tendencies.dice_dt_macro,
            tendencies_dliquid_dt_macro=state.microphysics_state.tendencies.dliquid_dt_macro,
            tendencies_drain_dt_macro=state.microphysics_state.tendencies.drain_dt_macro,
            tendencies_dsnow_dt_macro=state.microphysics_state.tendencies.dsnow_dt_macro,
            tendencies_dt_dt_macro=state.microphysics_state.tendencies.dt_dt_macro,
            tendencies_du_dt_macro=state.microphysics_state.tendencies.du_dt_macro,
            tendencies_dv_dt_macro=state.microphysics_state.tendencies.dv_dt_macro,
            tendencies_dvapor_dt_macro=state.microphysics_state.tendencies.dvapor_dt_macro,
            total_water=state.microphysics_state.total_water,
            vertical_motion=state.microphysics_state.vertical_motion,
            gfdl_1m_layer_height_above_surface=self._locals.layer_height_above_surface,
            gfdl_1m_mass=self._locals.mass,
            gfdl_1m_p_mb=self._locals.p_mb,
            gfdl_1m_saturation_specific_humidity_ice=self._locals.saturation_specific_humidity_ice,
            gfdl_1m_saturation_specific_humidity_liquid=self._locals.saturation_specific_humidity_liquid,
        )
        self._microphysics(
            anvil=state.microphysics_state.anvil,
            atmos_t=state.atmos.t,
            atmos_u=state.atmos.u,
            atmos_v=state.atmos.v,
            atmos_w=state.atmos.w,
            boundary_layer_estimated_inversion_strength=state.boundary_layer.estimated_inversion_strength,
            cloud_critical_relative_humidity_for_pdf=state.microphysics_state.cloud.critical_relative_humidity_for_pdf,
            cloud_fraction=state.cloud_fraction,
            cloud_particle_effective_radius=state.microphysics_state.cloud_particle_effective_radius,
            concentration=state.concentration,
            gfdl1m_fill_negative_tendency_cloud_micro=state.microphysics_state.gfdl1m_state.fill_negative_tendency_cloud_micro,
            gfdl1m_radar=state.microphysics_state.gfdl1m_state.radar,
            grid_data=state.grid_data,
            mixing_ratio=state.mixing_ratio,
            non_anvil_large_scale=state.microphysics_state.non_anvil_large_scale,
            precipitation_at_surface_graupel=state.microphysics_state.precipitation_at_surface.graupel,
            precipitation_at_surface_ice=state.microphysics_state.precipitation_at_surface.ice,
            precipitation_at_surface_rain=state.microphysics_state.precipitation_at_surface.rain,
            precipitation_at_surface_snow=state.microphysics_state.precipitation_at_surface.snow,
            precipitation_at_surface_water=state.microphysics_state.precipitation_at_surface.water,
            radiation_field=state.microphysics_state.radiation_field,
            surface_freezing_rainfall=state.microphysics_state.surface.freezing_rainfall,
            surface_icefall=state.microphysics_state.surface.icefall,
            surface_surface_geopotential_height=state.surface.surface_geopotential_height,
            tendencies_dcloud_fraction_dt_micro=state.microphysics_state.tendencies.dcloud_fraction_dt_micro,
            tendencies_dgraupel_dt_micro=state.microphysics_state.tendencies.dgraupel_dt_micro,
            tendencies_dice_dt_micro=state.microphysics_state.tendencies.dice_dt_micro,
            tendencies_dliquid_dt_micro=state.microphysics_state.tendencies.dliquid_dt_micro,
            tendencies_drain_dt_micro=state.microphysics_state.tendencies.drain_dt_micro,
            tendencies_dsnow_dt_micro=state.microphysics_state.tendencies.dsnow_dt_micro,
            tendencies_dt_dt_micro=state.microphysics_state.tendencies.dt_dt_micro,
            tendencies_du_dt_micro=state.microphysics_state.tendencies.du_dt_micro,
            tendencies_dv_dt_micro=state.microphysics_state.tendencies.dv_dt_micro,
            tendencies_dvapor_dt_micro=state.microphysics_state.tendencies.dvapor_dt_micro,
            gfdl_1m_dummy_field_no_read_no_write=self._locals._dummy_field_no_read_no_write,
            gfdl_1m_dcloud_fraction_dt=self._locals.dcloud_fraction_dt,
            gfdl_1m_dp=self._locals.dp,
            gfdl_1m_layer_thickness=self._locals.layer_thickness,
            gfdl_1m_layer_thickness_negative=self._locals.layer_thickness_negative,
            gfdl_1m_mass=self._locals.mass,
            gfdl_1m_p_mb=self._locals.p_mb,
            gfdl_1m_reflectivity=self._locals.reflectivity,
            gfdl_1m_temporary_3d=self._locals.temporary_3d,
        )
        self._diagnostics(
            atmos_t=state.atmos.t,
            atmos_w=state.atmos.w,
            cloud_ice_water_path=state.microphysics_state.cloud.ice_water_path,
            cloud_large_scale_rainwater_source=state.microphysics_state.cloud.large_scale_rainwater_source,
            cloud_liquid_water_path=state.microphysics_state.cloud.liquid_water_path,
            mass_fraction=state.microphysics_state.mass_fraction,
            mixing_ratio=state.mixing_ratio,
            radar_height_echo_top=state.microphysics_state.radar.height_echo_top,
            radar_rain_number_concentration=state.microphysics_state.radar.rain_number_concentration,
            radar_reflectivity_1km_agl=state.microphysics_state.radar.reflectivity_1km_agl,
            radar_reflectivity_max=state.microphysics_state.radar.reflectivity_max,
            radar_reflectivity_maximum_composite_10cm=state.microphysics_state.radar.reflectivity_maximum_composite_10cm,
            radar_reflectivity_minus_10_c=state.microphysics_state.radar.reflectivity_minus_10_c,
            tendencies_drain_dt_macro=state.microphysics_state.tendencies.drain_dt_macro,
            tendencies_drain_dt_micro=state.microphysics_state.tendencies.drain_dt_micro,
            tendencies_dt_dt_friction_pressure_weighted=state.microphysics_state.tendencies.dt_dt_friction_pressure_weighted,
            tendencies_du_dt_macro=state.microphysics_state.tendencies.du_dt_macro,
            tendencies_du_dt_micro=state.microphysics_state.tendencies.du_dt_micro,
            tendencies_dv_dt_macro=state.microphysics_state.tendencies.dv_dt_macro,
            tendencies_dv_dt_micro=state.microphysics_state.tendencies.dv_dt_micro,
            gfdl_1m_edge_height_above_surface=self._locals.edge_height_above_surface,
            gfdl_1m_layer_thickness=self._locals.layer_thickness,
            gfdl_1m_mass=self._locals.mass,
            gfdl_1m_p_mb=self._locals.p_mb,
            gfdl_1m_reflectivity=self._locals.reflectivity,
            gfdl_1m_temporary_3d=self._locals.temporary_3d,
            gfdl_1m_temporary_3d_2=self._locals.temporary_3d_2,
            gfdl_1m_u_unmodified=self._locals.u_unmodified,
            gfdl_1m_v_unmodified=self._locals.v_unmodified,
        )
