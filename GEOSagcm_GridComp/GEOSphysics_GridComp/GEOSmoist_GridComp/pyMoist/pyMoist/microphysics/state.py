import dataclasses

from ndsl import Quantity, State
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.dsl.typing import Float

from pyMoist.microphysics.gfdl_1m.state import GFDL1MState


@dataclasses.dataclass
class MicrophysicsSurface(State):
    """Surface fields used by microphysics schemes."""

    surface_temperature: Quantity | None = dataclasses.field(
        metadata={
            "name": "surface_temperature",
            "dims": [I_DIM, J_DIM],
            "units": "K",
            "dtype": Float,
        }
    )
    icefall: Quantity = dataclasses.field(
        metadata={
            "name": "icefall",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    freezing_rainfall: Quantity = dataclasses.field(
        metadata={
            "name": "freezing_rainfall",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class Radar(State):
    """Radar reflectivity and echo-top diagnostics."""

    height_echo_top: Quantity | None = dataclasses.field(
        metadata={
            "name": "height_echo_top",
            "dims": [I_DIM, J_DIM],
            "units": "m",
            "dtype": Float,
        }
    )
    rain_number_concentration: Quantity | None = dataclasses.field(
        metadata={
            "name": "rain_number_concentration",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "m-3",
            "dtype": Float,
        }
    )
    reflectivity_1km_agl: Quantity | None = dataclasses.field(
        metadata={
            "name": "reflectivity_1km_agl",
            "dims": [I_DIM, J_DIM],
            "units": "dBZ",
            "dtype": Float,
        }
    )
    reflectivity_max: Quantity | None = dataclasses.field(
        metadata={
            "name": "reflectivity_max",
            "dims": [I_DIM, J_DIM],
            "units": "dBZ",
            "dtype": Float,
        }
    )
    reflectivity_maximum_composite_10cm: Quantity | None = dataclasses.field(
        metadata={
            "name": "reflectivity_maximum_composite_10cm",
            "dims": [I_DIM, J_DIM],
            "units": "dBZ",
            "dtype": Float,
        }
    )
    reflectivity_minus_10_c: Quantity | None = dataclasses.field(
        metadata={
            "name": "reflectivity_minus_10_c",
            "dims": [I_DIM, J_DIM],
            "units": "dBZ",
            "dtype": Float,
        }
    )
    reflectivity_simulated: Quantity = dataclasses.field(
        metadata={
            "name": "reflectivity",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "dBZ",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class CloudDiagnostics(State):
    """Cloud, subgrid and moisture-process diagnostics."""

    pdf_first_plume_fractional_area: Quantity = dataclasses.field(
        metadata={
            "name": "pdf_first_plume_fractional_area",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "1",
            "dtype": Float,
        }
    )
    covariance_liquid_water_static_energy_and_total_water_specific_humidity: Quantity = dataclasses.field(
        metadata={
            "name": "covariance_liquid_water_static_energy_and_total_water_specific_humudity",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "K",
            "dtype": Float,
        }
    )
    cloud_liquid_evaporation: Quantity = dataclasses.field(
        metadata={
            "name": "cloud_liquid_evaporation",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    cloud_ice_sublimation: Quantity = dataclasses.field(
        metadata={
            "name": "cloud_ice_sublimation",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    relative_humidity_after_pdf: Quantity = dataclasses.field(
        metadata={
            "name": "relative_humidity_after_pdf",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "1",
            "dtype": Float,
        }
    )
    buoyancy_flux: Quantity = dataclasses.field(
        metadata={
            "name": "buoyancy_flux",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "1",
            "dtype": Float,
        }
    )
    liquid_water_flux: Quantity = dataclasses.field(
        metadata={
            "name": "liquid_water_flux",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 m s-1",
            "dtype": Float,
        }
    )
    hydrostatic_pdf_iterations: Quantity = dataclasses.field(
        metadata={
            "name": "hydrostatic_pdf_iterations",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "1",
            "dtype": Float,
        }
    )
    critical_relative_humidity_for_pdf: Quantity = dataclasses.field(
        metadata={
            "name": "critical_relative_humidity_for_pdf",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "1",
            "dtype": Float,
        }
    )
    large_scale_rainwater_source: Quantity | None = dataclasses.field(
        metadata={
            "name": "large_scale_rainwater_source",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    ice_water_path: Quantity | None = dataclasses.field(
        metadata={
            "name": "ice_water_path",
            "dims": [I_DIM, J_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    liquid_water_path: Quantity | None = dataclasses.field(
        metadata={
            "name": "liquid_water_path",
            "dims": [I_DIM, J_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class VerticalMotion(State):
    """Vertical velocity variance and third moment."""

    variance: Quantity = dataclasses.field(
        metadata={
            "name": "variance",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "m2 s-2",
            "dtype": Float,
        }
    )
    third_moment: Quantity = dataclasses.field(
        metadata={
            "name": "third_moment",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "m3 s-3",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class LiquidWaterStaticEnergy(State):
    """
    Units:
        flux: K m s-1
        variance: K+2
        third_moment: K+3
    """

    flux: Quantity = dataclasses.field(
        metadata={
            "name": "flux",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "K m s-1",
            "dtype": Float,
        }
    )
    variance: Quantity = dataclasses.field(
        metadata={
            "name": "variance",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "K+2",
            "dtype": Float,
        }
    )
    third_moment: Quantity = dataclasses.field(
        metadata={
            "name": "third_moment",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "K+3",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class TotalWater(State):
    """
    Optional outputs of Hydrostatic PDF for PDF_Shape=5

    Units:
        flux: kg kg-1 m s-1
        variance: 1
        third_moment: 1
    """

    flux: Quantity = dataclasses.field(
        metadata={
            "name": "flux",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 m s-1",
            "dtype": Float,
        }
    )
    variance: Quantity = dataclasses.field(
        metadata={
            "name": "variance",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "1",
            "dtype": Float,
        }
    )
    third_moment: Quantity = dataclasses.field(
        metadata={
            "name": "third_moment",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "1",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class RadiationField(State):
    """Combined cloud and hydrometeor fields prepared for radiation coupling."""

    cloud_fraction: Quantity = dataclasses.field(
        metadata={
            "name": "cloud_fraction",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1",
            "dtype": Float,
        }
    )
    vapor: Quantity = dataclasses.field(
        metadata={
            "name": "vapor",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1",
            "dtype": Float,
        }
    )
    liquid: Quantity = dataclasses.field(
        metadata={
            "name": "liquid",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1",
            "dtype": Float,
        }
    )
    ice: Quantity = dataclasses.field(
        metadata={
            "name": "cloud_fraction",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1",
            "dtype": Float,
        }
    )
    rain: Quantity = dataclasses.field(
        metadata={
            "name": "cloud_fraction",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1",
            "dtype": Float,
        }
    )
    snow: Quantity = dataclasses.field(
        metadata={
            "name": "cloud_fraction",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1",
            "dtype": Float,
        }
    )
    graupel: Quantity = dataclasses.field(
        metadata={
            "name": "graupel",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class CloudParticleEffectiveRadius(State):
    """Effective radii of cloud ice and liquid droplets."""

    ice: Quantity = dataclasses.field(
        metadata={
            "name": "ice",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "m",
            "dtype": Float,
        }
    )
    liquid: Quantity = dataclasses.field(
        metadata={
            "name": "liquid",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "m",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class Anvil(State):
    """Liquid and ice precipitation fluxes attributed to convective anvils."""

    liquid_precip_flux: Quantity = dataclasses.field(
        metadata={
            "name": "liquid_precip_flux",
            "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    ice_precip_flux: Quantity = dataclasses.field(
        metadata={
            "name": "ice_precip_flux",
            "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class Tendencies(State):
    """Macrophysical and microphysical tendencies for water species, clouds, winds, and temperature."""

    dcloud_fraction_dt_macro: Quantity = dataclasses.field(
        metadata={
            "name": "dcloud_fraction_dt_macro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    dvapor_dt_macro: Quantity = dataclasses.field(
        metadata={
            "name": "dvapor_dt_macro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    dice_dt_macro: Quantity = dataclasses.field(
        metadata={
            "name": "dice_dt_macro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    dliquid_dt_macro: Quantity = dataclasses.field(
        metadata={
            "name": "dliquid_dt_macro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    drain_dt_macro: Quantity = dataclasses.field(
        metadata={
            "name": "drain_dt_macro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    dgraupel_dt_macro: Quantity = dataclasses.field(
        metadata={
            "name": "dgraupel_dt_macro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    dsnow_dt_macro: Quantity = dataclasses.field(
        metadata={
            "name": "dsnow_dt_macro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    du_dt_macro: Quantity = dataclasses.field(
        metadata={
            "name": "du_dt_macro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "m s-2",
            "dtype": Float,
        }
    )
    dv_dt_macro: Quantity = dataclasses.field(
        metadata={
            "name": "dv_dt_macro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "m s-2",
            "dtype": Float,
        }
    )
    dt_dt_macro: Quantity = dataclasses.field(
        metadata={
            "name": "dt_dt_macro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "K s-1",
            "dtype": Float,
        }
    )
    dcloud_fraction_dt_micro: Quantity = dataclasses.field(
        metadata={
            "name": "dcloud_fraction_dt_micro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    dvapor_dt_micro: Quantity = dataclasses.field(
        metadata={
            "name": "dvapor_dt_micro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    dice_dt_micro: Quantity = dataclasses.field(
        metadata={
            "name": "dice_dt_micro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    dliquid_dt_micro: Quantity = dataclasses.field(
        metadata={
            "name": "dliquid_dt_micro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    drain_dt_micro: Quantity = dataclasses.field(
        metadata={
            "name": "drain_dt_micro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    dgraupel_dt_micro: Quantity = dataclasses.field(
        metadata={
            "name": "dgraupel_dt_micro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    dsnow_dt_micro: Quantity = dataclasses.field(
        metadata={
            "name": "dsnow_dt_micro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    du_dt_micro: Quantity = dataclasses.field(
        metadata={
            "name": "du_dt_micro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "m s-2",
            "dtype": Float,
        }
    )
    dv_dt_micro: Quantity = dataclasses.field(
        metadata={
            "name": "dv_dt_micro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "m s-2",
            "dtype": Float,
        }
    )
    dt_dt_micro: Quantity = dataclasses.field(
        metadata={
            "name": "dt_dt_micro",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "K s-1",
            "dtype": Float,
        }
    )
    dt_dt_friction_pressure_weighted: Quantity | None = dataclasses.field(
        metadata={
            "name": "dt_dt_friction_pressure_weighted",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "Pa K s-1",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class MassFraction(State):
    """Suspended precipitation-species mass fractions exported for coupling."""

    suspended_graupel: Quantity | None = dataclasses.field(
        metadata={
            "name": "suspended_graupel",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1",
            "dtype": Float,
        }
    )
    suspended_rain: Quantity | None = dataclasses.field(
        metadata={
            "name": "suspended_rain",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1",
            "dtype": Float,
        }
    )
    suspended_snow: Quantity | None = dataclasses.field(
        metadata={
            "name": "suspended_snow",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class PrecipitationAtSurface(State):
    """Surface precipitation rates."""

    water: Quantity = dataclasses.field(
        metadata={
            "name": "water",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )

    rain: Quantity = dataclasses.field(
        metadata={
            "name": "rain",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    snow: Quantity = dataclasses.field(
        metadata={
            "name": "snow",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    ice: Quantity = dataclasses.field(
        metadata={
            "name": "ice",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    graupel: Quantity = dataclasses.field(
        metadata={
            "name": "graupel",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    shallow_convective_precipitation: Quantity = dataclasses.field(
        metadata={
            "name": "shallow_convective_precipitation",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    deep_convective_precipitation: Quantity = dataclasses.field(
        metadata={
            "name": "deep_convective_precipitation",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    anvil_precipitation: Quantity = dataclasses.field(
        metadata={
            "name": "anvil_precipitation",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    shallow_convective_snow: Quantity = dataclasses.field(
        metadata={
            "name": "shallow_convective_snow",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    deep_convective_snow: Quantity = dataclasses.field(
        metadata={
            "name": "deep_convective_snow",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    anvil_snow: Quantity = dataclasses.field(
        metadata={
            "name": "anvil_snow",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class NonAnvilLargeScale(State):
    """Non-anvil large-scale precipitation and fluxes."""

    precip: Quantity = dataclasses.field(
        metadata={
            "name": "precip",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    snow: Quantity = dataclasses.field(
        metadata={
            "name": "snow",
            "dims": [I_DIM, J_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    evaporation: Quantity = dataclasses.field(
        metadata={
            "name": "evaporation",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    sublimation: Quantity = dataclasses.field(
        metadata={
            "name": "sublimation",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    ice_precip_flux: Quantity = dataclasses.field(
        metadata={
            "name": "ice_precip_flux",
            "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    liquid_precip_flux: Quantity = dataclasses.field(
        metadata={
            "name": "liquid_precip_flux",
            "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    graupel_precip_flux: Quantity = dataclasses.field(
        metadata={
            "name": "graupel_precip_flux",
            "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    rain_precip_flux: Quantity = dataclasses.field(
        metadata={
            "name": "rain_precip_flux",
            "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )
    snow_precip_flux: Quantity = dataclasses.field(
        metadata={
            "name": "snow_precip_flux",
            "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
            "units": "kg m-2 s-1",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class MicrophysicsState(State):
    """Fields shared by microphysics schemes and their scheme-specific states."""

    surface: MicrophysicsSurface
    vertical_motion: VerticalMotion
    liquid_water_static_energy: LiquidWaterStaticEnergy
    total_water: TotalWater
    cloud: CloudDiagnostics
    radar: Radar
    radiation_field: RadiationField
    cloud_particle_effective_radius: CloudParticleEffectiveRadius
    anvil: Anvil
    tendencies: Tendencies
    mass_fraction: MassFraction
    precipitation_at_surface: PrecipitationAtSurface
    non_anvil_large_scale: NonAnvilLargeScale
    gfdl1m_state: GFDL1MState
