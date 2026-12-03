from ndsl.dsl.gt4py import PARALLEL, computation, interval
from ndsl.dsl.typing import FloatField, FloatFieldIJ

from pyMoist.constants import MAPL_UNDEF
from pyMoist.shared.cloud_processes import cloud_effective_radius_ice, cloud_effective_radius_liquid
from pyMoist.shared.constants import CFMIN, QCMIN, QPMIN


def radiation_coupling_scale_aware(
    t: FloatField,
    p_mb: FloatField,
    cloud_particle_effective_radius_liquid: FloatField,
    cloud_particle_effective_radius_ice: FloatField,
    concentration_liquid: FloatField,
    concentration_ice: FloatField,
    convection_fraction: FloatFieldIJ,
    radiation_cloud_fraction: FloatField,
    radiation_graupel: FloatField,
    radiation_ice: FloatField,
    radiation_liquid: FloatField,
    radiation_rain: FloatField,
    radiation_snow: FloatField,
    radiation_vapor: FloatField,
    anvil_cloud_fraction: FloatField,
    anvil_ice: FloatField,
    anvil_liquid: FloatField,
    large_scale_cloud_fraction: FloatField,
    large_scale_ice: FloatField,
    large_scale_liquid: FloatField,
    graupel: FloatField,
    rain: FloatField,
    snow: FloatField,
    vapor: FloatField,
):
    from __externals__ import FAC_RI, FAC_RL, ICE_RADII_PARAM, LIQ_RADII_PARAM, MAX_RI, MAX_RL, MIN_RI, MIN_RL

    with computation(PARALLEL), interval(...):
        # 1. Pass through water vapor
        radiation_vapor = vapor

        # 2. Combine inputs for Total Cloud Fraction and Cloud Condensates
        total_liquid = large_scale_liquid + anvil_liquid
        total_ice = large_scale_ice + anvil_ice
        # Use Maximum-Random Overlap for Radiation footprint
        radiation_cloud_fraction = large_scale_cloud_fraction + anvil_cloud_fraction - (large_scale_cloud_fraction * anvil_cloud_fraction)
        radiation_cloud_fraction = max(min(radiation_cloud_fraction, 1.0), 0.0)

        # 3. Process clouds if there is fraction OR resolved condensate
        if radiation_cloud_fraction >= CFMIN or (total_liquid + total_ice) >= QCMIN:
            # Secure a strict safe lower floor for branchless division protection
            div_cf = max(radiation_cloud_fraction, CFMIN)
            # Calculate in-cloud specific humidities and cap at 0.01 max
            if total_liquid >= QCMIN:
                radiation_liquid = min(total_liquid / div_cf, 0.01)
            else:
                radiation_liquid = 0.0

            if total_ice >= QCMIN:
                radiation_ice = min(total_ice / div_cf, 0.01)
            else:
                radiation_ice = 0.0

            if rain >= QPMIN:
                radiation_rain = min(rain / div_cf, 0.01)
            else:
                radiation_rain = 0.0

            if snow >= QPMIN:
                radiation_snow = min(snow / div_cf, 0.01)
            else:
                radiation_snow = 0.0

            if graupel >= QPMIN:
                radiation_graupel = min(graupel / div_cf, 0.01)
            else:
                radiation_graupel = 0.0
        else:
            # Clear sky
            radiation_cloud_fraction = 0.0
            radiation_liquid = 0.0
            radiation_ice = 0.0
            radiation_rain = 0.0
            radiation_snow = 0.0
            radiation_graupel = 0.0

        # 4. LIQUID RADII (BRAMS formulation with limits)
        # Pass total_liquid to maintain cloud_effective_radius_liquid assumptions
        if total_liquid > 0.0 and radiation_cloud_fraction > 0.0:
            cloud_particle_effective_radius_liquid = max(
                MIN_RL, min(cloud_effective_radius_liquid(p_mb, t, total_liquid, concentration_liquid, LIQ_RADII_PARAM, convection_fraction) * FAC_RL, MAX_RL)
            )
        else:
            cloud_particle_effective_radius_liquid = MAPL_UNDEF

        # 5. ICE RADII (BRAMS formulation with limits)
        # Pass total_ice to maintain cloud_effective_radius_ice assumptions
        if total_ice > 0.0 and radiation_cloud_fraction > 0.0:
            cloud_particle_effective_radius_ice = max(
                MIN_RI, min(cloud_effective_radius_ice(p_mb, t, total_ice, ICE_RADII_PARAM, concentration_ice, convection_fraction) * FAC_RI, MAX_RI)
            )
        else:
            cloud_particle_effective_radius_ice = MAPL_UNDEF
