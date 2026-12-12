import copy
import dataclasses
from typing import get_args

import numpy as np
from f90nml import Namelist
from ndsl import StencilFactory
from ndsl.dsl.typing import Int
from ndsl.optional_imports import cupy
from ndsl.stencils.testing.grid import Grid
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.utils import safe_assign_array

from pyMoist import GFDL1M, GFDL1MConfig, PhysicsState


class TranslateGFDL1M(TranslateFortranData2Py):
    """Test the complete GFDL1M cloud-microphysics module against its saved state.

    The test reconstructs the initial atmospheric state and hydrometeor
    distributions, executes the full GFDL1M parameterization, and compares its
    prognostic tendencies and diagnostic fields with the Fortran reference.
    """

    def __init__(
        self,
        grid: Grid,
        namelist: Namelist,
        stencil_factory: StencilFactory,
    ):
        super().__init__(grid, stencil_factory)
        self.quantity_factory = grid.quantity_factory

        # Declare the full-module savepoint contract using Serialbox names.
        self.in_vars["data_vars"] = {
            "AN_PRCP": {},
            "AN_SNR": {},
            "AREA": {},
            "CLCN": {},
            "CLDREFFI": {},
            "CLDREFFL": {},
            "CLLS": {},
            "CNV_FRC": {},
            "CN_PRCP": {},
            "CN_SNR": {},
            "DBZ_1KM": {},
            "DBZ_M10C": {},
            "DBZ_MAX": {},
            "DBZ_TOP": {},
            "DQADT_macro": {},
            "DQADT_micro": {},
            "DQGDT_macro": {},
            "DQGDT_micro": {},
            "DQIDT_macro": {},
            "DQIDT_micro": {},
            "DQLDT_macro": {},
            "DQLDT_micro": {},
            "DQRDT_macro": {},
            "DQRDT_micro": {},
            "DQSDT_macro": {},
            "DQSDT_micro": {},
            "DQVDT_macro": {},
            "DQVDT_micro": {},
            "DTDTFRIC": {},
            "DTDT_macro": {},
            "DTDT_micro": {},
            "DUDT_macro": {},
            "DUDT_micro": {},
            "DVDT_macro": {},
            "DVDT_micro": {},
            "EIS": {},
            "EVAP": {},
            "EVAPC": {},
            "FRLAND": {},
            "FRZR": {},
            "ICE": {},
            "KH": {},
            "KPBLSC": {},
            "LS_PRCP": {},
            "LS_SNR": {},
            "LTS": {},
            "LWP": {},
            "NACTI": {},
            "NACTL": {},
            "OMEGA": {},
            "PDFITERS": {},
            "PDF_A": {},
            "PFG_LS": {},
            "PFI_AN": {},
            "PFI_LS": {},
            "PFL_AN": {},
            "PFL_LS": {},
            "PFR_LS": {},
            "PFS_LS": {},
            "PHIS": {},
            "PLE": {},
            "PRCP_GRAUPEL": {},
            "PRCP_ICE": {},
            "PRCP_RAIN": {},
            "PRCP_SNOW": {},
            "PRCP_WATER": {},
            "Q": {},
            "QGRAUPEL": {},
            "QGTOT": {},
            "QICN": {},
            "QILS": {},
            "QLCN": {},
            "QLLS": {},
            "QRAIN": {},
            "QRTOT": {},
            "QSNOW": {},
            "QSTOT": {},
            "QT2": {},
            "QT3": {},
            "RAD_CF": {},
            "RAD_QG": {},
            "RAD_QI": {},
            "RAD_QL": {},
            "RAD_QR": {},
            "RAD_QS": {},
            "RAD_QV": {},
            "REV_LS": {},
            "RHCRIT": {},
            "RHX": {},
            "RSU_LS": {},
            "SC_PRCP": {},
            "SC_SNR": {},
            "SH": {},
            "SHLW_PRC3": {},
            "SHLW_SNO3": {},
            "SL2": {},
            "SL3": {},
            "SLQT": {},
            "SRF_TYPE": {},
            "SUBLC": {},
            "T": {},
            "TS": {},
            "U": {},
            "V": {},
            "VFALL_GRAUPEL": {},
            "VFALL_ICE": {},
            "VFALL_RAIN": {},
            "VFALL_SNOW": {},
            "W": {},
            "W2": {},
            "W3": {},
            "WQL": {},
            "WQT": {},
            "WSL": {},
            "WTHV2": {},
            "ZLE": {},
        }

        self.out_vars = self.in_vars["data_vars"].copy()

    def extra_data_load(self, data_loader: DataLoader):
        # Load the phase configuration and normalize legacy resources.
        self.constants = data_loader.load("GFDL1M-Config")
        self.cwd = str(data_loader._data_path)

    def compute(self, inputs):
        # Translate the Fortran lid index once; runtime configuration uses
        # zero-based levels while the saved configuration uses one-based levels.
        constants = self.constants.copy()
        lid = constants["GFDL_MP_KLID"]
        constants["GFDL_MP_KLID"] = lid - Int(1) if lid > 0 else Int(0)
        config = GFDL1MConfig(CWD=self.cwd, **constants)

        # NaN marks state storage that the savepoint does not populate. After
        # loading, all-NaN optional quantities can be treated as unallocated.
        state = PhysicsState.full(self.quantity_factory, np.nan)

        # Connect serialized names to the matching quantities. This single map
        # drives input loading and documents how savepoint fields enter State.
        fields = {
            # Grid geometry, surface forcing, and column/PDF diagnostics.
            "AREA": state.grid_data.area,
            "ZLE": state.atmos.z_interface,
            "PLE": state.atmos.p_interface,
            "T": state.atmos.t,
            "U": state.atmos.u,
            "V": state.atmos.v,
            "FRLAND": state.surface.land_fraction,
            "KH": state.atmos.scalar_diffusivity_interface,
            "PDF_A": state.microphysics_state.cloud.pdf_first_plume_fractional_area,
            "SLQT": state.microphysics_state.cloud.covariance_liquid_water_static_energy_and_total_water_specific_humidity,
            "TS": state.microphysics_state.surface.surface_temperature,
            "SH": state.surface.sensible_heat_flux,
            "OMEGA": state.atmos.omega,
            "CNV_FRC": state.grid_data.convection_fraction,
            "SRF_TYPE": state.grid_data.surface_type,
            "EVAP": state.surface.evaporation,
            "PHIS": state.surface.surface_geopotential_height,
            "EVAPC": state.microphysics_state.cloud.cloud_liquid_evaporation,
            "SUBLC": state.microphysics_state.cloud.cloud_ice_sublimation,
            "ICE": state.microphysics_state.surface.icefall,
            "FRZR": state.microphysics_state.surface.freezing_rainfall,
            "RHX": state.microphysics_state.cloud.relative_humidity_after_pdf,
            "WTHV2": state.microphysics_state.cloud.buoyancy_flux,
            "WQL": state.microphysics_state.cloud.liquid_water_flux,
            "PDFITERS": state.microphysics_state.cloud.hydrostatic_pdf_iterations,
            "LTS": state.boundary_layer.lower_tropospheric_stability,
            "EIS": state.boundary_layer.estimated_inversion_strength,
            "SHLW_PRC3": state.convection_state.shallow_precipitation.rain,
            "SHLW_SNO3": state.convection_state.shallow_precipitation.snow,
            "RHCRIT": state.microphysics_state.cloud.critical_relative_humidity_for_pdf,
            "LWP": state.microphysics_state.cloud.liquid_water_path,
            "KPBLSC": state.boundary_layer.boundary_layer_level_for_uw_shallow_conv,
            # Vertical motion, hydrometeors, cloud fractions, and PDF moments.
            "W": state.atmos.w,
            "W2": state.microphysics_state.vertical_motion.variance,
            "W3": state.microphysics_state.vertical_motion.third_moment,
            "Q": state.mixing_ratio.vapor,
            "QRAIN": state.mixing_ratio.rain,
            "QSNOW": state.mixing_ratio.snow,
            "QGRAUPEL": state.mixing_ratio.graupel,
            "QLLS": state.mixing_ratio.large_scale_liquid,
            "QILS": state.mixing_ratio.large_scale_ice,
            "QLCN": state.mixing_ratio.convective_liquid,
            "QICN": state.mixing_ratio.convective_ice,
            "CLLS": state.cloud_fraction.large_scale,
            "CLCN": state.cloud_fraction.convective,
            "NACTL": state.concentration.liquid,
            "NACTI": state.concentration.ice,
            "WSL": state.microphysics_state.liquid_water_static_energy.flux,
            "SL2": state.microphysics_state.liquid_water_static_energy.variance,
            "SL3": state.microphysics_state.liquid_water_static_energy.third_moment,
            "WQT": state.microphysics_state.total_water.flux,
            "QT2": state.microphysics_state.total_water.variance,
            "QT3": state.microphysics_state.total_water.third_moment,
            # Radiation-coupled state and cloud optical properties.
            "RAD_CF": state.microphysics_state.radiation_field.cloud_fraction,
            "RAD_QV": state.microphysics_state.radiation_field.vapor,
            "RAD_QL": state.microphysics_state.radiation_field.liquid,
            "RAD_QI": state.microphysics_state.radiation_field.ice,
            "RAD_QR": state.microphysics_state.radiation_field.rain,
            "RAD_QS": state.microphysics_state.radiation_field.snow,
            "RAD_QG": state.microphysics_state.radiation_field.graupel,
            "CLDREFFL": state.microphysics_state.cloud_particle_effective_radius.liquid,
            "CLDREFFI": state.microphysics_state.cloud_particle_effective_radius.ice,
            # Surface precipitation totals and the large-scale/anvil flux split.
            "PRCP_WATER": state.microphysics_state.precipitation_at_surface.water,
            "PRCP_RAIN": state.microphysics_state.precipitation_at_surface.rain,
            "PRCP_SNOW": state.microphysics_state.precipitation_at_surface.snow,
            "PRCP_ICE": state.microphysics_state.precipitation_at_surface.ice,
            "PRCP_GRAUPEL": state.microphysics_state.precipitation_at_surface.graupel,
            "SC_PRCP": state.microphysics_state.precipitation_at_surface.shallow_convective_precipitation,
            "CN_PRCP": state.microphysics_state.precipitation_at_surface.deep_convective_precipitation,
            "AN_PRCP": state.microphysics_state.precipitation_at_surface.anvil_precipitation,
            "SC_SNR": state.microphysics_state.precipitation_at_surface.shallow_convective_snow,
            "CN_SNR": state.microphysics_state.precipitation_at_surface.deep_convective_snow,
            "AN_SNR": state.microphysics_state.precipitation_at_surface.anvil_snow,
            # Large-scale precipitation diagnostics and macro/micro tendencies.
            "LS_PRCP": state.microphysics_state.non_anvil_large_scale.precip,
            "LS_SNR": state.microphysics_state.non_anvil_large_scale.snow,
            "REV_LS": state.microphysics_state.non_anvil_large_scale.evaporation,
            "RSU_LS": state.microphysics_state.non_anvil_large_scale.sublimation,
            "PFI_LS": state.microphysics_state.non_anvil_large_scale.ice_precip_flux,
            "PFL_LS": state.microphysics_state.non_anvil_large_scale.liquid_precip_flux,
            "PFR_LS": state.microphysics_state.non_anvil_large_scale.rain_precip_flux,
            "PFS_LS": state.microphysics_state.non_anvil_large_scale.snow_precip_flux,
            "PFG_LS": state.microphysics_state.non_anvil_large_scale.graupel_precip_flux,
            "PFL_AN": state.microphysics_state.anvil.liquid_precip_flux,
            "PFI_AN": state.microphysics_state.anvil.ice_precip_flux,
            "DQADT_macro": state.microphysics_state.tendencies.dcloud_fraction_dt_macro,
            "DQVDT_macro": state.microphysics_state.tendencies.dvapor_dt_macro,
            "DQIDT_macro": state.microphysics_state.tendencies.dice_dt_macro,
            "DQLDT_macro": state.microphysics_state.tendencies.dliquid_dt_macro,
            "DQRDT_macro": state.microphysics_state.tendencies.drain_dt_macro,
            "DQGDT_macro": state.microphysics_state.tendencies.dgraupel_dt_macro,
            "DQSDT_macro": state.microphysics_state.tendencies.dsnow_dt_macro,
            "DUDT_macro": state.microphysics_state.tendencies.du_dt_macro,
            "DVDT_macro": state.microphysics_state.tendencies.dv_dt_macro,
            "DTDT_macro": state.microphysics_state.tendencies.dt_dt_macro,
            "DQADT_micro": state.microphysics_state.tendencies.dcloud_fraction_dt_micro,
            "DQVDT_micro": state.microphysics_state.tendencies.dvapor_dt_micro,
            "DQIDT_micro": state.microphysics_state.tendencies.dice_dt_micro,
            "DQLDT_micro": state.microphysics_state.tendencies.dliquid_dt_micro,
            "DQRDT_micro": state.microphysics_state.tendencies.drain_dt_micro,
            "DQGDT_micro": state.microphysics_state.tendencies.dgraupel_dt_micro,
            "DQSDT_micro": state.microphysics_state.tendencies.dsnow_dt_micro,
            "DUDT_micro": state.microphysics_state.tendencies.du_dt_micro,
            "DVDT_micro": state.microphysics_state.tendencies.dv_dt_micro,
            "DTDT_micro": state.microphysics_state.tendencies.dt_dt_micro,
            "DTDTFRIC": state.microphysics_state.tendencies.dt_dt_friction_pressure_weighted,
            # Suspended condensate, fall speeds, and generic radar diagnostics.
            "QGTOT": state.microphysics_state.mass_fraction.suspended_graupel,
            "QRTOT": state.microphysics_state.mass_fraction.suspended_rain,
            "QSTOT": state.microphysics_state.mass_fraction.suspended_snow,
            "VFALL_GRAUPEL": state.microphysics_state.gfdl1m_state.fall_speed.graupel,
            "VFALL_ICE": state.microphysics_state.gfdl1m_state.fall_speed.ice,
            "VFALL_RAIN": state.microphysics_state.gfdl1m_state.fall_speed.rain,
            "VFALL_SNOW": state.microphysics_state.gfdl1m_state.fall_speed.snow,
            "DBZ_1KM": state.microphysics_state.radar.reflectivity_1km_agl,
            "DBZ_M10C": state.microphysics_state.radar.reflectivity_minus_10_c,
            "DBZ_MAX": state.microphysics_state.radar.reflectivity_max,
            "DBZ_TOP": state.microphysics_state.radar.height_echo_top,
        }
        # Load each mapped savepoint field. KPBLSC is the only index-valued
        # field here, so convert it to Python indexing at this boundary.
        for name in self.in_vars["data_vars"]:
            values = inputs[name] - 1 if name == "KPBLSC" else inputs[name]
            safe_assign_array(fields[name].field[:], values)

        # Walk nested State dataclasses. An optional quantity that remains
        # entirely NaN had no savepoint input and corresponds to an unallocated
        # Fortran pointer; fields with any supplied values remain allocated.
        state_groups_to_check = [state]
        while state_groups_to_check:
            current_state_group = state_groups_to_check.pop()
            for state_field in dataclasses.fields(current_state_group):
                quantity = getattr(current_state_group, state_field.name)
                if dataclasses.is_dataclass(quantity):
                    state_groups_to_check.append(quantity)
                elif quantity is not None and type(None) in get_args(state_field.type) and hasattr(quantity, "field"):
                    field = quantity.field[:]
                    array_module = cupy if cupy is not None and isinstance(field, cupy.ndarray) else np
                    if array_module.isnan(field).all().item():
                        setattr(current_state_group, state_field.name, None)

        code = GFDL1M(
            stencil_factory=self.stencil_factory,
            quantity_factory=self.quantity_factory,
            config=config,
        )

        code(state)

        # Return detached arrays so later State mutation cannot affect the
        # translator's reference comparison.
        outputs = {
            "AREA": state.grid_data.area.field[:],
            "ZLE": state.atmos.z_interface.field[:],
            "PLE": state.atmos.p_interface.field[:],
            "T": state.atmos.t.field[:],
            "U": state.atmos.u.field[:],
            "V": state.atmos.v.field[:],
            "FRLAND": state.surface.land_fraction.field[:],
            "KH": state.atmos.scalar_diffusivity_interface.field[:],
            "PDF_A": state.microphysics_state.cloud.pdf_first_plume_fractional_area.field[:],
            "SLQT": state.microphysics_state.cloud.covariance_liquid_water_static_energy_and_total_water_specific_humidity.field[:],
            "TS": state.microphysics_state.surface.surface_temperature.field[:],
            "SH": state.surface.sensible_heat_flux.field[:],
            "OMEGA": state.atmos.omega.field[:],
            "CNV_FRC": state.grid_data.convection_fraction.field[:],
            "SRF_TYPE": state.grid_data.surface_type.field[:],
            "EVAP": state.surface.evaporation.field[:],
            "PHIS": state.surface.surface_geopotential_height.field[:],
            "EVAPC": state.microphysics_state.cloud.cloud_liquid_evaporation.field[:],
            "SUBLC": state.microphysics_state.cloud.cloud_ice_sublimation.field[:],
            "ICE": state.microphysics_state.surface.icefall.field[:],
            "FRZR": state.microphysics_state.surface.freezing_rainfall.field[:],
            "RHX": state.microphysics_state.cloud.relative_humidity_after_pdf.field[:],
            "WTHV2": state.microphysics_state.cloud.buoyancy_flux.field[:],
            "WQL": state.microphysics_state.cloud.liquid_water_flux.field[:],
            "PDFITERS": state.microphysics_state.cloud.hydrostatic_pdf_iterations.field[:],
            "LTS": state.boundary_layer.lower_tropospheric_stability.field[:],
            "EIS": state.boundary_layer.estimated_inversion_strength.field[:],
            "SHLW_PRC3": state.convection_state.shallow_precipitation.rain.field[:],
            "SHLW_SNO3": state.convection_state.shallow_precipitation.snow.field[:],
            "RHCRIT": state.microphysics_state.cloud.critical_relative_humidity_for_pdf.field[:],
            "LWP": state.microphysics_state.cloud.liquid_water_path.field[:],
            "KPBLSC": state.boundary_layer.boundary_layer_level_for_uw_shallow_conv.field[:] + 1,
            "W": state.atmos.w.field[:],
            "W2": state.microphysics_state.vertical_motion.variance.field[:],
            "W3": state.microphysics_state.vertical_motion.third_moment.field[:],
            "Q": state.mixing_ratio.vapor.field[:],
            "QRAIN": state.mixing_ratio.rain.field[:],
            "QSNOW": state.mixing_ratio.snow.field[:],
            "QGRAUPEL": state.mixing_ratio.graupel.field[:],
            "QLLS": state.mixing_ratio.large_scale_liquid.field[:],
            "QILS": state.mixing_ratio.large_scale_ice.field[:],
            "QLCN": state.mixing_ratio.convective_liquid.field[:],
            "QICN": state.mixing_ratio.convective_ice.field[:],
            "CLLS": state.cloud_fraction.large_scale.field[:],
            "CLCN": state.cloud_fraction.convective.field[:],
            "NACTL": state.concentration.liquid.field[:],
            "NACTI": state.concentration.ice.field[:],
            "WSL": state.microphysics_state.liquid_water_static_energy.flux.field[:],
            "SL2": state.microphysics_state.liquid_water_static_energy.variance.field[:],
            "SL3": state.microphysics_state.liquid_water_static_energy.third_moment.field[:],
            "WQT": state.microphysics_state.total_water.flux.field[:],
            "QT2": state.microphysics_state.total_water.variance.field[:],
            "QT3": state.microphysics_state.total_water.third_moment.field[:],
            "RAD_CF": state.microphysics_state.radiation_field.cloud_fraction.field[:],
            "RAD_QV": state.microphysics_state.radiation_field.vapor.field[:],
            "RAD_QL": state.microphysics_state.radiation_field.liquid.field[:],
            "RAD_QI": state.microphysics_state.radiation_field.ice.field[:],
            "RAD_QR": state.microphysics_state.radiation_field.rain.field[:],
            "RAD_QS": state.microphysics_state.radiation_field.snow.field[:],
            "RAD_QG": state.microphysics_state.radiation_field.graupel.field[:],
            "CLDREFFL": state.microphysics_state.cloud_particle_effective_radius.liquid.field[:],
            "CLDREFFI": state.microphysics_state.cloud_particle_effective_radius.ice.field[:],
            "PRCP_WATER": state.microphysics_state.precipitation_at_surface.water.field[:],
            "PRCP_RAIN": state.microphysics_state.precipitation_at_surface.rain.field[:],
            "PRCP_SNOW": state.microphysics_state.precipitation_at_surface.snow.field[:],
            "PRCP_ICE": state.microphysics_state.precipitation_at_surface.ice.field[:],
            "PRCP_GRAUPEL": state.microphysics_state.precipitation_at_surface.graupel.field[:],
            "SC_PRCP": state.microphysics_state.precipitation_at_surface.shallow_convective_precipitation.field[:],
            "CN_PRCP": state.microphysics_state.precipitation_at_surface.deep_convective_precipitation.field[:],
            "AN_PRCP": state.microphysics_state.precipitation_at_surface.anvil_precipitation.field[:],
            "SC_SNR": state.microphysics_state.precipitation_at_surface.shallow_convective_snow.field[:],
            "CN_SNR": state.microphysics_state.precipitation_at_surface.deep_convective_snow.field[:],
            "AN_SNR": state.microphysics_state.precipitation_at_surface.anvil_snow.field[:],
            "LS_PRCP": state.microphysics_state.non_anvil_large_scale.precip.field[:],
            "LS_SNR": state.microphysics_state.non_anvil_large_scale.snow.field[:],
            "REV_LS": state.microphysics_state.non_anvil_large_scale.evaporation.field[:],
            "RSU_LS": state.microphysics_state.non_anvil_large_scale.sublimation.field[:],
            "PFI_LS": state.microphysics_state.non_anvil_large_scale.ice_precip_flux.field[:],
            "PFL_LS": state.microphysics_state.non_anvil_large_scale.liquid_precip_flux.field[:],
            "PFR_LS": state.microphysics_state.non_anvil_large_scale.rain_precip_flux.field[:],
            "PFS_LS": state.microphysics_state.non_anvil_large_scale.snow_precip_flux.field[:],
            "PFG_LS": state.microphysics_state.non_anvil_large_scale.graupel_precip_flux.field[:],
            "PFL_AN": state.microphysics_state.anvil.liquid_precip_flux.field[:],
            "PFI_AN": state.microphysics_state.anvil.ice_precip_flux.field[:],
            "DQADT_macro": state.microphysics_state.tendencies.dcloud_fraction_dt_macro.field[:],
            "DQVDT_macro": state.microphysics_state.tendencies.dvapor_dt_macro.field[:],
            "DQIDT_macro": state.microphysics_state.tendencies.dice_dt_macro.field[:],
            "DQLDT_macro": state.microphysics_state.tendencies.dliquid_dt_macro.field[:],
            "DQRDT_macro": state.microphysics_state.tendencies.drain_dt_macro.field[:],
            "DQGDT_macro": state.microphysics_state.tendencies.dgraupel_dt_macro.field[:],
            "DQSDT_macro": state.microphysics_state.tendencies.dsnow_dt_macro.field[:],
            "DUDT_macro": state.microphysics_state.tendencies.du_dt_macro.field[:],
            "DVDT_macro": state.microphysics_state.tendencies.dv_dt_macro.field[:],
            "DTDT_macro": state.microphysics_state.tendencies.dt_dt_macro.field[:],
            "DQADT_micro": state.microphysics_state.tendencies.dcloud_fraction_dt_micro.field[:],
            "DQVDT_micro": state.microphysics_state.tendencies.dvapor_dt_micro.field[:],
            "DQIDT_micro": state.microphysics_state.tendencies.dice_dt_micro.field[:],
            "DQLDT_micro": state.microphysics_state.tendencies.dliquid_dt_micro.field[:],
            "DQRDT_micro": state.microphysics_state.tendencies.drain_dt_micro.field[:],
            "DQGDT_micro": state.microphysics_state.tendencies.dgraupel_dt_micro.field[:],
            "DQSDT_micro": state.microphysics_state.tendencies.dsnow_dt_micro.field[:],
            "DUDT_micro": state.microphysics_state.tendencies.du_dt_micro.field[:],
            "DVDT_micro": state.microphysics_state.tendencies.dv_dt_micro.field[:],
            "DTDT_micro": state.microphysics_state.tendencies.dt_dt_micro.field[:],
            "DTDTFRIC": state.microphysics_state.tendencies.dt_dt_friction_pressure_weighted.field[:],
            "QGTOT": state.microphysics_state.mass_fraction.suspended_graupel.field[:],
            "QRTOT": state.microphysics_state.mass_fraction.suspended_rain.field[:],
            "QSTOT": state.microphysics_state.mass_fraction.suspended_snow.field[:],
            "VFALL_GRAUPEL": state.microphysics_state.gfdl1m_state.fall_speed.graupel.field[:],
            "VFALL_ICE": state.microphysics_state.gfdl1m_state.fall_speed.ice.field[:],
            "VFALL_RAIN": state.microphysics_state.gfdl1m_state.fall_speed.rain.field[:],
            "VFALL_SNOW": state.microphysics_state.gfdl1m_state.fall_speed.snow.field[:],
            "DBZ_1KM": state.microphysics_state.radar.reflectivity_1km_agl.field[:],
            "DBZ_M10C": state.microphysics_state.radar.reflectivity_minus_10_c.field[:],
            "DBZ_MAX": state.microphysics_state.radar.reflectivity_max.field[:],
            "DBZ_TOP": state.microphysics_state.radar.height_echo_top.field[:],
        }

        validation_outputs = copy.deepcopy(outputs)

        return validation_outputs
