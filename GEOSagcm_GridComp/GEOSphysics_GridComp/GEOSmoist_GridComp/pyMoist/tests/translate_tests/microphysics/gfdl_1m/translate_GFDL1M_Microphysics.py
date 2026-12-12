import dataclasses
from typing import get_args

import numpy as np
from f90nml import Namelist
from ndsl import StencilFactory
from ndsl.dsl.typing import Int
from ndsl.stencils.testing.grid import Grid
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.utils import safe_assign_array

from pyMoist import GFDL1M, GFDL1MConfig, PhysicsState
from pyMoist.microphysics.gfdl_1m.locals import GFDL1MLocals


class TranslateGFDL1M_Microphysics(TranslateFortranData2Py):
    """Test the GFDL1M microphysics parameterization against serialized savepoints.

    The test reconstructs the atmospheric and hydrometeor state at the
    microphysics phase boundary and compares the isolated microphysics
    tendencies and precipitation diagnostics with the Fortran reference.
    """

    def __init__(self, grid: Grid, namelist: Namelist, stencil_factory: StencilFactory):
        super().__init__(grid, stencil_factory)
        self.quantity_factory = grid.quantity_factory
        self.in_vars["data_vars"] = {
            name: {}
            for name in (
                "Q",
                "QRAIN",
                "QSNOW",
                "QGRAUPEL",
                "QLLS",
                "QLCN",
                "QILS",
                "QICN",
                "CLLS",
                "CLCN",
                "T",
                "U",
                "V",
                "W",
                "NACTL",
                "NACTI",
                "DZET",
                "DP",
                "PLmb",
                "ZLE0",
                "MASS",
                "RHCRIT",
                "PHIS",
                "CNV_FRC",
                "EIS",
                "AREA",
                "SRF_TYPE",
                "FRLAND",
                "PRCP_WATER",
            )
        }
        self.out_vars = {
            **self.in_vars["data_vars"],
            **{
                name: {}
                for name in (
                    "RAD_CF",
                    "RAD_QV",
                    "RAD_QL",
                    "RAD_QI",
                    "RAD_QR",
                    "RAD_QS",
                    "RAD_QG",
                    "CLDREFFL",
                    "CLDREFFI",
                    "PRCP_RAIN",
                    "PRCP_SNOW",
                    "PRCP_ICE",
                    "PRCP_GRAUPEL",
                    "LS_PRCP",
                    "LS_SNR",
                    "ICE",
                    "FRZR",
                    "REV_LS",
                    "RSU_LS",
                    "PFL_AN",
                    "PFL_LS",
                    "PFI_AN",
                    "PFI_LS",
                    "PFR_LS",
                    "PFS_LS",
                    "PFG_LS",
                    "VFALL_ICE",
                    "VFALL_SNOW",
                    "VFALL_GRAUPEL",
                    "VFALL_RAIN",
                    "DQVDT_micro",
                    "DQIDT_micro",
                    "DQLDT_micro",
                    "DQADT_micro",
                    "DQRDT_micro",
                    "DQSDT_micro",
                    "DQGDT_micro",
                    "DUDT_micro",
                    "DVDT_micro",
                    "DTDT_micro",
                )
            },
        }

    def extra_data_load(self, data_loader: DataLoader):
        # Load the MP3 resources and size the test grid from the savepoint data.
        self.constants = data_loader.load("GFDL1M-Config")
        self.cwd = str(data_loader._data_path)

    def compute(self, inputs):
        # Convert the saved Fortran lid index to Python indexing before building
        # the runtime configuration.
        constants = self.constants.copy()
        lid = constants["GFDL_MP_KLID"]
        constants["GFDL_MP_KLID"] = lid - Int(1) if lid > 0 else Int(0)
        config = GFDL1MConfig(
            CWD=self.cwd,
            **constants,
        )

        # NaNs mark fields not supplied at this phase boundary. Allocate locals
        # separately because their saved values are loaded into test-visible storage.
        state = PhysicsState.full(self.quantity_factory, np.nan)
        locals = GFDL1MLocals.make_as_state(self.quantity_factory)

        # Map each serialized field to its State or local-workspace quantity;
        # the mapping defines the microphysics phase input/output contract.
        fields = {
            # Prognostic hydrometeors, cloud fractions, winds, and numbers.
            "Q": state.mixing_ratio.vapor,
            "QRAIN": state.mixing_ratio.rain,
            "QSNOW": state.mixing_ratio.snow,
            "QGRAUPEL": state.mixing_ratio.graupel,
            "QLLS": state.mixing_ratio.large_scale_liquid,
            "QLCN": state.mixing_ratio.convective_liquid,
            "QILS": state.mixing_ratio.large_scale_ice,
            "QICN": state.mixing_ratio.convective_ice,
            "CLLS": state.cloud_fraction.large_scale,
            "CLCN": state.cloud_fraction.convective,
            "T": state.atmos.t,
            "U": state.atmos.u,
            "V": state.atmos.v,
            "W": state.atmos.w,
            "NACTL": state.concentration.liquid,
            "NACTI": state.concentration.ice,
            # Geometry, mass, and precomputed thermodynamic inputs.
            "DZET": locals.layer_thickness,
            "DP": locals.dp,
            "PLmb": locals.p_mb,
            "ZLE0": locals.edge_height_above_surface,
            "MASS": locals.mass,
            "RHCRIT": state.microphysics_state.cloud.critical_relative_humidity_for_pdf,
            "PHIS": state.surface.surface_geopotential_height,
            "CNV_FRC": state.grid_data.convection_fraction,
            "EIS": state.boundary_layer.estimated_inversion_strength,
            "AREA": state.grid_data.area,
            "SRF_TYPE": state.grid_data.surface_type,
            "FRLAND": state.surface.land_fraction,
            "PRCP_WATER": state.microphysics_state.precipitation_at_surface.water,
            # Radiation coupling, precipitation outputs, and micro tendencies.
            "RAD_CF": state.microphysics_state.radiation_field.cloud_fraction,
            "RAD_QV": state.microphysics_state.radiation_field.vapor,
            "RAD_QL": state.microphysics_state.radiation_field.liquid,
            "RAD_QI": state.microphysics_state.radiation_field.ice,
            "RAD_QR": state.microphysics_state.radiation_field.rain,
            "RAD_QS": state.microphysics_state.radiation_field.snow,
            "RAD_QG": state.microphysics_state.radiation_field.graupel,
            "CLDREFFL": state.microphysics_state.cloud_particle_effective_radius.liquid,
            "CLDREFFI": state.microphysics_state.cloud_particle_effective_radius.ice,
            "PRCP_RAIN": state.microphysics_state.precipitation_at_surface.rain,
            "PRCP_SNOW": state.microphysics_state.precipitation_at_surface.snow,
            "PRCP_ICE": state.microphysics_state.precipitation_at_surface.ice,
            "PRCP_GRAUPEL": state.microphysics_state.precipitation_at_surface.graupel,
            "LS_PRCP": state.microphysics_state.non_anvil_large_scale.precip,
            "LS_SNR": state.microphysics_state.non_anvil_large_scale.snow,
            "ICE": state.microphysics_state.surface.icefall,
            "FRZR": state.microphysics_state.surface.freezing_rainfall,
            "REV_LS": state.microphysics_state.non_anvil_large_scale.evaporation,
            "RSU_LS": state.microphysics_state.non_anvil_large_scale.sublimation,
            "PFL_AN": state.microphysics_state.anvil.liquid_precip_flux,
            "PFL_LS": state.microphysics_state.non_anvil_large_scale.liquid_precip_flux,
            "PFI_AN": state.microphysics_state.anvil.ice_precip_flux,
            "PFI_LS": state.microphysics_state.non_anvil_large_scale.ice_precip_flux,
            "PFR_LS": state.microphysics_state.non_anvil_large_scale.rain_precip_flux,
            "PFS_LS": state.microphysics_state.non_anvil_large_scale.snow_precip_flux,
            "PFG_LS": state.microphysics_state.non_anvil_large_scale.graupel_precip_flux,
            "VFALL_ICE": state.microphysics_state.gfdl1m_state.fall_speed.ice,
            "VFALL_SNOW": state.microphysics_state.gfdl1m_state.fall_speed.snow,
            "VFALL_GRAUPEL": state.microphysics_state.gfdl1m_state.fall_speed.graupel,
            "VFALL_RAIN": state.microphysics_state.gfdl1m_state.fall_speed.rain,
            "DQVDT_micro": state.microphysics_state.tendencies.dvapor_dt_micro,
            "DQIDT_micro": state.microphysics_state.tendencies.dice_dt_micro,
            "DQLDT_micro": state.microphysics_state.tendencies.dliquid_dt_micro,
            "DQADT_micro": state.microphysics_state.tendencies.dcloud_fraction_dt_micro,
            "DQRDT_micro": state.microphysics_state.tendencies.drain_dt_micro,
            "DQSDT_micro": state.microphysics_state.tendencies.dsnow_dt_micro,
            "DQGDT_micro": state.microphysics_state.tendencies.dgraupel_dt_micro,
            "DUDT_micro": state.microphysics_state.tendencies.du_dt_micro,
            "DVDT_micro": state.microphysics_state.tendencies.dv_dt_micro,
            "DTDT_micro": state.microphysics_state.tendencies.dt_dt_micro,
        }

        # Clear optional State fields absent from the phase map; these match
        # Fortran pointers that were not allocated for this test boundary.
        mapped_quantity_ids = {id(quantity) for quantity in fields.values()}
        state_groups_to_check = [state]
        while state_groups_to_check:
            current_state_group = state_groups_to_check.pop()
            for state_field in dataclasses.fields(current_state_group):
                quantity = getattr(current_state_group, state_field.name)
                if dataclasses.is_dataclass(quantity):
                    state_groups_to_check.append(quantity)
                elif quantity is not None and type(None) in get_args(state_field.type) and hasattr(quantity, "field") and id(quantity) not in mapped_quantity_ids:
                    setattr(current_state_group, state_field.name, None)

        code = GFDL1M(
            stencil_factory=self.stencil_factory,
            quantity_factory=self.quantity_factory,
            config=config,
        )
        # Load all saved phase-boundary fields into their mapped quantities.
        for name in self.in_vars["data_vars"]:
            safe_assign_array(fields[name].field[:], inputs[name])

        # Set output-only diagnostics to zero as their established baseline;
        # some are not written at every grid point by this phase.
        for name in self.out_vars:
            if name not in self.in_vars["data_vars"]:
                fields[name].field[:] = 0.0

        # Execute only microphysics. Calling code(state) would rerun setup and
        # macrophysics, replacing the serialized boundary state first.
        code._microphysics(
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
            gfdl_1m_dummy_field_no_read_no_write=locals._dummy_field_no_read_no_write,
            gfdl_1m_dcloud_fraction_dt=locals.dcloud_fraction_dt,
            gfdl_1m_dp=locals.dp,
            gfdl_1m_layer_thickness=locals.layer_thickness,
            gfdl_1m_layer_thickness_negative=locals.layer_thickness_negative,
            gfdl_1m_mass=locals.mass,
            gfdl_1m_p_mb=locals.p_mb,
            gfdl_1m_reflectivity=locals.reflectivity,
            gfdl_1m_temporary_3d=locals.temporary_3d,
        )
        return {name: fields[name].field[:] for name in self.out_vars}
