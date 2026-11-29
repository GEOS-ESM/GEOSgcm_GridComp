import dataclasses
from typing import get_args

import numpy as np

from f90nml import Namelist
from ndsl import StencilFactory
from ndsl.stencils.testing.grid import Grid
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.utils import safe_assign_array
from ndsl.dsl.typing import Int

from pyMoist import GFDL1M, GFDL1MConfig, GFDL1MState
from pyMoist.microphysics.gfdl_1m.locals import GFDL1MLocals


class TranslateGFDL1M_Macrophysics(TranslateFortranData2Py):
    """Test the GFDL1M macrophysics parameterization against serialized savepoints.

    The macrophysics savepoint supplies the prognostic atmospheric state and
    thermodynamic fields at the phase boundary. The test reconstructs those
    fields, initializes the macrophysics tendency and diagnostic outputs, and
    compares the isolated macrophysics result with the Fortran reference.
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
                "NACTL",
                "NACTI",
                "AREA",
                "PLmb",
                "PLEmb",
                "ZL0",
                "MASS",
                "QSLIQ",
                "QSICE",
                "EIS",
                "SRF_TYPE",
                "CNV_FRC",
                "KPBLSC",
                "PDF_A",
                "WSL",
                "WQT",
                "SL2",
                "QT2",
                "SLQT",
                "W3",
                "W2",
                "QT3",
                "SL3",
                "WTHV2",
                "WQL",
                "SHLW_PRC3",
                "SHLW_SNO3",
            )
        }
        self.out_vars = {
            **self.in_vars["data_vars"],
            **{
                name: {}
                for name in (
                    "EVAPC",
                    "SUBLC",
                    "PDFITERS",
                    "RHX",
                    "RHCRIT",
                    "DQVDT_macro",
                    "DQIDT_macro",
                    "DQLDT_macro",
                    "DQADT_macro",
                    "DQRDT_macro",
                    "DQSDT_macro",
                    "DQGDT_macro",
                    "DUDT_macro",
                    "DVDT_macro",
                    "DTDT_macro",
                )
            },
        }

    def extra_data_load(self, data_loader: DataLoader):
        # Load the savepoint-matched MP3 resources and vertical resolution.
        self.constants = data_loader.load("GFDL1M-Config")
        if "TURNRHCRIT" in self.constants:
            self.constants["TURNRHCRIT_SFC"] = self.constants.pop("TURNRHCRIT")
            self.constants["TURNRHCRIT_TOP"] = 3250.0
        self.constants.setdefault("MIN_RH_CRIT", 0.725)
        self.cwd = str(data_loader._data_path)
        import xarray as xr

        with xr.open_dataset(data_loader._data_path / "GFDL1M_Macrophysics-In.nc") as dataset:
            nlevels = dataset["T"].shape[-1]
        if nlevels != self.grid.npz:
            self.grid = Grid._make(self.grid.npx, self.grid.npy, nlevels, self.grid.layout, self.grid.rank, self.stencil_factory.backend)
            self.stencil_factory = StencilFactory(config=self.stencil_factory.config, grid_indexing=self.grid.grid_indexing)
            self.quantity_factory = self.grid.quantity_factory
            self.maxshape = self.grid.domain_shape_full(add=(1, 1, 1))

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
        # NaNs mark State fields not supplied by this phase's savepoint. Locals
        # are allocated separately because the test loads their saved values.
        state = GFDL1MState.full(self.quantity_factory, np.nan)
        locals = GFDL1MLocals.empty(self.quantity_factory)

        # Map saved phase-boundary values to model State and local-workspace
        # quantities; this is the input/output contract for macrophysics.
        fields = {
            # Prognostic hydrometeors, cloud fractions, and winds.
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
            "T": state.t,
            "U": state.u,
            "V": state.v,
            "NACTL": state.concentration.liquid,
            "NACTI": state.concentration.ice,
            # Derived geometry, mass, and saturation values supplied at boundary.
            "AREA": state.area,
            "PLmb": locals.p_mb,
            "PLEmb": locals.p_interface_mb,
            "ZL0": locals.layer_height_above_surface,
            "MASS": locals.mass,
            "QSLIQ": locals.saturation_specific_humidity_liquid,
            "QSICE": locals.saturation_specific_humidity_ice,
            "EIS": state.estimated_inversion_strength,
            "SRF_TYPE": state.surface_type,
            "CNV_FRC": state.convection_fraction,
            "KPBLSC": state.boundary_layer_level_for_uw_shallow_conv,
            "PDF_A": state.pdf_first_plume_fractional_area,
            "WSL": state.liquid_water_static_energy.flux,
            "WQT": state.total_water.flux,
            "SL2": state.liquid_water_static_energy.variance,
            "QT2": state.total_water.variance,
            "SLQT": state.covariance_liquid_water_static_energy_and_total_water_specific_humidity,
            "W3": state.vertical_motion.third_moment,
            "W2": state.vertical_motion.variance,
            "QT3": state.total_water.third_moment,
            "SL3": state.liquid_water_static_energy.third_moment,
            "WTHV2": state.buoyancy_flux,
            "WQL": state.liquid_water_flux,
            "SHLW_PRC3": state.shallow_convection_rain,
            "SHLW_SNO3": state.shallow_convection_snow,
            # Macro-phase outputs and diagnostics compared with the savepoint.
            "EVAPC": state.cloud_liquid_evaporation,
            "SUBLC": state.cloud_ice_sublimation,
            "PDFITERS": state.hydrostatic_pdf_iterations,
            "RHX": state.relative_humidity_after_pdf,
            "RHCRIT": state.critical_relative_humidity_for_pdf,
            "DQVDT_macro": state.tendencies.dvapor_dt_macro,
            "DQIDT_macro": state.tendencies.dice_dt_macro,
            "DQLDT_macro": state.tendencies.dliquid_dt_macro,
            "DQADT_macro": state.tendencies.dcloud_fraction_dt_macro,
            "DQRDT_macro": state.tendencies.drain_dt_macro,
            "DQSDT_macro": state.tendencies.dsnow_dt_macro,
            "DQGDT_macro": state.tendencies.dgraupel_dt_macro,
            "DUDT_macro": state.tendencies.du_dt_macro,
            "DVDT_macro": state.tendencies.dv_dt_macro,
            "DTDT_macro": state.tendencies.dt_dt_macro,
        }

        # Optional State fields omitted from this phase map were unallocated
        # Fortran pointers. Keep mapped fields, including output-only ones.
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

        # Construct only after setting optional-field presence: runtime init
        # checks whether some diagnostic pointers are associated.
        code = GFDL1M(
            stencil_factory=self.stencil_factory,
            quantity_factory=self.quantity_factory,
            config=config,
            state=state,
        )
        code._locals = locals
        code._setup._gfdl_1m_locals = locals
        code._macrophysics._gfdl_1m_locals = locals
        code._microphysics._locals = locals
        code._diagnostics._locals = locals

        # Load the saved boundary values; KPBLSC is converted from Fortran's
        # one-based indexing before it is stored in State.
        for name in self.in_vars["data_vars"]:
            values = inputs[name] - 1 if name == "KPBLSC" else inputs[name]
            safe_assign_array(fields[name].field[:], values)

        # Initialize output-only diagnostics that the phase may not write at
        # every grid point; this preserves their historical zero baseline.
        for name in self.out_vars:
            if name not in self.in_vars["data_vars"]:
                fields[name].field[:] = 0.0

        # The Fortran savepoint precedes tendency snapshots and shallow-precip
        # additions. Recreate those preparation steps, but preserve serialized
        # derived locals such as pressure, height, saturation, and mass.
        snapshots = {
            "DUDT_macro": state.u.field[:],
            "DVDT_macro": state.v.field[:],
            "DTDT_macro": state.t.field[:],
            "DQVDT_macro": state.mixing_ratio.vapor.field[:],
            "DQLDT_macro": state.mixing_ratio.convective_liquid.field[:] + state.mixing_ratio.large_scale_liquid.field[:],
            "DQIDT_macro": state.mixing_ratio.convective_ice.field[:] + state.mixing_ratio.large_scale_ice.field[:],
            "DQADT_macro": state.cloud_fraction.convective.field[:] + state.cloud_fraction.large_scale.field[:],
            "DQRDT_macro": state.mixing_ratio.rain.field[:],
            "DQSDT_macro": state.mixing_ratio.snow.field[:],
            "DQGDT_macro": state.mixing_ratio.graupel.field[:],
        }
        for name, values in snapshots.items():
            safe_assign_array(fields[name].field[:], values)
        state.mixing_ratio.rain.field[:] += state.shallow_convection_rain.field[:] * config.DT
        state.mixing_ratio.snow.field[:] += state.shallow_convection_snow.field[:] * config.DT

        # Run only macrophysics. The full driver would repeat setup and other
        # stages, overwriting the exact phase-boundary values loaded above.
        code._macrophysics()

        # Return the requested phase fields and convert KPBLSC back to the
        # one-based convention expected by the Fortran savepoint.
        outputs = {name: fields[name].field[:] for name in self.out_vars}
        outputs["KPBLSC"] = state.boundary_layer_level_for_uw_shallow_conv.field[:] + 1
        return outputs
