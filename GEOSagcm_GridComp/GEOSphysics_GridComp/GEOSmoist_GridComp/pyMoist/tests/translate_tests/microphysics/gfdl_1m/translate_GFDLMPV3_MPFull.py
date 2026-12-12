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
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.locals import GFDLMPV3Locals
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.mp_full.mp_full_locals import MPFullLocals


class TranslateGFDLMPV3_MPFull(TranslateFortranData2Py):
    """Test the complete GFDLMPV3 microphysics loop against serialized savepoints.

    The test reconstructs a column batch and executes all configured
    GFDLMPV3 microphysical substeps, including cloud, precipitation, and
    sedimentation processes. It compares the resulting hydrometeor and
    thermodynamic states with the Fortran reference.
    """

    def __init__(self, grid: Grid, namelist: Namelist, stencil_factory: StencilFactory):
        super().__init__(grid, stencil_factory)
        self.quantity_factory = grid.quantity_factory
        self.in_vars["data_vars"] = {
            f"{name}_data_buffered": {}
            for name in (
                "T",
                "QA",
                "QV",
                "QL",
                "QR",
                "QI",
                "QS",
                "QG",
                "DP",
                "DZ",
                "U",
                "V",
                "W",
                "DEN",
                "DENFAC",
                "CCN",
                "CIN",
                "H_VAR",
                "DTE",
                "WATER",
                "RAIN",
                "ICE",
                "SNOW",
                "GRAUPEL",
                "REVAP",
                "RSUBL",
                "PREFLUXW",
                "PREFLUXR",
                "PREFLUXI",
                "PREFLUXS",
                "PREFLUXG",
                "MPPCW",
                "MPPEW",
                "MPPE1",
                "MPPER",
                "MPPDI",
                "MPPD1",
                "MPPDS",
                "MPPDG",
                "MPPSI",
                "MPPS1",
                "MPPSS",
                "MPPSG",
                "MPPFW",
                "MPPFR",
                "MPPMI",
                "MPPMS",
                "MPPMG",
                "MPPM1",
                "MPPM2",
                "MPPM3",
                "MPPAR",
                "MPPAS",
                "MPPAG",
                "MPPRS",
                "MPPRG",
                "MPPXR",
                "MPPXS",
                "MPPXG",
                "CPAUT",
                "FAC_RC",
                "SRF_TYPE",
                "CNV_FRACTION",
                "ONEMSIG",
            )
        }
        self.out_vars = self.in_vars["data_vars"]

    def extra_data_load(self, data_loader: DataLoader):
        # Load the MPV3 config and compute the lid offset for cropped buffers.
        self.constants = data_loader.load("GFDL1M-Config")
        self.cwd = str(data_loader._data_path)
        lid = self.constants["GFDL_MP_KLID"]
        self.level_start = int(lid - Int(1)) if lid > 0 else 0

    def compute(self, inputs):
        # Convert the Fortran lid for Python configuration and keep its offset
        # separately for reading cropped vertical buffers.
        constants = self.constants.copy()
        lid = constants["GFDL_MP_KLID"]
        constants["GFDL_MP_KLID"] = lid - Int(1) if lid > 0 else Int(0)
        config = GFDL1MConfig(CWD=self.cwd, **constants)
        if not config.GFDL_MP3:
            raise NotImplementedError("The Python GFDL1M microphysics translator requires GFDL_MP3.")

        state = PhysicsState.full(self.quantity_factory, np.nan)
        # Allocate model State and accessible MPV3 locals so the test can load
        # phase-boundary fields instead of using runtime-only LocalState buffers.
        gfdl_mp_v3_locals = GFDLMPV3Locals.make_as_state(self.quantity_factory)
        mp_full_locals = MPFullLocals.make_as_state(self.quantity_factory)

        # Map saved MPFull variables to their MPV3-local or model-State storage.
        fields = {
            # MPV3 thermodynamic and hydrometeor state held in loop locals.
            "T": gfdl_mp_v3_locals.t,
            "QA": gfdl_mp_v3_locals.cloud_fraction,
            "QV": gfdl_mp_v3_locals.mixing_ratio.vapor,
            "QL": gfdl_mp_v3_locals.mixing_ratio.liquid,
            "QR": gfdl_mp_v3_locals.mixing_ratio.rain,
            "QI": gfdl_mp_v3_locals.mixing_ratio.ice,
            "QS": gfdl_mp_v3_locals.mixing_ratio.snow,
            "QG": gfdl_mp_v3_locals.mixing_ratio.graupel,
            "DP": gfdl_mp_v3_locals.dry_dp,
            "DZ": gfdl_mp_v3_locals.dz,
            "U": gfdl_mp_v3_locals.u,
            "V": gfdl_mp_v3_locals.v,
            "W": gfdl_mp_v3_locals.w,
            "DEN": gfdl_mp_v3_locals.density,
            "DENFAC": gfdl_mp_v3_locals.density_factor,
            "CCN": gfdl_mp_v3_locals.ccn,
            "CIN": gfdl_mp_v3_locals.cin,
            "H_VAR": gfdl_mp_v3_locals.h_var,
            "DTE": gfdl_mp_v3_locals.total_energy.delta,
            # Precipitation state and fluxes stored on GFDL1M State.
            "WATER": state.microphysics_state.precipitation_at_surface.water,
            "RAIN": state.microphysics_state.precipitation_at_surface.rain,
            "ICE": state.microphysics_state.precipitation_at_surface.ice,
            "SNOW": state.microphysics_state.precipitation_at_surface.snow,
            "GRAUPEL": state.microphysics_state.precipitation_at_surface.graupel,
            "REVAP": state.microphysics_state.non_anvil_large_scale.evaporation,
            "RSUBL": state.microphysics_state.non_anvil_large_scale.sublimation,
            "PREFLUXW": state.microphysics_state.non_anvil_large_scale.liquid_precip_flux,
            "PREFLUXR": state.microphysics_state.non_anvil_large_scale.rain_precip_flux,
            "PREFLUXI": state.microphysics_state.non_anvil_large_scale.ice_precip_flux,
            "PREFLUXS": state.microphysics_state.non_anvil_large_scale.snow_precip_flux,
            "PREFLUXG": state.microphysics_state.non_anvil_large_scale.graupel_precip_flux,
            # Process-control quantities and subgrid parameters.
            "CPAUT": gfdl_mp_v3_locals.cpaut,
            "FAC_RC": gfdl_mp_v3_locals.factor_rc,
            "SRF_TYPE": gfdl_mp_v3_locals.surface_type,
            "CNV_FRACTION": gfdl_mp_v3_locals.convection_fraction,
            "ONEMSIG": gfdl_mp_v3_locals.one_minus_sigma,
        }
        for name in self.in_vars["data_vars"]:
            short_name = name.removesuffix("_data_buffered")
            if short_name.startswith("MPP"):
                fields[short_name] = getattr(gfdl_mp_v3_locals, short_name.lower())
        fields = {f"{name}_data_buffered": field for name, field in fields.items()}

        # Optional State fields omitted from the MPFull map correspond to
        # Fortran pointers unallocated for this phase.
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
        driver = code._microphysics._gfdl_microphysics_v3._driver
        driver._mp_full._mp_full_locals = mp_full_locals

        # Validate serialized shapes before loading: horizontal columns are
        # flattened in Fortran order and vertical arrays may be full or cropped.
        for name in self.in_vars["data_vars"]:
            field_shape = fields[name].field.shape
            shape = inputs[name].shape
            if (
                len(field_shape) not in (2, 3)
                or len(shape) != len(field_shape) - 1
                or shape[0] != field_shape[0] * field_shape[1]
                or (len(shape) == 2 and not 0 < shape[1] <= field_shape[2])
            ):
                raise ValueError(f"{name}: buffer shape {shape} is incompatible with field shape {field_shape}")

        # Load the phase-boundary values. Unserialized regions use the legacy
        # zero baseline; interface precipitation fluxes have an extra lid offset.
        for name in self.in_vars["data_vars"]:
            destination = fields[name].field[:]
            source = inputs[name]
            ni, nj = destination.shape[:2]
            destination[:] = 0
            if destination.ndim == 2:
                # Restore a two-dimensional horizontal quantity.
                safe_assign_array(destination, source.reshape((ni, nj), order="F"))
            else:
                # Unpack 3D quantities and offset interface precipitation fluxes.
                nlevels = source.shape[-1]
                start = self.level_start + int(name.startswith("PREFLUX"))
                safe_assign_array(
                    destination[:, :, start : start + nlevels],
                    source.reshape((ni, nj, nlevels), order="F"),
                )

        # Run MPFull directly: the savepoint already contains driver-prepared
        # values, so repeating setup would change the comparison boundary.
        driver._mp_full(
            non_anvil_large_scale_evaporation=state.microphysics_state.non_anvil_large_scale.evaporation,
            non_anvil_large_scale_graupel_precip_flux=state.microphysics_state.non_anvil_large_scale.graupel_precip_flux,
            non_anvil_large_scale_ice_precip_flux=state.microphysics_state.non_anvil_large_scale.ice_precip_flux,
            non_anvil_large_scale_liquid_precip_flux=state.microphysics_state.non_anvil_large_scale.liquid_precip_flux,
            non_anvil_large_scale_rain_precip_flux=state.microphysics_state.non_anvil_large_scale.rain_precip_flux,
            non_anvil_large_scale_snow_precip_flux=state.microphysics_state.non_anvil_large_scale.snow_precip_flux,
            non_anvil_large_scale_sublimation=state.microphysics_state.non_anvil_large_scale.sublimation,
            precipitation_at_surface_graupel=state.microphysics_state.precipitation_at_surface.graupel,
            precipitation_at_surface_ice=state.microphysics_state.precipitation_at_surface.ice,
            precipitation_at_surface_rain=state.microphysics_state.precipitation_at_surface.rain,
            precipitation_at_surface_snow=state.microphysics_state.precipitation_at_surface.snow,
            precipitation_at_surface_water=state.microphysics_state.precipitation_at_surface.water,
            gfdl_mp_v3_ccn=gfdl_mp_v3_locals.ccn,
            gfdl_mp_v3_cin=gfdl_mp_v3_locals.cin,
            gfdl_mp_v3_cloud_fraction=gfdl_mp_v3_locals.cloud_fraction,
            gfdl_mp_v3_convection_fraction=gfdl_mp_v3_locals.convection_fraction,
            gfdl_mp_v3_cpaut=gfdl_mp_v3_locals.cpaut,
            gfdl_mp_v3_density=gfdl_mp_v3_locals.density,
            gfdl_mp_v3_density_factor=gfdl_mp_v3_locals.density_factor,
            gfdl_mp_v3_dry_dp=gfdl_mp_v3_locals.dry_dp,
            gfdl_mp_v3_dz=gfdl_mp_v3_locals.dz,
            gfdl_mp_v3_factor_rc=gfdl_mp_v3_locals.factor_rc,
            gfdl_mp_v3_h_var=gfdl_mp_v3_locals.h_var,
            gfdl_mp_v3_mixing_ratio_graupel=gfdl_mp_v3_locals.mixing_ratio.graupel,
            gfdl_mp_v3_mixing_ratio_ice=gfdl_mp_v3_locals.mixing_ratio.ice,
            gfdl_mp_v3_mixing_ratio_liquid=gfdl_mp_v3_locals.mixing_ratio.liquid,
            gfdl_mp_v3_mixing_ratio_rain=gfdl_mp_v3_locals.mixing_ratio.rain,
            gfdl_mp_v3_mixing_ratio_snow=gfdl_mp_v3_locals.mixing_ratio.snow,
            gfdl_mp_v3_mixing_ratio_vapor=gfdl_mp_v3_locals.mixing_ratio.vapor,
            gfdl_mp_v3_mppag=gfdl_mp_v3_locals.mppag,
            gfdl_mp_v3_mppar=gfdl_mp_v3_locals.mppar,
            gfdl_mp_v3_mppas=gfdl_mp_v3_locals.mppas,
            gfdl_mp_v3_mppd1=gfdl_mp_v3_locals.mppd1,
            gfdl_mp_v3_mppdg=gfdl_mp_v3_locals.mppdg,
            gfdl_mp_v3_mppdi=gfdl_mp_v3_locals.mppdi,
            gfdl_mp_v3_mppds=gfdl_mp_v3_locals.mppds,
            gfdl_mp_v3_mppe1=gfdl_mp_v3_locals.mppe1,
            gfdl_mp_v3_mpper=gfdl_mp_v3_locals.mpper,
            gfdl_mp_v3_mppfr=gfdl_mp_v3_locals.mppfr,
            gfdl_mp_v3_mppfw=gfdl_mp_v3_locals.mppfw,
            gfdl_mp_v3_mppmg=gfdl_mp_v3_locals.mppmg,
            gfdl_mp_v3_mppmi=gfdl_mp_v3_locals.mppmi,
            gfdl_mp_v3_mppms=gfdl_mp_v3_locals.mppms,
            gfdl_mp_v3_mpprg=gfdl_mp_v3_locals.mpprg,
            gfdl_mp_v3_mpprs=gfdl_mp_v3_locals.mpprs,
            gfdl_mp_v3_mpps1=gfdl_mp_v3_locals.mpps1,
            gfdl_mp_v3_mppsg=gfdl_mp_v3_locals.mppsg,
            gfdl_mp_v3_mppsi=gfdl_mp_v3_locals.mppsi,
            gfdl_mp_v3_mppss=gfdl_mp_v3_locals.mppss,
            gfdl_mp_v3_mppxg=gfdl_mp_v3_locals.mppxg,
            gfdl_mp_v3_mppxr=gfdl_mp_v3_locals.mppxr,
            gfdl_mp_v3_mppxs=gfdl_mp_v3_locals.mppxs,
            gfdl_mp_v3_one_minus_sigma=gfdl_mp_v3_locals.one_minus_sigma,
            gfdl_mp_v3_surface_type=gfdl_mp_v3_locals.surface_type,
            gfdl_mp_v3_t=gfdl_mp_v3_locals.t,
            gfdl_mp_v3_total_energy_delta=gfdl_mp_v3_locals.total_energy.delta,
            gfdl_mp_v3_u=gfdl_mp_v3_locals.u,
            gfdl_mp_v3_v=gfdl_mp_v3_locals.v,
            gfdl_mp_v3_w=gfdl_mp_v3_locals.w,
        )

        # Restore the saved vertical range and flattened Fortran column layout.
        outputs = {name: np.empty_like(inputs[name]) for name in self.out_vars}
        for name, output in outputs.items():
            field = fields[name].field[:]
            start = self.level_start + int(name.startswith("PREFLUX"))
            saved_levels = field if field.ndim == 2 else field[:, :, start : start + output.shape[-1]]
            safe_assign_array(output, saved_levels.reshape(output.shape, order="F"))
        return outputs
