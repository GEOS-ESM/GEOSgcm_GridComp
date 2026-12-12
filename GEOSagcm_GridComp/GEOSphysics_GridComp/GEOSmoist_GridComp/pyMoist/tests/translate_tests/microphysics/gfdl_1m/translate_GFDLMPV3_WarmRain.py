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


class TranslateGFDLMPV3_WarmRain(TranslateFortranData2Py):
    """Test the GFDLMPV3 warm-rain parameterization against serialized fields.

    The test reconstructs the atmospheric state and liquid-cloud and rain
    quantities at the warm-rain phase boundary, executes the isolated warm-rain
    process, and compares its prognostic and diagnostic outputs with the
    Fortran reference.
    """

    def __init__(self, grid: Grid, namelist: Namelist, stencil_factory: StencilFactory):
        super().__init__(grid, stencil_factory)
        self.quantity_factory = grid.quantity_factory
        self.in_vars["data_vars"] = {
            f"{name}_data_buffered_in_n_loop": {}
            for name in (
                "DP",
                "DZ",
                "T",
                "QA",
                "QV",
                "QL",
                "QR",
                "QI",
                "QS",
                "QG",
                "DEN",
                "DENFAC",
                "VTW",
                "VTR",
                "CCN",
                "REVAP",
                "H_VAR",
                "MPPER",
                "MPPAR",
                "MPPXR",
                "CPAUT",
                "FAC_RC",
            )
        }
        self.out_vars = self.in_vars["data_vars"]

    def extra_data_load(self, data_loader: DataLoader):
        # Load the MPV3 config and compute the lid offset used by cropped buffers.
        self.constants = data_loader.load("GFDL1M-Config")
        self.cwd = str(data_loader._data_path)
        lid = self.constants["GFDL_MP_KLID"]
        self.level_start = int(lid - Int(1)) if lid > 0 else 0

    def compute(self, inputs):
        # Convert the saved Fortran lid for Python configuration, retaining its
        # offset for decoding any cropped vertical input buffers.
        constants = self.constants.copy()
        # shift GFDL_MP_KLID to be zero-based for Python
        lid = constants["GFDL_MP_KLID"]
        constants["GFDL_MP_KLID"] = lid - Int(1) if lid > 0 else Int(0)
        # Keep the full grid; WarmRain's stencils apply the configured lid.
        config = GFDL1MConfig(
            CWD=self.cwd,
            **constants,
        )
        if not config.GFDL_MP3:
            raise NotImplementedError("The Python GFDL1M microphysics translator requires GFDL_MP3.")
        state = PhysicsState.full(self.quantity_factory, np.nan)
        gfdl_mp_v3_locals = GFDLMPV3Locals.make_as_state(self.quantity_factory)
        mp_full_locals = MPFullLocals.make_as_state(self.quantity_factory)

        # Map saved warm-rain work fields to MPV3/MPFull locals; REVAP maps to
        # model State because this process updates and returns that quantity.
        fields = {
            # Thermodynamic state, water species, density, and fall speeds.
            "DP_data_buffered_in_n_loop": gfdl_mp_v3_locals.dry_dp,
            "DZ_data_buffered_in_n_loop": gfdl_mp_v3_locals.dz,
            "T_data_buffered_in_n_loop": gfdl_mp_v3_locals.t,
            "QA_data_buffered_in_n_loop": gfdl_mp_v3_locals.cloud_fraction,
            "QV_data_buffered_in_n_loop": gfdl_mp_v3_locals.mixing_ratio.vapor,
            "QL_data_buffered_in_n_loop": gfdl_mp_v3_locals.mixing_ratio.liquid,
            "QR_data_buffered_in_n_loop": gfdl_mp_v3_locals.mixing_ratio.rain,
            "QI_data_buffered_in_n_loop": gfdl_mp_v3_locals.mixing_ratio.ice,
            "QS_data_buffered_in_n_loop": gfdl_mp_v3_locals.mixing_ratio.snow,
            "QG_data_buffered_in_n_loop": gfdl_mp_v3_locals.mixing_ratio.graupel,
            "DEN_data_buffered_in_n_loop": gfdl_mp_v3_locals.density,
            "DENFAC_data_buffered_in_n_loop": gfdl_mp_v3_locals.density_factor,
            "VTW_data_buffered_in_n_loop": mp_full_locals.terminal_velocity.liquid,
            "VTR_data_buffered_in_n_loop": mp_full_locals.terminal_velocity.rain,
            "CCN_data_buffered_in_n_loop": gfdl_mp_v3_locals.ccn,
            "REVAP_data_buffered_in_n_loop": state.microphysics_state.non_anvil_large_scale.evaporation,
            # Warm-rain collection, evaporation, and process coefficients.
            "H_VAR_data_buffered_in_n_loop": gfdl_mp_v3_locals.h_var,
            "MPPER_data_buffered_in_n_loop": gfdl_mp_v3_locals.mpper,
            "MPPAR_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppar,
            "MPPXR_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppxr,
            "CPAUT_data_buffered_in_n_loop": gfdl_mp_v3_locals.cpaut,
            "FAC_RC_data_buffered_in_n_loop": gfdl_mp_v3_locals.factor_rc,
        }

        # Clear optional State fields not in this process map while preserving
        # the mapped evaporation quantity used as both input and output.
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
        # Determine the number of serialized iterations, allocate output
        # buffers, and validate supported horizontal/vertical buffer layouts.
        ntimes = inputs[next(iter(self.in_vars["data_vars"]))].shape[1]

        outputs = {name: np.empty_like(inputs[name]) for name in self.out_vars}

        # Accept either full columns or lid-to-bottom vertical slices.
        for name in self.in_vars["data_vars"]:
            field_shape = fields[name].field.shape
            ni, nj = field_shape[:2]
            shape = inputs[name].shape
            if (
                len(field_shape) not in (2, 3)
                or len(shape) != len(field_shape)
                or shape[:2] != (ni * nj, ntimes)
                or (len(shape) == 3 and shape[2] not in (field_shape[2], field_shape[2] - self.level_start))
            ):
                raise ValueError(f"{name}: buffer shape {shape} is incompatible with " f"field shape {field_shape} and {ntimes} time samples")

        # For each saved iteration, unpack input columns, execute WarmRain, and
        # repack the result into that iteration's original serialized layout.
        for time_index in range(ntimes):
            for name in self.in_vars["data_vars"]:
                destination = fields[name].field[:]
                source = inputs[name][:, time_index, ...]
                ni, nj = destination.shape[:2]
                # Preserve missing levels above a cropped input slice.
                destination[:] = np.nan
                # Reshape and copy the serialized data into the state field.
                if destination.ndim == 2:
                    safe_assign_array(destination, source.reshape((ni, nj), order="F"))
                else:
                    nlevels = source.shape[-1]
                    unpacked = source.reshape((ni, nj, nlevels), order="F")
                    start = 0 if nlevels == destination.shape[-1] else self.level_start
                    safe_assign_array(destination[:, :, start : start + nlevels], unpacked)

            code._microphysics._gfdl_microphysics_v3._driver._mp_full._warm_rain(
                non_anvil_large_scale_evaporation=state.microphysics_state.non_anvil_large_scale.evaporation,
                gfdl_mp_v3_ccn=gfdl_mp_v3_locals.ccn,
                gfdl_mp_v3_cloud_fraction=gfdl_mp_v3_locals.cloud_fraction,
                gfdl_mp_v3_cpaut=gfdl_mp_v3_locals.cpaut,
                gfdl_mp_v3_density=gfdl_mp_v3_locals.density,
                gfdl_mp_v3_density_factor=gfdl_mp_v3_locals.density_factor,
                gfdl_mp_v3_dry_dp=gfdl_mp_v3_locals.dry_dp,
                gfdl_mp_v3_factor_rc=gfdl_mp_v3_locals.factor_rc,
                gfdl_mp_v3_h_var=gfdl_mp_v3_locals.h_var,
                gfdl_mp_v3_mixing_ratio_graupel=gfdl_mp_v3_locals.mixing_ratio.graupel,
                gfdl_mp_v3_mixing_ratio_ice=gfdl_mp_v3_locals.mixing_ratio.ice,
                gfdl_mp_v3_mixing_ratio_liquid=gfdl_mp_v3_locals.mixing_ratio.liquid,
                gfdl_mp_v3_mixing_ratio_rain=gfdl_mp_v3_locals.mixing_ratio.rain,
                gfdl_mp_v3_mixing_ratio_snow=gfdl_mp_v3_locals.mixing_ratio.snow,
                gfdl_mp_v3_mixing_ratio_vapor=gfdl_mp_v3_locals.mixing_ratio.vapor,
                gfdl_mp_v3_mppar=gfdl_mp_v3_locals.mppar,
                gfdl_mp_v3_mpper=gfdl_mp_v3_locals.mpper,
                gfdl_mp_v3_mppxr=gfdl_mp_v3_locals.mppxr,
                gfdl_mp_v3_t=gfdl_mp_v3_locals.t,
                mp_full_terminal_velocity_liquid=mp_full_locals.terminal_velocity.liquid,
                mp_full_terminal_velocity_rain=mp_full_locals.terminal_velocity.rain,
            )

            # Restore the serialized horizontal and vertical output layout.
            for name in self.out_vars:
                output_sample = outputs[name][:, time_index, ...]
                field = fields[name].field[:]
                start = 0 if field.ndim == 2 or output_sample.shape[-1] == field.shape[-1] else self.level_start
                saved_levels = field if field.ndim == 2 else field[:, :, start : start + output_sample.shape[-1]]
                safe_assign_array(
                    output_sample,
                    saved_levels.reshape(output_sample.shape, order="F"),
                )

        return outputs
