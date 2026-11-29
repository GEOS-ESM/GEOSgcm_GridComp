import dataclasses
import numpy as np
from typing import get_args

from f90nml import Namelist
from ndsl import StencilFactory
from ndsl.stencils.testing.grid import Grid
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.utils import safe_assign_array
from ndsl.dsl.typing import Int

from pyMoist import GFDL1M, GFDL1MConfig, GFDL1MState
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.mp_full.mp_full_locals import MPFullLocals
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.locals import GFDLMPV3Locals
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.constants import GRAV


class TranslateGFDLMPV3_IceCloud(TranslateFortranData2Py):
    """Test the GFDLMPV3 ice-cloud parameterization against serialized fields.

    The test reconstructs the atmospheric state and hydrometeor quantities at
    the ice-cloud phase boundary, executes the isolated ice-cloud process, and
    compares its prognostic and diagnostic outputs with the Fortran reference.
    """

    def __init__(self, grid: Grid, namelist: Namelist, stencil_factory: StencilFactory):
        super().__init__(grid, stencil_factory)
        self.quantity_factory = grid.quantity_factory
        self.in_vars["data_vars"] = {
            f"{name}_data_buffered_in_n_loop": {}
            for name in (
                "DP",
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
                "VTI",
                "VTS",
                "VTG",
                "H_VAR",
                "MPPFW",
                "MPPFR",
                "MPPMI",
                "MPPMS",
                "MPPMG",
                "MPPAS",
                "MPPAG",
                "MPPRS",
                "MPPRG",
                "MPPXS",
                "MPPXG",
                "SRF_TYPE",
                "CNV_FRACTION",
                "ONEMSIG",
            )
        }
        self.out_vars = self.in_vars["data_vars"]

    def extra_data_load(self, data_loader: DataLoader):
        # Load the MPV3 config and compute the lid offset used by cropped buffers.
        self.constants = data_loader.load("GFDL1M-Config")
        if "TURNRHCRIT" in self.constants:
            self.constants["TURNRHCRIT_SFC"] = self.constants.pop("TURNRHCRIT")
            self.constants["TURNRHCRIT_TOP"] = 3250.0
        self.constants.setdefault("MIN_RH_CRIT", 0.725)
        self.cwd = str(data_loader._data_path)
        lid = self.constants["GFDL_MP_KLID"]
        self.level_start = int(lid - Int(1)) if lid > 0 else 0

    def compute(self, inputs):
        # Convert the saved Fortran lid to Python indexing; retain the offset
        # for translating any lid-cropped vertical input buffers.
        constants = self.constants.copy()
        # shift GFDL_MP_KLID to be zero-based for Python
        lid = constants["GFDL_MP_KLID"]
        constants["GFDL_MP_KLID"] = lid - Int(1) if lid > 0 else Int(0)
        # Keep the full grid; the IceCloud stencil itself applies the lid.
        config = GFDL1MConfig(
            CWD=self.cwd,
            **constants,
        )
        if not config.GFDL_MP3:
            raise NotImplementedError("The Python GFDL1M microphysics translator requires GFDL_MP3.")
        state = GFDL1MState.full(self.quantity_factory, np.nan)
        gfdl_mp_v3_locals = GFDLMPV3Locals.empty(self.quantity_factory)
        mp_full_locals = MPFullLocals.empty(self.quantity_factory)

        # Map saved hydrometeor and process fields to MPV3/MPFull local storage.
        fields = {
            # Thermodynamic, condensate, density, and ventilation inputs.
            "DP_data_buffered_in_n_loop": gfdl_mp_v3_locals.dry_dp,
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
            "VTI_data_buffered_in_n_loop": mp_full_locals.terminal_velocity.ice,
            "VTS_data_buffered_in_n_loop": mp_full_locals.terminal_velocity.snow,
            "VTG_data_buffered_in_n_loop": mp_full_locals.terminal_velocity.graupel,
            # Ice-cloud process coefficients and phase-control diagnostics.
            "H_VAR_data_buffered_in_n_loop": gfdl_mp_v3_locals.h_var,
            "MPPFW_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppfw,
            "MPPFR_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppfr,
            "MPPMI_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppmi,
            "MPPMS_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppms,
            "MPPMG_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppmg,
            "MPPAS_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppas,
            "MPPAG_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppag,
            "MPPRS_data_buffered_in_n_loop": gfdl_mp_v3_locals.mpprs,
            "MPPRG_data_buffered_in_n_loop": gfdl_mp_v3_locals.mpprg,
            "MPPXS_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppxs,
            "MPPXG_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppxg,
            "SRF_TYPE_data_buffered_in_n_loop": gfdl_mp_v3_locals.surface_type,
            "CNV_FRACTION_data_buffered_in_n_loop": gfdl_mp_v3_locals.convection_fraction,
            "ONEMSIG_data_buffered_in_n_loop": gfdl_mp_v3_locals.one_minus_sigma,
        }

        # Optional State fields omitted from the phase map mirror unallocated
        # Fortran pointers. The mapping protects any State quantities in use.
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
            state=state,
        )
        driver = code._microphysics._gfdl_microphysics_v3._driver
        driver._gfdl_mp_v3_locals = gfdl_mp_v3_locals
        driver._mp_full._mp_full_locals = mp_full_locals

        # Determine the number of serialized process iterations and allocate
        # output buffers that preserve the input shapes.
        ntimes = inputs[next(iter(self.in_vars["data_vars"]))].shape[1]

        outputs = {name: np.empty_like(inputs[name]) for name in self.out_vars}

        # Check both horizontal column packing and accepted vertical extents.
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

        # For each saved iteration, unpack the flattened columns, run IceCloud,
        # then repack output levels in the original Fortran serialization order.
        for time_index in range(ntimes):
            for name in self.in_vars["data_vars"]:
                destination = fields[name].field[:]
                source = inputs[name][:, time_index, ...]
                ni, nj = destination.shape[:2]
                # Missing levels above a cropped input remain NaN.
                destination[:] = np.nan
                # Reshape and copy the serialized data into the state field.
                if destination.ndim == 2:
                    safe_assign_array(destination, source.reshape((ni, nj), order="F"))
                else:
                    nlevels = source.shape[-1]
                    unpacked = source.reshape((ni, nj, nlevels), order="F")
                    start = 0 if nlevels == destination.shape[-1] else self.level_start
                    safe_assign_array(destination[:, :, start : start + nlevels], unpacked)

            code._microphysics._gfdl_microphysics_v3._driver._mp_full._ice_cloud(
                code._microphysics._gfdl_microphysics_v3._driver._gfdl_mp_v3_locals,
                code._microphysics._gfdl_microphysics_v3._driver._mp_full._mp_full_locals,
            )

            # Restore the saved horizontal/vertical serialization layout.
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
