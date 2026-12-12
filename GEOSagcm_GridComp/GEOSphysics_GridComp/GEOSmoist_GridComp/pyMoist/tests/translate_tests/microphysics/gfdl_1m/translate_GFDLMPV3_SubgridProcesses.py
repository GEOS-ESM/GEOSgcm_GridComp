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


class TranslateGFDLMPV3_SubgridProcesses(TranslateFortranData2Py):
    """Test GFDLMPV3 subgrid cloud and precipitation processes.

    The test reconstructs each saved time-sample column and executes the
    isolated subgrid-process loop, then restores the serialized column layout
    for comparison with the Fortran reference.
    """

    def __init__(self, grid: Grid, namelist: Namelist, stencil_factory: StencilFactory):
        super().__init__(grid, stencil_factory)
        self.quantity_factory = grid.quantity_factory

        # These fields are saved once per MPV3 loop iteration. Keep the
        # serialized names here; the runtime mapping is defined in compute().
        self.in_vars["data_vars"] = {
            f"{name}_data_buffered_in_n_loop": {}
            for name in (
                "DEN",
                "DENFAC",
                "T",
                "QA",
                "QV",
                "QL",
                "QR",
                "QI",
                "QS",
                "QG",
                "DP",
                "CCN",
                "CIN",
                "RSUBL",
                "H_VAR",
                "MPPCW",
                "MPPEW",
                "MPPE1",
                "MPPDI",
                "MPPD1",
                "MPPDS",
                "MPPDG",
                "MPPSI",
                "MPPS1",
                "MPPSS",
                "MPPSG",
                "MPPFW",
                "ONEMSIG",
            )
        }
        self.out_vars = self.in_vars["data_vars"].copy()

    def extra_data_load(self, data_loader: DataLoader):
        # Load the same namelist values used by the Fortran phase.
        self.constants = data_loader.load("GFDL1M-Config")
        self.cwd = str(data_loader._data_path)
        lid = self.constants["GFDL_MP_KLID"]
        self.level_start = int(lid - Int(1)) if lid > 0 else 0

    def compute(self, inputs):
        # Normalize the config without changing the saved Fortran convention.
        constants = self.constants.copy()
        lid = constants["GFDL_MP_KLID"]
        constants["GFDL_MP_KLID"] = lid - Int(1) if lid > 0 else Int(0)
        config = GFDL1MConfig(CWD=self.cwd, **constants)
        if not config.GFDL_MP3:
            raise NotImplementedError("The GFDL1M MPV3 translator requires GFDL_MP3.")

        # Allocate NaN-filled State and externally accessible MPV3 locals.
        # Only sublimation is represented in State; the other savepoint arrays
        # are process work fields held in the local containers.
        state = PhysicsState.full(self.quantity_factory, np.nan)
        gfdl_mp_v3_locals = GFDLMPV3Locals.make_as_state(self.quantity_factory)

        # Map each serialized variable to its State or MPV3 local quantity.
        fields = {
            # Density, thermodynamic state, and hydrometeor species.
            "DEN_data_buffered_in_n_loop": gfdl_mp_v3_locals.density,
            "DENFAC_data_buffered_in_n_loop": gfdl_mp_v3_locals.density_factor,
            "T_data_buffered_in_n_loop": gfdl_mp_v3_locals.t,
            "QA_data_buffered_in_n_loop": gfdl_mp_v3_locals.cloud_fraction,
            "QV_data_buffered_in_n_loop": gfdl_mp_v3_locals.mixing_ratio.vapor,
            "QL_data_buffered_in_n_loop": gfdl_mp_v3_locals.mixing_ratio.liquid,
            "QR_data_buffered_in_n_loop": gfdl_mp_v3_locals.mixing_ratio.rain,
            "QI_data_buffered_in_n_loop": gfdl_mp_v3_locals.mixing_ratio.ice,
            "QS_data_buffered_in_n_loop": gfdl_mp_v3_locals.mixing_ratio.snow,
            "QG_data_buffered_in_n_loop": gfdl_mp_v3_locals.mixing_ratio.graupel,
            "DP_data_buffered_in_n_loop": gfdl_mp_v3_locals.dry_dp,
            "CCN_data_buffered_in_n_loop": gfdl_mp_v3_locals.ccn,
            "CIN_data_buffered_in_n_loop": gfdl_mp_v3_locals.cin,
            "RSUBL_data_buffered_in_n_loop": state.microphysics_state.non_anvil_large_scale.sublimation,
            # Subgrid tendencies and process-rate work arrays.
            "H_VAR_data_buffered_in_n_loop": gfdl_mp_v3_locals.h_var,
            "MPPCW_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppcw,
            "MPPEW_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppew,
            "MPPE1_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppe1,
            "MPPDI_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppdi,
            "MPPD1_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppd1,
            "MPPDS_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppds,
            "MPPDG_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppdg,
            "MPPSI_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppsi,
            "MPPS1_data_buffered_in_n_loop": gfdl_mp_v3_locals.mpps1,
            "MPPSS_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppss,
            "MPPSG_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppsg,
            "MPPFW_data_buffered_in_n_loop": gfdl_mp_v3_locals.mppfw,
            "ONEMSIG_data_buffered_in_n_loop": gfdl_mp_v3_locals.one_minus_sigma,
        }

        # Clear optional State fields absent from this phase mapping. Keep the
        # mapped sublimation field allocated because it is an input and output.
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
        # Determine sample count, allocate outputs, and validate serialized
        # horizontal packing and whether the vertical data spans the full column
        # or only the Fortran lid-to-bottom portion.
        ntimes = inputs[next(iter(self.in_vars["data_vars"]))].shape[1]
        outputs = {name: np.empty_like(inputs[name]) for name in self.out_vars}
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

        # Load each saved loop sample. Flattened horizontal columns are reshaped
        # in Fortran order; levels not present in a lid-truncated savepoint stay NaN.
        for time_index in range(ntimes):
            for name in self.in_vars["data_vars"]:
                destination = fields[name].field[:]
                source = inputs[name][:, time_index, ...]
                ni, nj = destination.shape[:2]
                destination[:] = np.nan

                if destination.ndim == 2:
                    safe_assign_array(destination, source.reshape((ni, nj), order="F"))
                else:
                    nlevels = source.shape[-1]
                    unpacked = source.reshape((ni, nj, nlevels), order="F")
                    start = 0 if nlevels == destination.shape[-1] else self.level_start
                    safe_assign_array(destination[:, :, start : start + nlevels], unpacked)

            # Execute only the target subgrid process for this saved sample.
            code._microphysics._gfdl_microphysics_v3._driver._mp_full._subgrid_processes(
                non_anvil_large_scale_sublimation=state.microphysics_state.non_anvil_large_scale.sublimation,
                gfdl_mp_v3_ccn=gfdl_mp_v3_locals.ccn,
                gfdl_mp_v3_cin=gfdl_mp_v3_locals.cin,
                gfdl_mp_v3_cloud_fraction=gfdl_mp_v3_locals.cloud_fraction,
                gfdl_mp_v3_density=gfdl_mp_v3_locals.density,
                gfdl_mp_v3_density_factor=gfdl_mp_v3_locals.density_factor,
                gfdl_mp_v3_dry_dp=gfdl_mp_v3_locals.dry_dp,
                gfdl_mp_v3_h_var=gfdl_mp_v3_locals.h_var,
                gfdl_mp_v3_mixing_ratio_graupel=gfdl_mp_v3_locals.mixing_ratio.graupel,
                gfdl_mp_v3_mixing_ratio_ice=gfdl_mp_v3_locals.mixing_ratio.ice,
                gfdl_mp_v3_mixing_ratio_liquid=gfdl_mp_v3_locals.mixing_ratio.liquid,
                gfdl_mp_v3_mixing_ratio_rain=gfdl_mp_v3_locals.mixing_ratio.rain,
                gfdl_mp_v3_mixing_ratio_snow=gfdl_mp_v3_locals.mixing_ratio.snow,
                gfdl_mp_v3_mixing_ratio_vapor=gfdl_mp_v3_locals.mixing_ratio.vapor,
                gfdl_mp_v3_mppd1=gfdl_mp_v3_locals.mppd1,
                gfdl_mp_v3_mppdg=gfdl_mp_v3_locals.mppdg,
                gfdl_mp_v3_mppdi=gfdl_mp_v3_locals.mppdi,
                gfdl_mp_v3_mppds=gfdl_mp_v3_locals.mppds,
                gfdl_mp_v3_mppe1=gfdl_mp_v3_locals.mppe1,
                gfdl_mp_v3_mppfw=gfdl_mp_v3_locals.mppfw,
                gfdl_mp_v3_mpps1=gfdl_mp_v3_locals.mpps1,
                gfdl_mp_v3_mppsg=gfdl_mp_v3_locals.mppsg,
                gfdl_mp_v3_mppsi=gfdl_mp_v3_locals.mppsi,
                gfdl_mp_v3_mppss=gfdl_mp_v3_locals.mppss,
                gfdl_mp_v3_one_minus_sigma=gfdl_mp_v3_locals.one_minus_sigma,
                gfdl_mp_v3_t=gfdl_mp_v3_locals.t,
            )

            # Pack each result back to its original flattened Fortran layout.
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
