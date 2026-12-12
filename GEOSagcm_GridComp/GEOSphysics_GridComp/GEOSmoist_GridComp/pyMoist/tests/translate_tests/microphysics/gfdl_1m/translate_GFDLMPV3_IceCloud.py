import numpy as np
from f90nml import Namelist
from ndsl import StencilFactory
from ndsl.dsl.typing import Int
from ndsl.stencils.testing.grid import Grid
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.utils import safe_assign_array

from pyMoist import GFDL1M, GFDL1MConfig
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.locals import GFDLMPV3Locals
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.mp_full.mp_full_locals import MPFullLocals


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
        gfdl_mp_v3_locals = GFDLMPV3Locals.make_as_state(self.quantity_factory)
        mp_full_locals = MPFullLocals.make_as_state(self.quantity_factory)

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

        code = GFDL1M(
            stencil_factory=self.stencil_factory,
            quantity_factory=self.quantity_factory,
            config=config,
        )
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
                gfdl_mp_v3_cloud_fraction=gfdl_mp_v3_locals.cloud_fraction,
                gfdl_mp_v3_convection_fraction=gfdl_mp_v3_locals.convection_fraction,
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
                gfdl_mp_v3_mppag=gfdl_mp_v3_locals.mppag,
                gfdl_mp_v3_mppas=gfdl_mp_v3_locals.mppas,
                gfdl_mp_v3_mppfr=gfdl_mp_v3_locals.mppfr,
                gfdl_mp_v3_mppfw=gfdl_mp_v3_locals.mppfw,
                gfdl_mp_v3_mppmg=gfdl_mp_v3_locals.mppmg,
                gfdl_mp_v3_mppmi=gfdl_mp_v3_locals.mppmi,
                gfdl_mp_v3_mppms=gfdl_mp_v3_locals.mppms,
                gfdl_mp_v3_mpprg=gfdl_mp_v3_locals.mpprg,
                gfdl_mp_v3_mpprs=gfdl_mp_v3_locals.mpprs,
                gfdl_mp_v3_mppxg=gfdl_mp_v3_locals.mppxg,
                gfdl_mp_v3_mppxs=gfdl_mp_v3_locals.mppxs,
                gfdl_mp_v3_one_minus_sigma=gfdl_mp_v3_locals.one_minus_sigma,
                gfdl_mp_v3_surface_type=gfdl_mp_v3_locals.surface_type,
                gfdl_mp_v3_t=gfdl_mp_v3_locals.t,
                mp_full_terminal_velocity_graupel=mp_full_locals.terminal_velocity.graupel,
                mp_full_terminal_velocity_ice=mp_full_locals.terminal_velocity.ice,
                mp_full_terminal_velocity_liquid=mp_full_locals.terminal_velocity.liquid,
                mp_full_terminal_velocity_rain=mp_full_locals.terminal_velocity.rain,
                mp_full_terminal_velocity_snow=mp_full_locals.terminal_velocity.snow,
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
