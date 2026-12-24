from f90nml import Namelist
from ndsl import StencilFactory
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from pyTurbulence.SHOCMF.config import SHOCMFConfiguration
from pyTurbulence.SHOCMF.shoc import RUN_SHOC
from pyTurbulence.SHOCMF.state import SHOCMFState


class TranslateRUN_SHOC(TranslateFortranData2Py):
    def __init__(
        self,
        grid,
        namelist: Namelist,
        stencil_factory: StencilFactory,
    ):
        super().__init__(grid, stencil_factory)
        self.stencil_factory = stencil_factory
        self.quantity_factory = grid.quantity_factory

        # FloatField Inputs
        self.in_vars["data_vars"] = {
            "BUOYF": {},
            "DRYCBLH": {},
            "FCLD": {},
            "MFTKE": {},
            "OMEGA": {},
            "PLE": {},
            "Q": {},
            "QGTOT": {},
            "QITOT": {},
            "QLTOT": {},
            "QRTOT": {},
            "QSTOT": {},
            "SH": {},
            "T": {},
            "TKESHOC_IN": {},
            "TKH_IN": {},
            "U": {},
            "V": {},
            "WTHV2": {},
            "ZLE": {},
            "ISOTROPY_IN": {},
        }

        # FloatField Outputs
        self.out_vars = {
            "ISOTROPY": self.grid.compute_dict(),
            "KM": self.grid.compute_dict(),
            "TKEDISS": self.grid.compute_dict(),
            "TKESHOC": self.grid.compute_dict(),
            "TKH": self.grid.compute_dict(),
            "RI": self.grid.compute_dict(),
            "BRUNTSHOC": self.grid.compute_dict(),
            "KH": self.grid.compute_dict(),
        }

    def extra_data_load(self, data_loader: DataLoader):
        self.constants = data_loader.load("SHOCMF-constants")

    def compute(self, inputs):
        config = SHOCMFConfiguration(**self.constants)

        state = SHOCMFState.zeros(
            self.quantity_factory,
        )

        run_shoc = RUN_SHOC(
            self.stencil_factory,
            self.quantity_factory,
            config,
        )

        # Inputs
        state.input.buoyf.field[:] = inputs["BUOYF"]
        state.input.drycblh.field[:] = inputs["DRYCBLH"]
        state.input.fcld.field[:] = inputs["FCLD"]
        state.input.mftke.field[:] = inputs["MFTKE"]
        state.input.omega.field[:] = inputs["OMEGA"]
        state.input.p_interface.field[:] = inputs["PLE"]
        state.input.vapor.field[:] = inputs["Q"]
        state.input.suspended_graupel.field[:] = inputs["QGTOT"]
        state.input.qitot.field[:] = inputs["QITOT"]
        state.input.qltot.field[:] = inputs["QLTOT"]
        state.input.suspended_rain.field[:] = inputs["QRTOT"]
        state.input.suspended_snow.field[:] = inputs["QSTOT"]
        state.input.sh.field[:] = inputs["SH"]
        state.input.t.field[:] = inputs["T"]
        state.input.u.field[:] = inputs["U"]
        state.input.v.field[:] = inputs["V"]
        state.input.buoyancy_flux.field[:] = inputs["WTHV2"]
        state.input.zle.field[:] = inputs["ZLE"]
        state.output.isotropy.field[:] = inputs["ISOTROPY_IN"]

        # In/outs
        state.input_output.tkeshoc.field[:] = inputs["TKESHOC_IN"]
        state.input_output.tkh.field[:] = inputs["TKH_IN"]

        run_shoc(state)

        return {
            "ISOTROPY": state.output.isotropy.view[:],
            "KM": state.output.km.view[:],
            "TKEDISS": state.output.tkediss.view[:],
            "TKESHOC": state.input_output.tkeshoc.view[:],
            "TKH": state.input_output.tkh.view[:],
            "RI": state.output.richardson_number.view[:],
            "BRUNTSHOC": state.output.brunt_vaisalla_frequency.view[:],
            "KH": state.output.kh.view[:],
        }
