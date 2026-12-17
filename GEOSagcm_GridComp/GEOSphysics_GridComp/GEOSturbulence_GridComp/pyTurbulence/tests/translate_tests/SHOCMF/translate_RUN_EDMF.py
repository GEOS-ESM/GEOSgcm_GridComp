from f90nml import Namelist
from ndsl import StencilFactory, QuantityFactory
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM

from pyTurbulence.SHOCMF.edmf import RUN_EDMF
from pyTurbulence.SHOCMF.config import SHOCMFConfiguration
from pyTurbulence.SHOCMF.state import SHOCMFState


class TranslateRUN_EDMF(TranslateFortranData2Py):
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
            "EVAP": {},
            "FRLAND": {},
            "PHIS": {},
            "PLE": {},
            "Q": {},
            "QITOT": {},
            "QLTOT": {},
            "RHOE": {},
            "SH": {},
            "T": {},
            "THL": {},
            "THV": {},
            "TKESHOC": {},
            "U": {},
            "V": {},
            "Z": {},
            "ZL0": {},
            "ZPBL": {},
        }

        # FloatField Outputs
        self.out_vars = {
            "UPA": self.grid.compute_dict(),
            "UPQT": self.grid.compute_dict(),
            "UPTHV": self.grid.compute_dict(),
            "UPU": self.grid.compute_dict(),
            "UPV": self.grid.compute_dict(),
            "UPW": self.grid.compute_dict(),
        }

    def extra_data_load(self, data_loader: DataLoader):
        self.constants_edmf = data_loader.load("EDMF-constants")
        self.constants_shoc = data_loader.load("SHOCMF-constants")
        #self.poisson_counts = data_loader.load("RUN_EDMF-Out")["ENTi"]
        
    def compute(self, inputs):
        config = SHOCMFConfiguration(**self.constants_edmf,**self.constants_shoc)

        state = SHOCMFState.zeros(
            self.quantity_factory,
        )

        run_edmf = RUN_EDMF(
            self.stencil_factory,
            self.quantity_factory,
            config,
            state,
        )

        # Inputs
        state.input.EVAP.field[:] = inputs["EVAP"]
        state.input.FRLAND.field[:] = inputs["FRLAND"]
        state.input.PHIS.field[:] = inputs["PHIS"]
        state.input.PLE.field[:] = inputs["PLE"]
        state.input.Q.field[:] = inputs["Q"]
        state.input.QITOT.field[:] = inputs["QITOT"]
        state.input.QLTOT.field[:] = inputs["QLTOT"]
        state.input.RHOE.field[:] = inputs["RHOE"]
        state.input.SH.field[:] = inputs["SH"]
        state.input.T.field[:] = inputs["T"]
        state.input.THL.field[:] = inputs["THL"]
        state.input.THV.field[:] = inputs["THV"]
        state.input.TKESHOC.field[:] = inputs["TKESHOC"]
        state.input.U.field[:] = inputs["U"]
        state.input.V.field[:] = inputs["V"]
        state.input.Z.field[:] = inputs["Z"]
        state.input.ZL0.field[:] = inputs["ZL0"]
        state.input.ZPBL.field[:] = inputs["ZPBL"]


        UPA = QuantityFactory.zeros(
            self.quantity_factory,
            dims=[
                I_DIM,
                J_DIM,
                K_INTERFACE_DIM,
                "number_of_properties",
            ],
            units="n/a",
        )
        UPQT= QuantityFactory.zeros(
            self.quantity_factory,
            dims=[
                I_DIM,
                J_DIM,
                K_INTERFACE_DIM,
                "number_of_properties",
            ],
            units="n/a",
        )
        UPTHV= QuantityFactory.zeros(
            self.quantity_factory,
            dims=[
                I_DIM,
                J_DIM,
                K_INTERFACE_DIM,
                "number_of_properties",
            ],
            units="n/a",
        )
        UPU= QuantityFactory.zeros(
            self.quantity_factory,
            dims=[
                I_DIM,
                J_DIM,
                K_INTERFACE_DIM,
                "number_of_properties",
            ],
            units="n/a",
        )
        UPV= QuantityFactory.zeros(
            self.quantity_factory,
            dims=[
                I_DIM,
                J_DIM,
                K_INTERFACE_DIM,
                "number_of_properties",
            ],
            units="n/a",
        )
        UPW= QuantityFactory.zeros(
            self.quantity_factory,
            dims=[
                I_DIM,
                J_DIM,
                K_INTERFACE_DIM,
                "number_of_properties",
            ],
            units="n/a",
        )


        run_edmf(
            UPA=UPA,
            UPQT=UPQT,
            UPTHV=UPTHV,
            UPU=UPU,
            UPV=UPV,
            UPW=UPW,
        )

        return {
            "UPA": UPA.view[:],
            "UPQT": UPQT.view[:],
            "UPTHV": UPTHV.view[:],
            "UPU": UPU.view[:],
            "UPV": UPV.view[:],
            "UPW": UPW.view[:],
        }
