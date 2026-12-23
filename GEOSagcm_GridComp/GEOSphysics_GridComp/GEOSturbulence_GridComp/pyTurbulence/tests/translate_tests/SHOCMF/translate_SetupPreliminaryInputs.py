from f90nml import Namelist
from ndsl import QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.utils import safe_assign_array
from pyTurbulence.SHOCMF.config import SHOCMFConfiguration
from pyTurbulence.SHOCMF.shoc import setup_preliminary_inputs


class TranslateSetupPreliminaryInputs(TranslateFortranData2Py):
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
            "FCLD": {},
            "PLE": {},
            "QGTOT": {},
            "QITOT": {},
            "QLTOT": {},
            "QRTOT": {},
            "QSTOT": {},
            "ZLE": {},
        }

        # FloatField Outputs
        self.out_vars = {
            "PLO": self.grid.compute_dict(),
            "QA": self.grid.compute_dict(),
            "QI": self.grid.compute_dict(),
            "QL": self.grid.compute_dict(),
            "Z": self.grid.compute_dict(),
            "ZL0": self.grid.compute_dict(),
        }

    def extra_data_load(self, data_loader: DataLoader):
        self.constants_shoc = data_loader.load("SHOCMF-constants")

    def compute(self, inputs):
        config = SHOCMFConfiguration(**self.constants_shoc)

        _setup_preliminary_inputs = self.stencil_factory.from_dims_halo(
            func=setup_preliminary_inputs,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        # Inputs
        fcld = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        safe_assign_array(fcld.view[:, :], inputs["FCLD"])
        p_interface = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_INTERFACE_DIM], units="n/a")
        safe_assign_array(p_interface.view[:, :, :], inputs["PLE"])
        suspended_graupel = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        safe_assign_array(suspended_graupel.view[:, :, :], inputs["QGTOT"])
        qitot = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        safe_assign_array(qitot.view[:, :], inputs["QITOT"])
        qltot = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        safe_assign_array(qltot.view[:, :], inputs["QLTOT"])
        suspended_rain = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        safe_assign_array(suspended_rain.view[:, :, :], inputs["QRTOT"])
        suspended_snow = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        safe_assign_array(suspended_snow.view[:, :, :], inputs["QSTOT"])
        zle = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_INTERFACE_DIM], units="n/a")
        safe_assign_array(zle.view[:, :, :], inputs["ZLE"])

        # Outputs
        plo = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        qa = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        qi = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        ql = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        z = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        zl0 = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_INTERFACE_DIM], units="n/a")

        _setup_preliminary_inputs(
            zle=zle,
            zl0=zl0,
            qltot=qltot,
            suspended_rain=suspended_rain,
            ql=ql,
            qi=qi,
            qitot=qitot,
            suspended_snow=suspended_snow,
            suspended_graupel=suspended_graupel,
            qa=qa,
            fcld=fcld,
            z=z,
            p_interface=p_interface,
            plo=plo,
        )

        return {
            "PLO": plo.view[:],
            "QA": qa.view[:],
            "QI": qi.view[:],
            "QL": ql.view[:],
            "Z": z.view[:],
            "ZL0": zl0.view[:],
        }
