from f90nml import Namelist
from ndsl import QuantityFactory, StencilFactory
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.dsl.typing import Int
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.utils import safe_assign_array

from pyTurbulence.SHOCMF.edmf import (
    estimate_scale_height,
    initialize_updraft_properties,
)
from pyTurbulence.SHOCMF.config import SHOCMFConfiguration
from pyMoist.saturation_tables import GlobalTable_saturation_tables, get_saturation_vapor_pressure_table

class TranslateEstimateScaleHeight(TranslateFortranData2Py):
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
            "phis": {},
            "qv3": {},
            "t3": {},
            "tmp": {},
            "wqt": {},
            "wthv": {},
            "zlo3": {},
            "pw3": {},
            "zw3_ESH": {},
        }

        # FloatField Outputs
        self.out_vars = {
            "L0_ESH": self.grid.compute_dict(),
            "nup2": self.grid.compute_dict(),
            "pmid": self.grid.compute_dict(),
            "ztop": self.grid.compute_dict(),
        }

    def extra_data_load(self, data_loader: DataLoader):
        self.constants_edmf = data_loader.load("EDMF-constants")
        self.constants_shoc = data_loader.load("SHOCMF-constants")

    def compute(self, inputs):
        config = SHOCMFConfiguration(**self.constants_edmf,**self.constants_shoc)
        self.quantity_factory.add_data_dimensions(
            {"number_of_properties": int(config.NUP)}
        )

        _initialize_updraft_properties = self.stencil_factory.from_dims_halo(
            func=initialize_updraft_properties,
            compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
            externals={"NUP": config.NUP},
        )
        _estimate_scale_height = self.stencil_factory.from_dims_halo(
            func=estimate_scale_height,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "ET": config.ET,
                "L0_EDMF": config.L0_EDMF,
                "L0fac": config.L0fac,
            },
        )

        # Inputs
        phis = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM], units="n/a")
        safe_assign_array(phis.view[:, :], inputs["phis"])
        qv3 = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        safe_assign_array(qv3.view[:, :, :], inputs["qv3"])
        t3 = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        safe_assign_array(t3.view[:, :, :], inputs["t3"])
        tmp_solver = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM], units="n/a")
        safe_assign_array(tmp_solver.view[:, :], inputs["tmp"])
        wqt = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM], units="n/a")
        safe_assign_array(wqt.view[:, :], inputs["wqt"])
        wthv = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM], units="n/a")
        safe_assign_array(wthv.view[:, :], inputs["wthv"])
        zlo3 = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        safe_assign_array(zlo3.view[:, :, :], inputs["zlo3"])
        pw3 = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_INTERFACE_DIM], units="n/a")
        safe_assign_array(pw3.view[:, :, :], inputs["pw3"])
        zw3 = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_INTERFACE_DIM], units="n/a")
        safe_assign_array(zw3.view[:, :, :], inputs["zw3_ESH"])



        # Outputs
        L0 = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM], units="n/a")
        nup2 = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM], units="n/a", dtype=Int)
        pmid = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        ztop = QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM], units="n/a")
        updraft_dims = [
            I_DIM,
            J_DIM,
            K_INTERFACE_DIM,
            "number_of_properties",
        ]
        updraft_properties = {
            name: QuantityFactory.zeros(
                self.quantity_factory, dims=updraft_dims, units="n/a"
            )
            for name in ("UPW", "UPTHL", "UPTHV", "UPQT", "UPA", "UPU", "UPV", "UPQI", "UPQL")
        }
        ENT = QuantityFactory.zeros(
            self.quantity_factory,
            dims=[I_DIM, J_DIM, K_DIM, "number_of_properties"],
            units="n/a",
        )
        QR= QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        QS= QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")
        z= QuantityFactory.zeros(self.quantity_factory, dims=[I_DIM, J_DIM, K_DIM], units="n/a")

        saturation_vapor_pressure_table = get_saturation_vapor_pressure_table(self.stencil_factory)
        self.esx =  saturation_vapor_pressure_table.esx
   
        _initialize_updraft_properties(
            wthv=wthv,
            tmp_solver=tmp_solver,
            phis=phis,
            nup2=nup2,
            **updraft_properties,
        )

        _estimate_scale_height(
            wthv=wthv,
            tmp_solver=tmp_solver,
            phis=phis,
            ENT=ENT,
            QR=QR,
            QS=QS,
            pw3=pw3,
            t3=t3,
            wqt=wqt,
            qv3=qv3,
            zlo3=zlo3,
            L0=L0,
            pmid=pmid,
            esx=self.esx,
            ztop=ztop,
            zw3=zw3,
            z=z,
        )

        return {
            "L0_ESH": L0.view[:],
            "nup2": nup2.view[:],
            "pmid": pmid.view[:],
            "ztop": ztop.view[:],
            "z_test": z.view[:],
        }
