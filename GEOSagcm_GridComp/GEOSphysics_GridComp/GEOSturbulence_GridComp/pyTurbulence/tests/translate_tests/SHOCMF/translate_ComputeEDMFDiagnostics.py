from f90nml import Namelist
from ndsl import QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.dsl.typing import Int
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.utils import safe_assign_array

from pyTurbulence.SHOCMF.config import SHOCMFConfiguration
from pyTurbulence.SHOCMF.edmf import (
    compute_edmf_diagnostics,
    mask_and_flip_edmf_plumes,
)


class TranslateComputeEDMFDiagnostics(TranslateFortranData2Py):
    def __init__(
        self,
        grid,
        namelist: Namelist,
        stencil_factory: StencilFactory,
    ):
        super().__init__(grid, stencil_factory)
        self.stencil_factory = stencil_factory
        self.quantity_factory = grid.quantity_factory

        self.in_vars["data_vars"] = {
            "s_buoyf": {},
            "wthv": {},
            "tmp_solver": {},
            "ztop": {},
            "phis": {},
            "nup2": {},
            "s_aw2": {},
            "s_aw3": {},
            "s_ahlqt": {},
            "moist_a": {},
            "s_aqt3": {},
            "s_ahl3": {},
            "UPA": {},
            "UPW": {},
            "UPTHL": {},
            "UPQT": {},
        }

        self.out_vars = {
            "buoyf": self.grid.compute_dict(),
            "mfw2": self.grid.compute_dict(),
            "mfw3": self.grid.compute_dict(),
            "mfhlqt": self.grid.compute_dict(),
            "mfqt3": self.grid.compute_dict(),
            "mfhl3": self.grid.compute_dict(),
            "UPW": self.grid.compute_dict(),
            "UPTHL": self.grid.compute_dict(),
            "UPQT": self.grid.compute_dict(),
        }

    def extra_data_load(self, data_loader: DataLoader):
        self.constants_edmf = data_loader.load("EDMF-constants")
        self.constants_shoc = data_loader.load("SHOCMF-constants")

    def compute(self, inputs):
        config = SHOCMFConfiguration(
            **self.constants_edmf,
            **self.constants_shoc,
        )
        self.quantity_factory.add_data_dimensions(
            {"number_of_properties": int(config.NUP)}
        )

        compute_diagnostics = self.stencil_factory.from_dims_halo(
            func=compute_edmf_diagnostics,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )
        mask_and_flip_plumes = self.stencil_factory.from_dims_halo(
            func=mask_and_flip_edmf_plumes,
            compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        )

        def make_quantity(name, dims):
            quantity = QuantityFactory.zeros(
                self.quantity_factory,
                dims=dims,
                units="n/a",
            )
            safe_assign_array(quantity.view[:], inputs[name])
            return quantity

        interface_dims = [I_DIM, J_DIM, K_INTERFACE_DIM]
        plume_dims = [*interface_dims, "number_of_properties"]
        full_level_dims = [I_DIM, J_DIM, K_DIM]
        column_dims = [I_DIM, J_DIM]

        s_buoyf = make_quantity("s_buoyf", full_level_dims)
        wthv = make_quantity("wthv", column_dims)
        tmp_solver = make_quantity("tmp_solver", column_dims)
        ztop = make_quantity("ztop", column_dims)
        phis = make_quantity("phis", column_dims)
        s_aw2 = make_quantity("s_aw2", interface_dims)
        s_aw3 = make_quantity("s_aw3", interface_dims)
        s_ahlqt = make_quantity("s_ahlqt", interface_dims)
        moist_a = make_quantity("moist_a", interface_dims)
        s_aqt3 = make_quantity("s_aqt3", interface_dims)
        s_ahl3 = make_quantity("s_ahl3", interface_dims)
        nup2 = QuantityFactory.zeros(
            self.quantity_factory,
            dims=[I_DIM, J_DIM],
            units="n/a",
            dtype=Int,
        )
        safe_assign_array(nup2.view[:, :], inputs["nup2"])
        UPA = make_quantity("UPA", plume_dims)
        UPW = make_quantity("UPW", plume_dims)
        UPTHL = make_quantity("UPTHL", plume_dims)
        UPQT = make_quantity("UPQT", plume_dims)

        buoyf = QuantityFactory.zeros(
            self.quantity_factory, dims=full_level_dims, units="n/a"
        )
        mfw2 = QuantityFactory.zeros(
            self.quantity_factory, dims=full_level_dims, units="n/a"
        )
        mfw3 = QuantityFactory.zeros(
            self.quantity_factory, dims=full_level_dims, units="n/a"
        )
        mfhlqt = QuantityFactory.zeros(
            self.quantity_factory, dims=full_level_dims, units="n/a"
        )
        mfqt3 = QuantityFactory.zeros(
            self.quantity_factory, dims=full_level_dims, units="n/a"
        )
        mfhl3 = QuantityFactory.zeros(
            self.quantity_factory, dims=full_level_dims, units="n/a"
        )
        EDMF_PLUMES_W = QuantityFactory.zeros(
            self.quantity_factory, dims=plume_dims, units="n/a"
        )
        EDMF_PLUMES_THL = QuantityFactory.zeros(
            self.quantity_factory, dims=plume_dims, units="n/a"
        )
        EDMF_PLUMES_QT = QuantityFactory.zeros(
            self.quantity_factory, dims=plume_dims, units="n/a"
        )

        compute_diagnostics(
            s_buoyf=s_buoyf,
            s_aw2=s_aw2,
            s_aw3=s_aw3,
            s_ahlqt=s_ahlqt,
            moist_a=moist_a,
            s_aqt3=s_aqt3,
            s_ahl3=s_ahl3,
            buoyf=buoyf,
            mfw2=mfw2,
            mfw3=mfw3,
            mfhlqt=mfhlqt,
            mfqt3=mfqt3,
            mfhl3=mfhl3,
            wthv=wthv,
            tmp_solver=tmp_solver,
            ztop=ztop,
            phis=phis,
        )
        mask_and_flip_plumes(
            nup2=nup2,
            UPA=UPA,
            UPW=UPW,
            UPTHL=UPTHL,
            UPQT=UPQT,
            # EDMF_PLUMES_W=EDMF_PLUMES_W,
            # EDMF_PLUMES_THL=EDMF_PLUMES_THL,
            # EDMF_PLUMES_QT=EDMF_PLUMES_QT,
            wthv=wthv,
            tmp_solver=tmp_solver,
            ztop=ztop,
            phis=phis,
        )

        return {
            "buoyf": buoyf.view[:],
            "mfw2": mfw2.view[:],
            "mfw3": mfw3.view[:],
            "mfhlqt": mfhlqt.view[:],
            "mfqt3": mfqt3.view[:],
            "mfhl3": mfhl3.view[:],
            "UPW": UPW.view[:],
            "UPTHL": UPTHL.view[:],
            "UPQT": UPQT.view[:],
            # "EDMF_PLUMES_W": EDMF_PLUMES_W.view[:],
            # "EDMF_PLUMES_THL": EDMF_PLUMES_THL.view[:],
            # "EDMF_PLUMES_QT": EDMF_PLUMES_QT.view[:],
        }
