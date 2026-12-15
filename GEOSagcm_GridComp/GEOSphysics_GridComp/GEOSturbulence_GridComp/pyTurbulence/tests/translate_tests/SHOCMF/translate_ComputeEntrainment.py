from f90nml import Namelist
from ndsl import QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.dsl.typing import Int
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.utils import safe_assign_array

from pyTurbulence.SHOCMF.edmf import compute_entrainment
from pyTurbulence.SHOCMF.types import THE_SEED_SIZE


class TranslateComputeEntrainment(TranslateFortranData2Py):
    """Translate test for the ComputeEntrainment savepoint."""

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
            "L0": {},
            "nup2": {},
            "zw": {},
            "thl": {},
            "wthv": {},
            "tmp_solver": {},
            "phis": {},
            "ztop": {},
        }

        self.out_vars = {
            "ENT": self.grid.compute_dict(),
            "ENTf": self.grid.compute_dict(),
        }

    def extra_data_load(self, data_loader: DataLoader):
        self.constants_edmf = data_loader.load("EDMF-constants")
        # The Poisson routine is deferred, so use Fortran's sampled counts.
        self.poisson_counts = data_loader.load("ComputeEntrainment-Out")["ENTi"]

    def compute(self, inputs):
        if self.constants_edmf["ENTRAIN"] == 1:
            raise NotImplementedError(
                "ENTRAIN == 1 has not been ported yet."
            )

        number_of_properties = int(self.constants_edmf["NUP"])
        self.quantity_factory.add_data_dimensions(
            {
                "number_of_properties": number_of_properties,
                "the_seed_size": THE_SEED_SIZE,
            }
        )

        _compute_entrainment = self.stencil_factory.from_dims_halo(
            func=compute_entrainment,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "ENTRAIN": self.constants_edmf["ENTRAIN"],
                "STOCHFRAC": self.constants_edmf["STOCHFRAC"],
                "ENT0": self.constants_edmf["ENT0"],
            },
        )

        interface_dims = [I_DIM, J_DIM, K_INTERFACE_DIM]
        level_dims = [I_DIM, J_DIM, K_DIM]
        column_dims = [I_DIM, J_DIM]
        plume_dims = [*level_dims, "number_of_properties"]

        L0 = QuantityFactory.zeros(
            self.quantity_factory,
            dims=[I_DIM, J_DIM],
            units="n/a",
        )
        safe_assign_array(L0.view[:], inputs["L0"])

        nup2 = QuantityFactory.zeros(
            self.quantity_factory,
            dims=[I_DIM, J_DIM],
            units="n/a",
            dtype=Int,
        )
        safe_assign_array(nup2.view[:], inputs["nup2"])

        zw = QuantityFactory.zeros(
            self.quantity_factory,
            dims=interface_dims,
            units="n/a",
        )
        safe_assign_array(zw.view[:], inputs["zw"])

        thl = QuantityFactory.zeros(
            self.quantity_factory,
            dims=level_dims,
            units="n/a",
        )
        safe_assign_array(thl.view[:], inputs["thl"])

        wthv = QuantityFactory.zeros(
            self.quantity_factory,
            dims=column_dims,
            units="n/a",
        )
        safe_assign_array(wthv.view[:], inputs["wthv"])

        tmp_solver = QuantityFactory.zeros(
            self.quantity_factory,
            dims=column_dims,
            units="n/a",
        )
        safe_assign_array(tmp_solver.view[:], inputs["tmp_solver"])

        phis = QuantityFactory.zeros(
            self.quantity_factory,
            dims=column_dims,
            units="n/a",
        )
        safe_assign_array(phis.view[:], inputs["phis"])

        ztop = QuantityFactory.zeros(
            self.quantity_factory,
            dims=column_dims,
            units="n/a",
        )
        safe_assign_array(ztop.view[:], inputs["ztop"])

        the_seed = QuantityFactory.zeros(
            self.quantity_factory,
            dims=[I_DIM, J_DIM, "the_seed_size"],
            units="n/a",
            dtype=Int,
        )

        ENTi = QuantityFactory.zeros(
            self.quantity_factory,
            dims=plume_dims,
            units="n/a",
            dtype=Int,
        )
        safe_assign_array(ENTi.view[:], self.poisson_counts)

        ENTf = QuantityFactory.zeros(
            self.quantity_factory,
            dims=plume_dims,
            units="n/a",
        )
        ENT = QuantityFactory.zeros(
            self.quantity_factory,
            dims=plume_dims,
            units="n/a",
        )

        _compute_entrainment(
            nup2=nup2,
            L0=L0,
            zw=zw,
            thl=thl,
            wthv=wthv,
            tmp_solver=tmp_solver,
            phis=phis,
            ztop=ztop,
            the_seed=the_seed,
            ENTi=ENTi,
            ENTf=ENTf,
            ENT=ENT,
        )

        return {
            "ENT": ENT.view[:],
            "ENTf": ENTf.view[:],
        }
