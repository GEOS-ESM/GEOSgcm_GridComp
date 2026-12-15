from f90nml import Namelist
from ndsl import QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.utils import safe_assign_array

from pyTurbulence.SHOCMF.config import SHOCMFConfiguration
from pyTurbulence.SHOCMF.edmf import compute_explicit_state_update


class TranslateComputeExplicitSolverTendencies(TranslateFortranData2Py):
    """Translate test for the ComputeExplicitSolverTendencies savepoint."""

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
            "pw3": {},
            "rhoe3": {},
            "aws3": {},
            "awqv3": {},
            "awql3": {},
            "awqi3": {},
            "awu3": {},
            "awv3": {},
        }

        self.out_vars = {
            "dmi": self.grid.compute_dict(),
            "YS": self.grid.compute_dict(),
            "YQV": self.grid.compute_dict(),
            "YQL": self.grid.compute_dict(),
            "YQI": self.grid.compute_dict(),
            "YU": self.grid.compute_dict(),
            "YV": self.grid.compute_dict(),
        }

    def extra_data_load(self, data_loader: DataLoader):
        self.constants_edmf = data_loader.load("EDMF-constants")
        self.constants_shoc = data_loader.load("SHOCMF-constants")

    def compute(self, inputs):
        config = SHOCMFConfiguration(
            **self.constants_edmf,
            **self.constants_shoc,
        )

        _compute_explicit_state_update = self.stencil_factory.from_dims_halo(
            func=compute_explicit_state_update,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"dt": config.dt},
        )

        interface_dims = [I_DIM, J_DIM, K_INTERFACE_DIM]
        level_dims = [I_DIM, J_DIM, K_DIM]

        def make_quantity(name, dims):
            quantity = QuantityFactory.zeros(
                self.quantity_factory,
                dims=dims,
                units="n/a",
            )
            safe_assign_array(quantity.view[:], inputs[name])
            return quantity

        flux_inputs = {
            name: make_quantity(name, interface_dims)
            for name in (
                "pw3",
                "rhoe3",
                "aws3",
                "awqv3",
                "awql3",
                "awqi3",
                "awu3",
                "awv3",
            )
        }
        outputs = {
            name: QuantityFactory.zeros(
                self.quantity_factory,
                dims=level_dims,
                units="n/a",
            )
            for name in ("dmi", "YS", "YQV", "YQL", "YQI", "YU", "YV")
        }

        _compute_explicit_state_update(
            **flux_inputs,
            **outputs,
        )

        return {name: output.view[:] for name, output in outputs.items()}
