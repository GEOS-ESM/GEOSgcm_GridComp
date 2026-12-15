from f90nml import Namelist
from ndsl import QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.utils import safe_assign_array

from pyTurbulence.SHOCMF.edmf import adjust_solver_tendencies


class TranslateAdjustSolverTendencies(TranslateFortranData2Py):
    """Translate test for the AdjustSolverTendencies savepoint."""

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
            "dmi": {},
            "YS": {},
            "YQV": {},
            "YQL": {},
            "YQI": {},
            "YU": {},
            "YV": {},
        }

        self.out_vars = {
            "YS": self.grid.compute_dict(),
            "YQV": self.grid.compute_dict(),
            "YQL": self.grid.compute_dict(),
            "YQI": self.grid.compute_dict(),
            "YU": self.grid.compute_dict(),
            "YV": self.grid.compute_dict(),
        }

    def extra_data_load(self, data_loader: DataLoader):
        pass

    def compute(self, inputs):
        _adjust_solver_tendencies = self.stencil_factory.from_dims_halo(
            func=adjust_solver_tendencies,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        level_dims = [I_DIM, J_DIM, K_DIM]
        fields = {}
        for name in ("dmi", "YS", "YQV", "YQL", "YQI", "YU", "YV"):
            field = QuantityFactory.zeros(
                self.quantity_factory,
                dims=level_dims,
                units="n/a",
            )
            safe_assign_array(field.view[:], inputs[name])
            fields[name] = field

        _adjust_solver_tendencies(**fields)

        return {
            name: fields[name].view[:]
            for name in ("YS", "YQV", "YQL", "YQI", "YU", "YV")
        }
