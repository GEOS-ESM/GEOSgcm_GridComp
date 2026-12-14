from f90nml import Namelist
from ndsl import QuantityFactory, StencilFactory
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.utils import safe_assign_array
from ndsl.dsl.typing import Int

from pyTurbulence.SHOCMF.edmf import flip_outputs
from pyTurbulence.SHOCMF.config import SHOCMFConfiguration
from pyMoist.saturation_tables import GlobalTable_saturation_tables, get_saturation_vapor_pressure_table


class TranslateFlipOutputs(TranslateFortranData2Py):
    def __init__(
        self,
        grid,
        namelist: Namelist,
        stencil_factory: StencilFactory,
    ):
        super().__init__(grid, stencil_factory)
        self.stencil_factory = stencil_factory
        self.quantity_factory = grid.quantity_factory

        # Inputs
        self.in_vars["data_vars"] = {
            "dry_a": {},
            "moist_a": {},
        }

        # Outputs
        self.out_vars = {
            "dry_a3": self.grid.compute_dict(),
            "moist_a3": self.grid.compute_dict(),
        }

    def extra_data_load(self, data_loader: DataLoader):
        self.constants_edmf = data_loader.load("EDMF-constants")
        self.constants_shoc = data_loader.load("SHOCMF-constants")

    def compute(self, inputs):
        config = SHOCMFConfiguration(
            **self.constants_edmf,
            **self.constants_shoc
        )

        self.quantity_factory.add_data_dimensions(
            {
                "number_of_properties": int(config.NUP),
            }
        )

        _flip_outputs = self.stencil_factory.from_dims_halo(
            func=flip_outputs,
            compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        )

        # Inputs
        dry_a = QuantityFactory.zeros(
            self.quantity_factory,
            dims=[
                I_DIM,
                J_DIM,
                K_INTERFACE_DIM,
            ],
            units="n/a",
        )
        safe_assign_array(dry_a.view[:], inputs["dry_a"])

        moist_a = QuantityFactory.zeros(
            self.quantity_factory,
            dims=[
                I_DIM,
                J_DIM,
                K_INTERFACE_DIM,
            ],
            units="n/a",
        )
        safe_assign_array(moist_a.view[:], inputs["moist_a"])

        dry_a3 = QuantityFactory.zeros(
                    self.quantity_factory,
                    dims=[
                        I_DIM,
                        J_DIM,
                        K_INTERFACE_DIM,
                    ],
                    units="n/a",
                )

        moist_a3 = QuantityFactory.zeros(
                            self.quantity_factory,
                            dims=[
                                I_DIM,
                                J_DIM,
                                K_INTERFACE_DIM,
                            ],
                            units="n/a",
                        )


        _flip_outputs(
            dry_a=dry_a,
            moist_a=moist_a,
            dry_a3=dry_a3,
            moist_a3=moist_a3,
        )

        return {
            "dry_a3": dry_a3.view[:],
            "moist_a3": moist_a3.view[:],

        }