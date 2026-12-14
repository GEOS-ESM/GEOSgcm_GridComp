from f90nml import Namelist
from ndsl import QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_INTERFACE_DIM
from ndsl.stencils.testing.savepoint import DataLoader
from ndsl.stencils.testing.translate import TranslateFortranData2Py
from ndsl.utils import safe_assign_array

from pyTurbulence.SHOCMF.edmf import flip_outputs_for_solver


class TranslateFlipOutputsForSolver(TranslateFortranData2Py):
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
            "wthv": {},
            "ztop": {},
            "phis": {},
            "tmp_solver": {},
            "s_aw": {},
            "s_aws": {},
            "s_awqv": {},
            "s_awql": {},
            "s_awqi": {},
            "s_awu": {},
            "s_awv": {},
            "s_awhl": {},
            "s_awqt": {},
            "dry_a": {},
            "moist_a": {},
            "ae3_in": {},
        }

        self.out_vars = {
            "aw3": self.grid.compute_dict(),
            "aws3": self.grid.compute_dict(),
            "awqv3": self.grid.compute_dict(),
            "awql3": self.grid.compute_dict(),
            "awqi3": self.grid.compute_dict(),
            "awu3": self.grid.compute_dict(),
            "awv3": self.grid.compute_dict(),
            "ae3": self.grid.compute_dict(),
            "mfwhl": self.grid.compute_dict(),
            "mfwqt": self.grid.compute_dict(),
            "s_awqv": self.grid.compute_dict(),
            "s_awql": self.grid.compute_dict(),
            "s_awqi": self.grid.compute_dict(),
        }

    def extra_data_load(self, data_loader: DataLoader):
        pass

    def compute(self, inputs):
        _flip_outputs_for_solver = self.stencil_factory.from_dims_halo(
            func=flip_outputs_for_solver,
            compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        )

        interface_dims = [I_DIM, J_DIM, K_INTERFACE_DIM]
        column_dims = [I_DIM, J_DIM]

        def make_input_quantity(name):
            quantity = QuantityFactory.zeros(
                self.quantity_factory,
                dims=interface_dims,
                units="n/a",
            )
            safe_assign_array(quantity.view[:], inputs[name])
            return quantity

        def make_2d_quantity(name):
                  quantity = QuantityFactory.zeros(
                      self.quantity_factory,
                      dims=column_dims,
                      units="n/a",
                  )
                  safe_assign_array(quantity.view[:], inputs[name])
                  return quantity


        s_aw = make_input_quantity("s_aw")
        s_aws = make_input_quantity("s_aws")
        s_awqv = make_input_quantity("s_awqv")
        s_awql = make_input_quantity("s_awql")
        s_awqi = make_input_quantity("s_awqi")
        s_awu = make_input_quantity("s_awu")
        s_awv = make_input_quantity("s_awv")
        s_awhl = make_input_quantity("s_awhl")
        s_awqt = make_input_quantity("s_awqt")
        dry_a = make_input_quantity("dry_a")
        moist_a = make_input_quantity("moist_a")
        wthv=make_2d_quantity("wthv")
        ztop=make_2d_quantity("ztop")
        phis=make_2d_quantity("phis")
        tmp_solver=make_2d_quantity("tmp_solver")

        def make_output_quantity():
            return QuantityFactory.zeros(
                self.quantity_factory,
                dims=interface_dims,
                units="n/a",
            )

        aw3 = make_output_quantity()
        aws3 = make_output_quantity()
        awqv3 = make_output_quantity()
        awql3 = make_output_quantity()
        awqi3 = make_output_quantity()
        awu3 = make_output_quantity()
        awv3 = make_output_quantity()
        mfwhl = make_output_quantity()
        mfwqt = make_output_quantity()
        ae3 = make_input_quantity("ae3_in")

        _flip_outputs_for_solver(
            wthv=wthv,
            ztop=ztop,
            phis=phis,
            tmp_solver=tmp_solver,
            s_aw=s_aw,
            s_aws=s_aws,
            s_awqv=s_awqv,
            s_awql=s_awql,
            s_awqi=s_awqi,
            s_awu=s_awu,
            s_awv=s_awv,
            s_awhl=s_awhl,
            s_awqt=s_awqt,
            dry_a=dry_a,
            moist_a=moist_a,
            aw3=aw3,
            aws3=aws3,
            awqv3=awqv3,
            awql3=awql3,
            awqi3=awqi3,
            awu3=awu3,
            awv3=awv3,
            ae3=ae3,
            mfwhl=mfwhl,
            mfwqt=mfwqt,
        )

        return {
            "aw3": aw3.view[:],
            "aws3": aws3.view[:],
            "awqv3": awqv3.view[:],
            "awql3": awql3.view[:],
            "awqi3": awqi3.view[:],
            "awu3": awu3.view[:],
            "awv3": awv3.view[:],
            "ae3": ae3.view[:],
            "mfwhl": mfwhl.view[:],
            "mfwqt": mfwqt.view[:],
            "s_awqv": s_awqv.view[:],
            "s_awql": s_awql.view[:],
            "s_awqi": s_awqi.view[:],
        }
