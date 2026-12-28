from MAPL_PythonBridge import UserCode, get_MAPLPy
from MAPL_PythonBridge.types import CVoidPointer
from mpi4py import MPI
from ndsl.dsl.typing import Float, Int
from pyMoist.fortran import get_NDSL_physics
from pyMoist.fortran.build_helper import StencilBackendCompilerOverride
from pyMoist.fortran.cuda_profiler import TimedCUDAProfiler
from pyMoist.fortran.managed_state import MAPLManagedState
from pyMoist.fortran.memory_factory import MAPLMemoryRepository
from pyTurbulence.SHOCMF.shoc import RUN_SHOC, SHOCMFConfiguration
from pyTurbulence.SHOCMF.state import SHOCMFState


class SHOCGEOSInterface(UserCode):
    def __init__(self, name: str) -> None:
        # these must be defined during the first run call because they require the number of convection tracers
        self.config = None
        self._managed_state = None
        self._shoc = None
        self._first_run = True

    def init(self, mapl_state, import_state, export_state) -> None:
        # Make sure we have our NDSL stack setup
        if not self._first_run:
            return
        self._first_run = False

        MAPLPy = get_MAPLPy()
        ndsl_stack = get_NDSL_physics(mapl_state)
        self.config = SHOCMFConfiguration(
            DTN=MAPLPy.get_resource("DSL__SHOC_DT:", mapl_state, default=Float(0)),
            PRNUMBER=MAPLPy.get_resource("TURBULENCE_SHC_PRNUM:", mapl_state, default=Float(-0.9)),
            BUOYOPT=MAPLPy.get_resource("TURBULENCE_SHC_BUOY_OPTION:", mapl_state, default=Int(2)),
            LENOPT=MAPLPy.get_resource("TURBULENCE_SHC_LENOPT:", mapl_state, default=Int(3)),
            LENFAC1=MAPLPy.get_resource("TURBULENCE_SHC_LENFAC1:", mapl_state, default=Float(5.0)),
            LENFAC2=MAPLPy.get_resource("TURBULENCE_SHC_LENFAC2:", mapl_state, default=Float(2.0)),
            LENFAC3=MAPLPy.get_resource("TURBULENCE_SHC_LENFAC3:", mapl_state, default=Float(0.5)),
            CEFAC=MAPLPy.get_resource("TURBULENCE_SHC_CEFAC:", mapl_state, default=Float(1.0)),
            CESFAC=MAPLPy.get_resource("TURBULENCE_SHC_CESFAC:", mapl_state, default=Float(4.0)),
            CK=MAPLPy.get_resource("TURBULENCE_SHC_CK:", mapl_state, default=Float(0.1)),
            SHOC_LAMBDA=MAPLPy.get_resource("TURBULENCE_SHC_LAMBDA:", mapl_state, default=Float(0.25)),
        )

    def run(self, mapl_state, import_state, export_state) -> None:
        raise RuntimeError("SHOC requires pyTurbulence integration requires `run_with_internal`")

    def run_with_internal(
        self,
        mapl_state: CVoidPointer,
        import_state: CVoidPointer,
        export_state: CVoidPointer,
        internal_state: CVoidPointer,
    ) -> None:
        ndsl_stack = get_NDSL_physics(mapl_state)
        import_repository = MAPLMemoryRepository(import_state, ndsl_stack.quantity_factory)
        export_repository = MAPLMemoryRepository(export_state, ndsl_stack.quantity_factory)
        internal_repository = MAPLMemoryRepository(internal_state, ndsl_stack.quantity_factory)

        if self._managed_state is None:
            assert self.config
            # Initialize NDSL state
            self._managed_state = MAPLManagedState(
                SHOCMFState.empty(
                    ndsl_stack.quantity_factory,
                    data_dimensions=ndsl_stack.quantity_factory.sizer.data_dimensions,
                ),
                ndsl_stack.interface_type,
            )

        assert self._managed_state  # type: ignore[unreachable]
        self._managed_state.register_2D("shoc.sensible_heat_flux", "SH", import_repository)
        self._managed_state.register_2D(
            "shoc.monin_obukhov_length", "LOBUKHOV", export_repository, alloc=True
        )  # alloc=True only if DO_SHOC/=0
        self._managed_state.register_K_interface("shoc.p_interface", "PLE", import_repository)
        self._managed_state.register_K_interface("shoc.z_interface", "ZLE", import_repository)
        self._managed_state.register("shoc.u", "U", import_repository)
        self._managed_state.register("shoc.v", "V", import_repository)
        self._managed_state.register("shoc.omega", "OMEGA", import_repository)
        self._managed_state.register("shoc.t", "T", import_repository)
        self._managed_state.register("shoc.vapor", "QV", import_repository)
        self._managed_state.register("shoc.frozen_condensate", "QITOT", import_repository)
        self._managed_state.register("shoc.suspended_snow", "QSTOT", import_repository)
        self._managed_state.register("shoc.suspended_graupel", "QGTOT", import_repository)
        self._managed_state.register("shoc.liquid_condensate", "QLTOT", import_repository)
        self._managed_state.register("shoc.suspended_rain", "QRTOT", import_repository)
        self._managed_state.register("shoc.buoyancy_flux", "WTHV2", import_repository)
        self._managed_state.register("shoc.cloud_fraction", "FCLD", import_repository)
        self._managed_state.register(
            "shoc.updraft_buoyancy_flux", "DSL__BUOYF", internal_repository, alloc=True
        )
        self._managed_state.register_K_interface(
            "shoc.mass_flux_vertical_velocity_on_edges", "DSL__MFTKE", internal_repository, alloc=True
        )
        self._managed_state.register_2D(
            "shoc.dry_mass_flux_depth", "DSL__DRYCBLH", internal_repository, alloc=True
        )

        self._managed_state.register("shoc.turbulent_kinetic_energy", "TKESHOC", internal_repository)
        self._managed_state.register_K_interface("shoc.turbulent_diffusivity", "TKH", internal_repository)
        self._managed_state.register_K_interface(
            "shoc.total_scalar_diffusivity", "KH", export_repository, alloc=True
        )
        self._managed_state.register_K_interface(
            "shoc.momentum_diffusivity", "KM", export_repository, alloc=True
        )
        self._managed_state.register_K_interface("shoc.isotropy", "ISOTROPY", export_repository, alloc=True)
        self._managed_state.register("shoc.tke_dissipation", "TKEDISS", internal_repository)
        self._managed_state.register("shoc.tke_dissipation_x", "TKEDISS", export_repository)
        self._managed_state.register("shoc.tke_buoyancy_tendency", "TKEBUOY", export_repository)
        self._managed_state.register("shoc.tke_shear_production", "TKESHEAR", export_repository)
        self._managed_state.register("shoc.eddy_dissipation_length", "LSHOC", export_repository)
        self._managed_state.register("shoc.dissipation_length_term1", "LSHOC1", export_repository)
        self._managed_state.register("shoc.dissipation_length_term2", "LSHOC2", export_repository)
        self._managed_state.register("shoc.dissipation_length_term3", "LSHOC3", export_repository)
        self._managed_state.register(
            "shoc.brunt_vaisalla_frequency", "BRUNTSHOC", export_repository, alloc=True
        )  # alloc=True only if PDFSHAPE>=5
        self._managed_state.register_K_interface(
            "shoc.richardson_number", "RI", export_repository, alloc=True
        )
        self._managed_state.register_K_interface("shoc.prandtl_number", "SHOCPRNUM", export_repository)

        if self._shoc is None:
            # Build SHOC
            with StencilBackendCompilerOverride(
                MPI.COMM_WORLD,
                ndsl_stack.stencil_factory.config.dace_config,
            ):
                self._shoc = RUN_SHOC(ndsl_stack.stencil_factory, ndsl_stack.quantity_factory, self.config)

        with TimedCUDAProfiler("SHOC", {}):
            with TimedCUDAProfiler("SHOC - State copy", {}):
                self._managed_state.fortran_to_ndsl()

            with TimedCUDAProfiler("SHOC Numerics", {}):
                self._shoc(self._managed_state.ndsl_state.shoc)

            with TimedCUDAProfiler("SHOC - State copy-back", {}):
                self._managed_state.ndsl_to_fortran()

    def finalize(self, mapl_state, import_state, export_state) -> None:
        assert self._managed_state
        rank = MPI.COMM_WORLD.Get_rank()
        if rank == 0:
            self._managed_state.save_recorded()  # type: ignore[unreachable]


CODE = SHOCGEOSInterface("SHOC")
