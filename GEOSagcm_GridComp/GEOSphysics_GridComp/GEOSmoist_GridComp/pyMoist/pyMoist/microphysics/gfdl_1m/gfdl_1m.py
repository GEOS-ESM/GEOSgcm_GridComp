from ndsl import NDSLRuntime, QuantityFactory, StencilFactory

from pyMoist.microphysics.gfdl_1m.config import GFDL1MConfig
from pyMoist.microphysics.gfdl_1m.diagnostics import GFDL1MDiagnostics
from pyMoist.microphysics.gfdl_1m.locals import GFDL1MLocals
from pyMoist.microphysics.gfdl_1m.macrophysics import GFDL1MMacrophysics
from pyMoist.microphysics.gfdl_1m.microphysics import GFDL1MMicrophysics
from pyMoist.microphysics.gfdl_1m.preprocessing import GFDL1MPreprocessing
from pyMoist.microphysics.gfdl_1m.state import GFDL1MState
from pyMoist.saturation_tables import get_saturation_vapor_pressure_table


class GFDL1M(NDSLRuntime):
    """Coordinate the four stages of a GFDL 1M microphysics timestep.

    Each call prepares derived fields, applies macrophysics and cloud microphysics,
    then computes diagnostics. See subclasses for more details on each stage.
    """

    def __init__(
        self,
        stencil_factory: StencilFactory,
        quantity_factory: QuantityFactory,
        config: GFDL1MConfig,
        state: GFDL1MState,
    ):
        super().__init__(stencil_factory)

        saturation_tables = get_saturation_vapor_pressure_table(stencil_factory)
        self._state = state
        self._locals = GFDL1MLocals.empty(quantity_factory)

        self._preprocessing = GFDL1MPreprocessing(
            stencil_factory=stencil_factory,
            quantity_factory=quantity_factory,
            config=config,
            saturation_tables=saturation_tables,
            state=state,
            locals=self._locals,
        )
        self._macrophysics = GFDL1MMacrophysics(
            stencil_factory=stencil_factory,
            quantity_factory=quantity_factory,
            config=config,
            saturation_tables=saturation_tables,
            lid_level=self._preprocessing.lid_level,
            state=state,
            locals=self._locals,
        )
        self._microphysics = GFDL1MMicrophysics(
            stencil_factory=stencil_factory,
            quantity_factory=quantity_factory,
            config=config,
            state=state,
            locals=self._locals,
            lid_level=self._preprocessing.lid_level,
        )
        self._diagnostics = GFDL1MDiagnostics(
            stencil_factory=stencil_factory,
            quantity_factory=quantity_factory,
            config=config,
            state=state,
            locals=self._locals,
        )

    def __call__(self):
        self._preprocessing()
        self._macrophysics()
        self._microphysics()
        self._diagnostics()
