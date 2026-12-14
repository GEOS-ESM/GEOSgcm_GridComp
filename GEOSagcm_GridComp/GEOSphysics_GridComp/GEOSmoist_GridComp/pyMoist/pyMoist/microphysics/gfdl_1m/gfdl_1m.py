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
    ):
        super().__init__(stencil_factory)

        saturation_tables = get_saturation_vapor_pressure_table(stencil_factory)
        self._locals = GFDL1MLocals.make_locals(quantity_factory)

        self._preprocessing = GFDL1MPreprocessing(
            stencil_factory=stencil_factory,
            quantity_factory=quantity_factory,
            config=config,
            saturation_tables=saturation_tables,
        )
        self._macrophysics = GFDL1MMacrophysics(
            stencil_factory=stencil_factory,
            quantity_factory=quantity_factory,
            config=config,
            saturation_tables=saturation_tables,
            lid_level=self._preprocessing.lid_level,
        )
        self._microphysics = GFDL1MMicrophysics(
            stencil_factory=stencil_factory,
            quantity_factory=quantity_factory,
            config=config,
            lid_level=self._preprocessing.lid_level,
        )
        self._diagnostics = GFDL1MDiagnostics(
            stencil_factory=stencil_factory,
            quantity_factory=quantity_factory,
            config=config,
        )

    def __call__(
        self,
        state: GFDL1MState,
    ):
        self._preprocessing(
            state=state,
            dp=self._locals.dp,
            dsaturation_specific_humidity=self._locals.dsaturation_specific_humidity,
            edge_height_above_surface=self._locals.edge_height_above_surface,
            layer_height_above_surface=self._locals.layer_height_above_surface,
            layer_thickness=self._locals.layer_thickness,
            lcl_level=self._locals.lcl_level,
            mass=self._locals.mass,
            mass_inverse=self._locals.mass_inverse,
            p_interface_mb=self._locals.p_interface_mb,
            p_mb=self._locals.p_mb,
            reflectivity=self._locals.reflectivity,
            saturation_specific_humidity=self._locals.saturation_specific_humidity,
            saturation_specific_humidity_ice=self._locals.saturation_specific_humidity_ice,
            saturation_specific_humidity_liquid=self._locals.saturation_specific_humidity_liquid,
            u_unmodified=self._locals.u_unmodified,
            v_unmodified=self._locals.v_unmodified,
        )
        self._macrophysics(
            state=state,
            layer_height_above_surface=self._locals.layer_height_above_surface,
            mass=self._locals.mass,
            p_mb=self._locals.p_mb,
            saturation_specific_humidity_ice=self._locals.saturation_specific_humidity_ice,
            saturation_specific_humidity_liquid=self._locals.saturation_specific_humidity_liquid,
        )
        self._microphysics(
            state=state,
            dummy_field_no_read_no_write=self._locals._dummy_field_no_read_no_write,
            dcloud_fraction_dt=self._locals.dcloud_fraction_dt,
            dp=self._locals.dp,
            layer_thickness=self._locals.layer_thickness,
            layer_thickness_negative=self._locals.layer_thickness_negative,
            mass=self._locals.mass,
            p_mb=self._locals.p_mb,
            reflectivity=self._locals.reflectivity,
            temporary_3d=self._locals.temporary_3d,
        )
        self._diagnostics(
            state=state,
            edge_height_above_surface=self._locals.edge_height_above_surface,
            layer_thickness=self._locals.layer_thickness,
            mass=self._locals.mass,
            p_mb=self._locals.p_mb,
            reflectivity=self._locals.reflectivity,
            temporary_3d=self._locals.temporary_3d,
            temporary_3d_2=self._locals.temporary_3d_2,
            u_unmodified=self._locals.u_unmodified,
            v_unmodified=self._locals.v_unmodified,
        )
