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
            gfdl_1m_dp=self._locals.dp,
            gfdl_1m_dsaturation_specific_humidity=self._locals.dsaturation_specific_humidity,
            gfdl_1m_edge_height_above_surface=self._locals.edge_height_above_surface,
            gfdl_1m_layer_height_above_surface=self._locals.layer_height_above_surface,
            gfdl_1m_layer_thickness=self._locals.layer_thickness,
            gfdl_1m_lcl_level=self._locals.lcl_level,
            gfdl_1m_mass=self._locals.mass,
            gfdl_1m_mass_inverse=self._locals.mass_inverse,
            gfdl_1m_p_interface_mb=self._locals.p_interface_mb,
            gfdl_1m_p_mb=self._locals.p_mb,
            gfdl_1m_reflectivity=self._locals.reflectivity,
            gfdl_1m_saturation_specific_humidity=self._locals.saturation_specific_humidity,
            gfdl_1m_saturation_specific_humidity_ice=self._locals.saturation_specific_humidity_ice,
            gfdl_1m_saturation_specific_humidity_liquid=self._locals.saturation_specific_humidity_liquid,
            gfdl_1m_u_unmodified=self._locals.u_unmodified,
            gfdl_1m_v_unmodified=self._locals.v_unmodified,
        )
        self._macrophysics(
            state=state,
            gfdl_1m_layer_height_above_surface=self._locals.layer_height_above_surface,
            gfdl_1m_mass=self._locals.mass,
            gfdl_1m_p_mb=self._locals.p_mb,
            gfdl_1m_saturation_specific_humidity_ice=self._locals.saturation_specific_humidity_ice,
            gfdl_1m_saturation_specific_humidity_liquid=self._locals.saturation_specific_humidity_liquid,
        )
        self._microphysics(
            state=state,
            gfdl_1m_dummy_field_no_read_no_write=self._locals._dummy_field_no_read_no_write,
            gfdl_1m_dcloud_fraction_dt=self._locals.dcloud_fraction_dt,
            gfdl_1m_dp=self._locals.dp,
            gfdl_1m_layer_thickness=self._locals.layer_thickness,
            gfdl_1m_layer_thickness_negative=self._locals.layer_thickness_negative,
            gfdl_1m_mass=self._locals.mass,
            gfdl_1m_p_mb=self._locals.p_mb,
            gfdl_1m_reflectivity=self._locals.reflectivity,
            gfdl_1m_temporary_3d=self._locals.temporary_3d,
        )
        self._diagnostics(
            state=state,
            gfdl_1m_edge_height_above_surface=self._locals.edge_height_above_surface,
            gfdl_1m_layer_thickness=self._locals.layer_thickness,
            gfdl_1m_mass=self._locals.mass,
            gfdl_1m_p_mb=self._locals.p_mb,
            gfdl_1m_reflectivity=self._locals.reflectivity,
            gfdl_1m_temporary_3d=self._locals.temporary_3d,
            gfdl_1m_temporary_3d_2=self._locals.temporary_3d_2,
            gfdl_1m_u_unmodified=self._locals.u_unmodified,
            gfdl_1m_v_unmodified=self._locals.v_unmodified,
        )
