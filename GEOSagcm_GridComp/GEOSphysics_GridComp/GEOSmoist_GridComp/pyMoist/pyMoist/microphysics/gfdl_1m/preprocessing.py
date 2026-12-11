import dataclasses

from ndsl import Local, LocalState, NDSLRuntime, Quantity, QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.dsl.gt4py import FORWARD, PARALLEL, computation, interval
from ndsl.dsl.typing import Float, FloatField, Int, IntFieldIJ
from ndsl.stencils.basic_operations import add, copy, set_value
from ndsl.stencils.basic_operations_2d import set_value_2d

from pyMoist.constants import MAPL_GRAV
from pyMoist.microphysics.gfdl_1m.config import GFDL1MConfig
from pyMoist.saturation_tables import (
    GlobalTable_saturation_tables,
    SaturationVaporPressureTable,
    saturation_specific_humidity,
    saturation_specific_humidity_frozen_surface,
    saturation_specific_humidity_liquid_surface,
)
from pyMoist.shared.cloud_processes import find_lcl_level
from pyMoist.state import CloudFraction, MixingRatio


def calculate_derived_states(
    p_interface: FloatField,
    p_interface_mb: FloatField,
    p_mb: FloatField,
    geopotential_height_interface: FloatField,
    edge_height_above_surface: FloatField,
    layer_height_above_surface: FloatField,
    layer_thickness: FloatField,
    dp: FloatField,
    mass: FloatField,
    mass_inverse: FloatField,
    t: FloatField,
    esx: GlobalTable_saturation_tables,
    sat: FloatField,
    dsat: FloatField,
    esw: GlobalTable_saturation_tables,
    lqu: Float,
    ese: GlobalTable_saturation_tables,
    frz: Float,
    sat_liquid: FloatField,
    sat_ice: FloatField,
    u: FloatField,
    u_unmodified: FloatField,
    v: FloatField,
    v_unmodified: FloatField,
):
    """Computes derived state fields required for the rest of the GFDL single moment
    microphysics module.

    Stencil MUST be built using K_INTERFACE_DIM to function properly

    Args:
        p_interface (FloatField)
        p_interface_mb (FloatField)
        p_mb (FloatField): Output field for pressure in millibars.
        geopotential_height_interface (FloatField)
        edge_height_above_surface (FloatField)
        layer_height_above_surface (FloatField): Output field for height above the surface.
        layer_thickness (FloatField): Output field for thickness.
        dp (FloatField): Output field for pressure thickness.
        mass (FloatField)
        mass_inverse (FloatField)
        t (FloatField): Input field for air temperature.
        esx (GlobalTable_saturation_tables)
        sat (FloatField)
        dsat (FloatField): Output field for tendency of sat.
        esw (GlobalTable_saturation_tables)
        lqu (Float)
        ese (GlobalTable_saturation_tables)
        frz (Float)
        sat_liquid (FloatField)
        sat_ice (FloatField)
        u (FloatField): Input field for zonal wind.
        u_unmodified (FloatField)
        v (FloatField): Input field for meridional wind.
        v_unmodified (FloatField)
    """
    from __externals__ import k_end

    with computation(PARALLEL), interval(...):
        p_interface_mb = p_interface * 0.01
        edge_height_above_surface = geopotential_height_interface - geopotential_height_interface.at(K=k_end)

    with computation(PARALLEL), interval(0, -1):
        p_mb = 0.5 * (p_interface_mb + p_interface_mb[0, 0, 1])
        layer_height_above_surface = 0.5 * (edge_height_above_surface + edge_height_above_surface[0, 0, 1])
        layer_thickness = edge_height_above_surface - edge_height_above_surface[0, 0, 1]
        dp = p_interface[0, 0, 1] - p_interface
        mass = dp / MAPL_GRAV
        mass_inverse = 1 / mass
        sat, dsat = saturation_specific_humidity(t=t, p=p_mb * 100.0, esx=esx)
        sat_liquid, _ = saturation_specific_humidity_liquid_surface(esw, lqu, t, p_mb * 100.0)
        sat_ice, _ = saturation_specific_humidity_frozen_surface(ese, frz, t, p_mb * 100.0)
        sat, dsat = saturation_specific_humidity(t=t, p=p_mb * 100.0, esx=esx)
        u_unmodified = u
        v_unmodified = v


def set_value_2d_int(field: IntFieldIJ, value: Int) -> None:
    """Sets every element of a field to a single value.

    Args:
        field (IntFieldIJ)
        value (Int): Input value. value of Int type
    """
    with computation(FORWARD), interval(0, 1):
        field = value


def update_precipitation(
    mixing_ratio: FloatField,
    shallow_convection_values: FloatField,
):
    """Update precipitate mixing ratio

    Args:
        mixing_ratio (FloatField)
        shallow_convection_values (FloatField)
    """
    from __externals__ import DT

    with computation(PARALLEL), interval(...):
        mixing_ratio = mixing_ratio + shallow_convection_values * DT


@dataclasses.dataclass
class GFDL1MSetupLocals(LocalState):
    """Temporary workspace used while deriving GFDL 1M input fields."""

    temporary_3d: Local = dataclasses.field(
        metadata={
            "name": "temporary_3d",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "?",
            "dtype": Float,
        }
    )


class GFDL1MPreprocessing(NDSLRuntime):
    """Prepare derived fields and initialize outputs used by the GFDL 1M stages.

    Each call derives pressure, height, mass, saturation quantities, and the LCL;
    initializes selected precipitation and macrophysics-tendency fields; and adds
    shallow-convection precipitation when it is available.
    """

    def __init__(
        self,
        stencil_factory: StencilFactory,
        quantity_factory: QuantityFactory,
        config: GFDL1MConfig,
        saturation_tables: SaturationVaporPressureTable,
    ):
        """Initialize the GFDL1M microphysics setup class

        Args:
            stencil_factory (StencilFactory)
            quantity_factory (QuantityFactory)
            config (GFDL1MConfig)
            saturation_tables (SaturationVaporPressureTable)
        """
        # init NDSLRuntime
        super().__init__(stencil_factory)

        # make saturation tables visible at runtime
        self._saturation_tables = saturation_tables
        # NOTE: This is an orchestration workaround. Direct call to `self._saturation_tables.X`
        # fails closure capture for argument reconstruction at call time.
        self._esx = self._saturation_tables.esx
        self._esw = self._saturation_tables.esw
        self._lqu = self._saturation_tables.lqu
        self._ese = self._saturation_tables.ese
        self._frz = self._saturation_tables.frz

        # make config and fields visible at runtime
        self.config = config

        # # if GFDL_MP_KLID is non-negative (default value is -999), macrophysics will be restricted to start at that vertical level
        self.lid_level = max(0, int(config.GFDL_MP_KLID))

        # initialize class specific locals
        self._locals = GFDL1MSetupLocals.make_locals(quantity_factory)

        # construct stencils
        self._add = stencil_factory.from_dims_halo(
            func=add,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._calculate_derived_states = stencil_factory.from_dims_halo(
            func=calculate_derived_states,
            compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        )

        self._copy = stencil_factory.from_dims_halo(
            func=copy,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._find_lcl_level = stencil_factory.from_dims_halo(
            func=find_lcl_level,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._set_value = stencil_factory.from_dims_halo(
            func=set_value,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._set_value_2d = stencil_factory.from_dims_halo(
            func=set_value_2d,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._set_value_2d_int = stencil_factory.from_dims_halo(
            func=set_value_2d_int,
            compute_dims=[I_DIM, J_DIM, K_DIM],
        )

        self._update_precipitation = stencil_factory.from_dims_halo(
            func=update_precipitation,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={
                "DT": config.DT,
            },
        )

    def __call__(
        self,
        atmos_p_interface: Quantity,
        atmos_t: Quantity,
        atmos_u: Quantity,
        atmos_v: Quantity,
        atmos_z_interface: Quantity,
        cloud_cloud_ice_sublimation: Quantity,
        cloud_cloud_liquid_evaporation: Quantity,
        cloud_hydrostatic_pdf_iterations: Quantity,
        cloud_relative_humidity_after_pdf: Quantity,
        cloud_fraction: CloudFraction,
        convection_shallow_convection_rain: Quantity | None,
        convection_shallow_convection_snow: Quantity | None,
        mixing_ratio: MixingRatio,
        precipitation_at_surface_anvil_precipitation: Quantity,
        precipitation_at_surface_anvil_snow: Quantity,
        precipitation_at_surface_deep_convective_precipitation: Quantity,
        precipitation_at_surface_deep_convective_snow: Quantity,
        precipitation_at_surface_shallow_convective_precipitation: Quantity,
        precipitation_at_surface_shallow_convective_snow: Quantity,
        tendencies_dcloud_fraction_dt_macro: Quantity,
        tendencies_dgraupel_dt_macro: Quantity,
        tendencies_dice_dt_macro: Quantity,
        tendencies_dliquid_dt_macro: Quantity,
        tendencies_drain_dt_macro: Quantity,
        tendencies_dsnow_dt_macro: Quantity,
        tendencies_dt_dt_macro: Quantity,
        tendencies_du_dt_macro: Quantity,
        tendencies_dv_dt_macro: Quantity,
        tendencies_dvapor_dt_macro: Quantity,
        gfdl_1m_dp: Quantity,
        gfdl_1m_dsaturation_specific_humidity: Quantity,
        gfdl_1m_edge_height_above_surface: Quantity,
        gfdl_1m_layer_height_above_surface: Quantity,
        gfdl_1m_layer_thickness: Quantity,
        gfdl_1m_lcl_level: Quantity,
        gfdl_1m_mass: Quantity,
        gfdl_1m_mass_inverse: Quantity,
        gfdl_1m_p_interface_mb: Quantity,
        gfdl_1m_p_mb: Quantity,
        gfdl_1m_reflectivity: Quantity,
        gfdl_1m_saturation_specific_humidity: Quantity,
        gfdl_1m_saturation_specific_humidity_ice: Quantity,
        gfdl_1m_saturation_specific_humidity_liquid: Quantity,
        gfdl_1m_u_unmodified: Quantity,
        gfdl_1m_v_unmodified: Quantity,
    ):
        """Setup the GFDL1M microphysics module"""
        # Initialize reflectivity
        self._set_value(
            field=gfdl_1m_reflectivity,
            value=Float(-30.0),
        )

        self._calculate_derived_states(
            p_interface=atmos_p_interface,
            p_interface_mb=gfdl_1m_p_interface_mb,
            p_mb=gfdl_1m_p_mb,
            geopotential_height_interface=atmos_z_interface,
            edge_height_above_surface=gfdl_1m_edge_height_above_surface,
            layer_height_above_surface=gfdl_1m_layer_height_above_surface,
            layer_thickness=gfdl_1m_layer_thickness,
            dp=gfdl_1m_dp,
            mass=gfdl_1m_mass,
            mass_inverse=gfdl_1m_mass_inverse,
            t=atmos_t,
            esx=self._esx,
            sat=gfdl_1m_saturation_specific_humidity,
            dsat=gfdl_1m_dsaturation_specific_humidity,
            esw=self._esw,
            lqu=self._lqu,
            ese=self._ese,
            frz=self._frz,
            sat_liquid=gfdl_1m_saturation_specific_humidity_liquid,
            sat_ice=gfdl_1m_saturation_specific_humidity_ice,
            u=atmos_u,
            u_unmodified=gfdl_1m_u_unmodified,
            v=atmos_v,
            v_unmodified=gfdl_1m_v_unmodified,
        )

        self._find_lcl_level(
            t=atmos_t,
            p_mb=gfdl_1m_p_mb,
            vapor=mixing_ratio.vapor,
            esx=self._esx,
            lcl_level=gfdl_1m_lcl_level,
        )

        # set unused exports to zero
        self._set_value_2d(field=precipitation_at_surface_shallow_convective_precipitation, value=Float(0.0))
        self._set_value_2d(field=precipitation_at_surface_deep_convective_precipitation, value=Float(0.0))
        self._set_value_2d(field=precipitation_at_surface_anvil_precipitation, value=Float(0.0))
        self._set_value_2d(field=precipitation_at_surface_shallow_convective_snow, value=Float(0.0))
        self._set_value_2d(field=precipitation_at_surface_deep_convective_snow, value=Float(0.0))
        self._set_value_2d(field=precipitation_at_surface_anvil_snow, value=Float(0.0))

        # pre-fill macrophysics exports
        self._copy(input=atmos_u, output=tendencies_du_dt_macro)
        self._copy(input=atmos_v, output=tendencies_dv_dt_macro)
        self._copy(input=atmos_t, output=tendencies_dt_dt_macro)
        self._copy(input=mixing_ratio.vapor, output=tendencies_dvapor_dt_macro)
        self._add(summand_1=mixing_ratio.convective_liquid, summand_2=mixing_ratio.large_scale_liquid, sum=self._locals.temporary_3d)
        self._copy(input=self._locals.temporary_3d, output=tendencies_dliquid_dt_macro)
        self._add(summand_1=mixing_ratio.convective_ice, summand_2=mixing_ratio.large_scale_ice, sum=self._locals.temporary_3d)
        self._copy(input=self._locals.temporary_3d, output=tendencies_dice_dt_macro)
        self._add(summand_1=cloud_fraction.convective, summand_2=cloud_fraction.large_scale, sum=self._locals.temporary_3d)
        self._copy(input=self._locals.temporary_3d, output=tendencies_dcloud_fraction_dt_macro)
        self._copy(input=mixing_ratio.graupel, output=tendencies_dgraupel_dt_macro)
        self._copy(input=mixing_ratio.rain, output=tendencies_drain_dt_macro)
        self._copy(input=mixing_ratio.snow, output=tendencies_dsnow_dt_macro)
        self._set_value(field=cloud_cloud_liquid_evaporation, value=Float(0.0))
        self._set_value(field=cloud_cloud_ice_sublimation, value=Float(0.0))
        self._set_value(field=cloud_hydrostatic_pdf_iterations, value=Float(0.0))
        self._set_value(field=cloud_relative_humidity_after_pdf, value=Float(0.0))

        # include shallow precip condensated if present
        if convection_shallow_convection_rain is not None:
            self._update_precipitation(mixing_ratio.rain, convection_shallow_convection_rain)

        if convection_shallow_convection_snow is not None:
            self._update_precipitation(mixing_ratio.snow, convection_shallow_convection_snow)
