"""NDSL radar reflectivity calculations shared by moist physics components.

The reflectivity calculation follows ``GEOS_RadarMod.compute_radar_reflectivity``
and the column products follow the GEOS moist-process diagnostics. The
reflectivity stencil is pointwise; the remaining stencils reduce or interpolate
those values over the vertical column.
"""

from ndsl import Local, NDSLRuntime, Quantity, QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.dsl.gt4py import BACKWARD, FORWARD, PARALLEL, computation, exp, float32, float64, interval, log10, max, min, tanh
from ndsl.dsl.typing import Float, Float64, FloatField, FloatFieldIJ

from pyMoist.constants import MAPL_TICE, MAPL_UNDEF
from pyMoist.shared.constants import DBZ_VAR_INTERCP, LIQUID_SKIN_GRAUPEL, LIQUID_SKIN_HAIL, LIQUID_SKIN_SNOW, W_FULL, W_START
from pyMoist.shared.interpolations import cs_interpolator, cs_prof


# Source fortran uses explicit 64 bit literals in some places.
# These need to be defined here to ensure that their precision is preserved
# Doing float64(x) inside the stencil is not equivalent, as the literal first gets
# converted to the default precision specified by NDSL_LITERAL_PRECISION,
# before being converted back to 64 bit
D_0622 = Float64(0.622)
D_NEG_0001 = Float64(-0.001)
D_NEG_012 = Float64(-0.12)
D_092 = Float64(0.92)
D_238 = Float64(2.38)
D_1E18 = Float64(1.0e18)
D_001 = Float64(0.001)


def compute_radar_reflectivity(
    t: FloatField,
    p_mb: FloatField,
    vapor: FloatField,
    rain: FloatField,
    snow: FloatField,
    graupel: FloatField,
    vertical_velocity: FloatField,
    reflectivity_simulated: FloatField,
):
    """Compute simulated radar reflectivity from thermodynamic and hydrometeor fields.

    Important note: the source Fortran includes a path for DBZ_VAR_INTERCP = 0, however, this path
    has an bug in the fortran where it declares RN0_R (rn0_rain) and RN0_S (rn0_snow) but never assigns them.
    Attempting execution with DBZ_VAR_INTERCP = 0 crashes the Fortran. This path has not been implemented in NDSL.

    Args:
        t (FloatField): Air temperature in kelvin.
        p_mb (FloatField): Pressure in millibars.
        vapor (FloatField): Water-vapor mixing ratio.
        rain (FloatField): Rain mixing ratio.
        snow (FloatField): Snow mixing ratio.
        graupel (FloatField): Graupel mixing ratio.
        vertical_velocity (FloatField): Vertical velocity used to partition graupel and hail.
        reflectivity_simulated (FloatField): Output simulated reflectivity.
    """

    # Fixed 64 bit constants are imported as externals
    from __externals__ import D_001, D_1E18, D_092, D_238, D_0622, D_NEG_0001, D_NEG_012, DBZ_VAR_INTERCP, LIQUID_SKIN_GRAUPEL, LIQUID_SKIN_HAIL, LIQUID_SKIN_SNOW

    with computation(FORWARD), interval(0, 1):
        # Internal constants
        r1: FloatFieldIJ = 1.0e-15
        ron2: FloatFieldIJ = 1.0e10
        ron_min: FloatFieldIJ = 8.0e6
        ron_qr0: FloatFieldIJ = 1.0e-4
        ron_delqr0: FloatFieldIJ = 0.25 * ron_qr0
        inv_ron_delqr0: FloatFieldIJ = 1.0 / ron_delqr0
        ron_const1r: FloatFieldIJ = (ron2 - ron_min) * 0.5
        ron_const2r: FloatFieldIJ = (ron2 + ron_min) * 0.5

        pi: FloatFieldIJ = 3.141592653589793
        gamma_seven: FloatFieldIJ = 720.0
        dielectric_factor: FloatFieldIJ = 0.224

        # Graupel constants
        rho_graupel: FloatFieldIJ = 400.0
        rn0_graupel: FloatFieldIJ = 4.0e6
        pi_rho_g: FloatFieldIJ = pi * rho_graupel

        # Hail constants
        rho_hail: FloatFieldIJ = 917.0
        rn0_hail: FloatFieldIJ = 4.0e4
        pi_rho_h: FloatFieldIJ = pi * rho_hail

        rh_0_water: FloatFieldIJ = 1000.0
        rh_0_snow: FloatFieldIJ = 100.0

        factor_graupel: FloatFieldIJ = (
            gamma_seven * D_1E18 * (1.0 / float64(pi_rho_g)) ** 1.75 * float64(float32(float32(rho_graupel / rh_0_water) ** 2)) * dielectric_factor
        )
        factor_hail: FloatFieldIJ = gamma_seven * D_1E18 * (1.0 / float64(pi_rho_h)) ** 1.75 * float64(float32(float32(rho_hail / rh_0_water) ** 2)) * dielectric_factor
        factor_rain: FloatFieldIJ = gamma_seven * D_1E18 * (1.0 / float64(float32(pi * rh_0_water))) ** 1.75
        factor_snow: FloatFieldIJ = (
            gamma_seven * D_1E18 * (1.0 / float64(float32(pi * rh_0_snow))) ** 1.75 * float64(float32(float32(rh_0_snow / rh_0_water) ** 2)) * dielectric_factor
        )

        # Liquid skin division factors
        factor_graupel_liq: FloatFieldIJ = factor_graupel / dielectric_factor
        factor_hail_liq: FloatFieldIJ = factor_hail / dielectric_factor
        factor_snow_liq: FloatFieldIJ = factor_snow / dielectric_factor

    with computation(PARALLEL), interval(...):
        # Ensure non-negative hydrometeor mixing ratios
        vapor_non_negative = max(vapor, 0.0)
        rain_non_negative = max(rain, 0.0)
        snow_non_negative = max(snow, 0.0)

        graupel_non_negative = max(graupel, 0.0)
        hail_fraction = min(max((vertical_velocity - W_START) / (W_FULL - W_START), 0.0), 1.0)
        hail = float32(graupel_non_negative * hail_fraction)
        graupel_use = float32(graupel_non_negative * float32(1.0 - hail_fraction))

        # thermodynamics
        virtual_temperature: Float64 = float64(t) * (D_0622 + float64(vapor_non_negative)) / (D_0622 * (1.0 + float64(vapor_non_negative)))
        p_pa = float32(p_mb * 100.0)
        rho_air = float32(p_pa / float32(287.04 * float32(virtual_temperature)))

        factor_brightband_graupel = factor_graupel
        factor_hail_use = factor_hail
        factor_snow_use = factor_snow
        if t > 273.15:
            if LIQUID_SKIN_GRAUPEL:
                factor_brightband_graupel = factor_graupel_liq
            if LIQUID_SKIN_HAIL:
                factor_hail_use = factor_hail_liq
            if LIQUID_SKIN_SNOW:
                factor_snow_use = factor_snow_liq

        if DBZ_VAR_INTERCP != 0:
            temp_c_d: Float64 = min(D_NEG_0001, float64(t - 273.15))
            sonv_d: Float64 = min(float64(2.0e8), float64(2.0e6) * exp(D_NEG_012 * temp_c_d))
            sonv = float32(sonv_d)
            if snow_non_negative > r1:
                sonv = float32(float64(sonv) * float64(0.5))

            ronv = ron2
            if rain_non_negative > r1:
                ronv = float32(ron_const1r * tanh(float32(float32(ron_qr0 - rain_non_negative) * inv_ron_delqr0)) + ron_const2r)

            gonv = float32(5.0e7)
            graupel_density = float32(rho_air * graupel_use)
            if graupel_use > r1:
                gonv_candidate: Float64 = D_238 * (float64(float32(pi_rho_g / graupel_density)) ** D_092)
                gonv = float32(max(float64(1.0e4), min(gonv_candidate, float64(5.0e7))))

            honv = float32(4.0e4)
            hail_density = float32(rho_air * hail)
            if hail > r1:
                honv_candidate: Float64 = D_238 * (float64(float32(pi_rho_h / hail_density)) ** D_092)
                honv = float32(max(float64(1.0e4), min(honv_candidate, float64(4.0e4))))

            rain_density = float32(rho_air * rain_non_negative)
            snow_density = float32(rho_air * snow_non_negative)
            ze_rain = float32(float64(float32(factor_rain * float32(float64(rain_density) ** float64(1.75)))) / (float64(ronv) ** float64(0.75)))
            ze_snow = float32(float64(float32(factor_snow_use * float32(float64(snow_density) ** float64(1.75)))) / (float64(sonv) ** float64(0.75)))
            ze_graupel = float32(float64(float32(factor_brightband_graupel * float32(float64(graupel_density) ** float64(1.75)))) / (float64(gonv) ** float64(0.75)))
            ze_hail = float32(float64(float32(factor_hail_use * float32(float64(hail_density) ** float64(1.75)))) / (float64(honv) ** float64(0.75)))

        if LIQUID_SKIN_HAIL and t > 273.15:
            ze_hail = float32(min(float64(ze_hail), float64(1.0e7)))

        total_ze = float32(float32(float32(ze_rain + ze_snow) + ze_graupel) + ze_hail)
        z_e = float32(max(total_ze, D_001))
        reflectivity_simulated = float64(10.0) * float64(log10(z_e))


def compute_rain_number_concentration(rain: FloatField, rain_number_concentration: FloatField):
    """Diagnose rain-particle number concentration from rain mixing ratio.

    Args:
        rain (FloatField): Rain mixing ratio.
        rain_number_concentration (FloatField): Output rain-particle number concentration.
    """
    with computation(PARALLEL), interval(...):
        rain_number_concentration = 1.0e8 * rain**0.8


def compute_maximum_composite_reflectivity(reflectivity: FloatField, reflectivity_max: FloatFieldIJ):
    """Find the maximum reflectivity in each column.

    Args:
        reflectivity (FloatField): Reflectivity at each vertical level.
        reflectivity_max (FloatFieldIJ): Output maximum reflectivity.
    """
    with computation(FORWARD), interval(0, 1):
        reflectivity_max = -9999.0

    with computation(FORWARD), interval(...):
        reflectivity_max = max(reflectivity_max, reflectivity)


def compute_echo_top(reflectivity: FloatField, edge_height_above_surface: FloatField, height_echo_top: FloatFieldIJ):
    """Find the height where reflectivity reaches the echo-top threshold.

    Args:
        reflectivity (FloatField): Reflectivity at each vertical level.
        edge_height_above_surface (FloatField): Heights at the boundaries between levels.
        height_echo_top (FloatFieldIJ): Output echo-top height.
    """
    with computation(BACKWARD), interval(-1, None):
        height_echo_top = MAPL_UNDEF

    with computation(BACKWARD), interval(...):
        if height_echo_top == MAPL_UNDEF and reflectivity >= 18.5 and edge_height_above_surface < 25000:
            height_echo_top = edge_height_above_surface


def compute_minus_10c_reflectivity(t: FloatField, reflectivity: FloatField, edge_height_above_surface: FloatField, reflectivity_minus_10_c: FloatFieldIJ):
    """Return reflectivity at the first level at or colder than -10C.

    Args:
        t: temperature field
        reflectivity: 3D reflectivity field
        edge_height_above_surface: Heights at the boundaries between levels.
        reflectivity_minus_10_c: 2D reflectivity at -10C
    """
    with computation(BACKWARD), interval(-1, None):
        reflectivity_minus_10_c = MAPL_UNDEF

    with computation(BACKWARD), interval(...):
        if reflectivity_minus_10_c == MAPL_UNDEF and t <= MAPL_TICE - 10.0 and edge_height_above_surface < 25000:
            reflectivity_minus_10_c = reflectivity


class RadarDiagnostics(NDSLRuntime):
    """Coordinate shared radar diagnostics for the moist-physics state.

    Computes rain number concentration, simulated reflectivity, and requested
    radar products. The ``reflectivity_maximum_composite_10cm`` output is not
    implemented here and raises ``NotImplementedError`` when requested.
    """

    def __init__(
        self,
        stencil_factory: StencilFactory,
        quantity_factory: QuantityFactory,
    ):
        super().__init__(stencil_factory)

        if DBZ_VAR_INTERCP == 0:
            raise NotImplementedError(
                "Fixed rain/snow intercept radar mode is disabled: the source Fortran "
                "declares RN0_R and RN0_S (rh_0_rain and rh_0_snow, respectively, in NDSL) but never assigns values to them."
            )

        compute_dims = [I_DIM, J_DIM, K_DIM]
        self._compute_rain_number_concentration = stencil_factory.from_dims_halo(
            func=compute_rain_number_concentration,
            compute_dims=compute_dims,
        )
        self._compute_radar_reflectivity = stencil_factory.from_dims_halo(
            func=compute_radar_reflectivity,
            compute_dims=compute_dims,
            externals={
                "D_001": D_001,
                "D_0622": D_0622,
                "D_092": D_092,
                "D_1E18": D_1E18,
                "D_238": D_238,
                "D_NEG_0001": D_NEG_0001,
                "D_NEG_012": D_NEG_012,
                "DBZ_VAR_INTERCP": DBZ_VAR_INTERCP,
                "LIQUID_SKIN_GRAUPEL": LIQUID_SKIN_GRAUPEL,
                "LIQUID_SKIN_HAIL": LIQUID_SKIN_HAIL,
                "LIQUID_SKIN_SNOW": LIQUID_SKIN_SNOW,
            },
        )
        self._compute_maximum_composite_reflectivity = stencil_factory.from_dims_halo(
            func=compute_maximum_composite_reflectivity,
            compute_dims=compute_dims,
        )
        self._cs_prof = stencil_factory.from_dims_halo(
            func=cs_prof,
            compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        )
        self._cs_interpolator = stencil_factory.from_dims_halo(
            func=cs_interpolator,
            compute_dims=[I_DIM, J_DIM, K_INTERFACE_DIM],
        )
        self._compute_echo_top = stencil_factory.from_dims_halo(
            func=compute_echo_top,
            compute_dims=compute_dims,
        )
        self._compute_minus_10c_reflectivity = stencil_factory.from_dims_halo(
            func=compute_minus_10c_reflectivity,
            compute_dims=compute_dims,
        )

        # initialize local reflectivity field
        self._reflectivity: Local = self.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM], Float)

    def __call__(
        self,
        atmos_t: Quantity,
        atmos_w: Quantity,
        mixing_ratio_graupel: Quantity,
        mixing_ratio_rain: Quantity,
        mixing_ratio_snow: Quantity,
        mixing_ratio_vapor: Quantity,
        radar_height_echo_top: Quantity,  # Optional in host state.
        radar_rain_number_concentration: Quantity,  # Optional in host state.
        radar_reflectivity_1km_agl: Quantity,  # Optional in host state.
        radar_reflectivity_max: Quantity,  # Optional in host state.
        radar_reflectivity_maximum_composite_10cm: Quantity,  # Optional in host state.
        radar_reflectivity_minus_10_c: Quantity,  # Optional in host state.
        gfdl_1m_edge_height_above_surface: Quantity,
        gfdl_1m_layer_thickness: Quantity,
        gfdl_1m_p_mb: Quantity,
        gfdl_1m_reflectivity: Quantity,
        gfdl_1m_temporary_3d_2: Quantity,
    ):
        """Compute enabled generic radar products."""

        if radar_reflectivity_maximum_composite_10cm is not None:
            raise NotImplementedError("Support for field reflectivity_maximum_composite_10cm has not yet been implemented.")

        if radar_rain_number_concentration is not None:
            self._compute_rain_number_concentration(
                rain=mixing_ratio_rain,
                rain_number_concentration=radar_rain_number_concentration,
            )

        self._compute_radar_reflectivity(
            t=atmos_t,
            p_mb=gfdl_1m_p_mb,
            vapor=mixing_ratio_vapor,
            rain=mixing_ratio_rain,
            snow=mixing_ratio_snow,
            graupel=mixing_ratio_graupel,
            vertical_velocity=atmos_w,
            reflectivity_simulated=self._reflectivity,
        )

        if radar_reflectivity_max is not None:
            self._compute_maximum_composite_reflectivity(
                reflectivity=self._reflectivity,
                reflectivity_max=radar_reflectivity_max,
            )

        if radar_reflectivity_1km_agl is not None:
            self._cs_prof(
                center_values=self._reflectivity,
                layer_thickness=gfdl_1m_layer_thickness,
                edge_values=gfdl_1m_reflectivity,
                recurrence_coefficient=gfdl_1m_temporary_3d_2,
            )
            self._cs_interpolator(
                center_values=self._reflectivity,
                reconstructed_edges=gfdl_1m_reflectivity,
                edge_height=gfdl_1m_edge_height_above_surface,
                target_height=Float(1000.0),
                interpolated_value=radar_reflectivity_1km_agl,
                lower_bound=Float(-20.0),
            )

        if radar_height_echo_top is not None:
            self._compute_echo_top(
                reflectivity=self._reflectivity,
                edge_height_above_surface=gfdl_1m_edge_height_above_surface,
                height_echo_top=radar_height_echo_top,
            )

        if radar_reflectivity_minus_10_c is not None:
            self._compute_minus_10c_reflectivity(
                t=atmos_t,
                reflectivity=self._reflectivity,
                edge_height_above_surface=gfdl_1m_edge_height_above_surface,
                reflectivity_minus_10_c=radar_reflectivity_minus_10_c,
            )
