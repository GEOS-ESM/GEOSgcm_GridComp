"""Stencils and functions called by multiple pyMoist modules.
These functions perform basic math and calculate fundamental
meteorological quantities"""

from ndsl.dsl.gt4py import FORWARD, PARALLEL, computation, exp, function, interval, sqrt
from ndsl.dsl.typing import Bool, Float, FloatField, FloatFieldIJ

from pyMoist.constants import MAPL_CP, MAPL_RGAS
from pyMoist.shared.constants import SIGMA_DX, SIGMA_EXP


@function
def air_density(p: Float, t: Float) -> Float:
    """Calculate air density from pressure and temperature.

    Args:
        p (Float): Pressure in millibars.
        t (Float): Temperature in kelvin.

    Returns:
        Air density.
    """
    air_density = (100.0 * p) / (MAPL_RGAS * t)
    return air_density


@function
def sigma(dx, custom_dx: Float = SIGMA_DX, custom_exp: Float = SIGMA_EXP) -> Float:
    """Compute the Arakawa (2011) scale-dependence factor.

    Args:
        dx: Grid spacing used to evaluate the factor.
        custom_dx (Float): Reference grid spacing.
        custom_exp (Float): Exponent applied to the factor.

    Returns:
        Scale-dependence factor.
    """
    sigma = (1.0 - 0.9839 * exp(-0.09835 * (dx / custom_dx))) ** custom_exp

    return sigma


@function
def compute_estimated_inversion_strength_factor(estimated_inversion_strength) -> Float:
    """Map estimated inversion strength to a bounded stability factor.

    Values at or below zero map to zero; values at or above ten map to one,
    with a quadratic transition between them.

    Args:
        estimated_inversion_strength: Estimated inversion strength.

    Returns:
        Stability factor between zero and one.
    """
    if estimated_inversion_strength >= 10.0:
        # Very stable regime
        eis_factor = 1.0
    elif estimated_inversion_strength <= 0.0:
        # Very unstable regime
        eis_factor = 0.0
    else:
        # Smooth function from 0 to 1
        eis_factor = (estimated_inversion_strength / 10.0) ** 2

    return eis_factor


def dissipative_kinetic_energy_heating(
    mass: FloatField,
    u: FloatField,
    v: FloatField,
    du: FloatField,
    dv: FloatField,
    dt: FloatField,
):
    """Convert kinetic-energy loss from wind tendencies into a heating tendency.

    The column-integrated loss is distributed across levels in proportion to
    wind-tendency magnitude and air mass.

    Args:
        mass (FloatField): Air mass represented by each level.
        u (FloatField): Zonal wind before the tendency is applied.
        v (FloatField): Meridional wind before the tendency is applied.
        du (FloatField): Zonal-wind tendency.
        dv (FloatField): Meridional-wind tendency.
        dt (FloatField): Output heating tendency.
    """
    # since kinetic energy is being dissipated, add heating accordingly (from ECMWF)
    with computation(FORWARD), interval(0, 1):
        dts: FloatFieldIJ = 0.0
        fpi: FloatFieldIJ = 0.0

    with computation(FORWARD), interval(...):
        dt = 0.0
        # total KE dissiptaion estimate
        dts = dts - (du * u + dv * v) * mass
        # fpi needed for calcualtion of conversion to potential energy integrated
        ke = sqrt(du * du + dv * dv)
        fpi = fpi + ke * mass

    # Distribute using completed column integrals, not running partial sums.
    with computation(PARALLEL), interval(...):
        if fpi > 0.0:
            dt = (ke / fpi) * dts * (1.0 / MAPL_CP)


def fill_negative_q(
    q: FloatField,
    dqdt: FloatField,
    mass: FloatField,
    fill_dqdt: Bool,
):
    """Remove negative water-species values while conserving column water when possible.

    Negative values are set to zero, and the removed amount is redistributed
    among positive levels in proportion to air mass. Optionally, the change in
    ``q`` is recorded in ``dqdt``.

    Args:
        q (FloatField): Water-species mixing ratio to adjust.
        dqdt (FloatField): Output tendency, updated only when ``fill_dqdt`` is true.
        mass (FloatField): Air mass used to weight the redistribution.
        fill_dqdt (Bool): Whether to record the adjustment in ``dqdt``.
    """
    from __externals__ import DTIME

    with computation(PARALLEL), interval(...):
        # save original q if tendency is requested
        if fill_dqdt:
            dqdt = q

    with computation(FORWARD), interval(0, 1):
        # fill internal temporaries
        total_precipitable_water_before: FloatFieldIJ = 0.0
        total_precipitable_water_after: FloatFieldIJ = 0.0

    with computation(FORWARD), interval(...):
        # moisture limited: per column mass conserving q fix
        total_precipitable_water_before = total_precipitable_water_before + q * mass

    with computation(PARALLEL), interval(...):
        # remove negative values
        if q < 0.0:
            q = 0.0

    with computation(FORWARD), interval(...):
        # compute total precipitable water after removing negative values
        total_precipitable_water_after = total_precipitable_water_after + q * mass

    with computation(FORWARD), interval(0, 1):
        dtpw: FloatFieldIJ = total_precipitable_water_before - total_precipitable_water_after  # > 0 means mass was removed
        positive_mass: FloatFieldIJ = 0.0

    # redistribute delta TPW to positive layers only
    with computation(FORWARD), interval(...):
        if abs(dtpw) > 1.0e-15 and q > 0.0:
            positive_mass = positive_mass + mass

    with computation(FORWARD), interval(...):
        if abs(dtpw) > 1.0e-15:
            if positive_mass > 0.0:
                if q > 0.0:
                    q = q + dtpw * (mass / positive_mass)
                    if q < 0.0:
                        q = 0.0  # safety

    with computation(PARALLEL), interval(...):
        # update dqdt if requested
        if fill_dqdt:
            dqdt = (q - dqdt) / DTIME
