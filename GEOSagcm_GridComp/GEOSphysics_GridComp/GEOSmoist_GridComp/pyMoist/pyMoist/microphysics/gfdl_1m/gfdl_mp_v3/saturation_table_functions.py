from ndsl.dsl.gt4py import float32, function, int32, trunc
from ndsl.dsl.typing import Float

from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.constants import RDELT, RDGAS, RVGAS, SATURATION_TABLE_LENGTH, SATURATION_TABLE_TMIN, ZVIR
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.saturation_tables import GFDLMPV3SaturationTable


@function
def saturation_specific_humidity(t: Float, density: Float, table: GFDLMPV3SaturationTable, dtable: GFDLMPV3SaturationTable):
    """Compute the saturated specific humidity based on a desired table.

    table_0/dtable_0 considers only water: useful for idealized experiments (it can also only be used in warm rain microphysics)
    table_1/dtable_1 considers water and ice: most realistic saturation water vapor pressure for the full temperature range
    table_2/dtable_2 considers water and ice: it is not designed for mixed-phase cloud microphysics. used for ice microphysics (< 0C) or warm rain microphysics (> 0 C)

    Args:
        t (Float): Input value. temperature
        density (Float): Input value. air density
        table (GFDLMPV3SaturationTable): Input lookup table. saturation table
        dtable (GFDLMPV3SaturationTable): Input lookup table. derivative of the saturation table
    """
    ap1 = float32(RDELT * max(t - SATURATION_TABLE_TMIN, 0.0) + 1.0)
    ap1 = min(SATURATION_TABLE_LENGTH, ap1)
    sat_p = saturation_water_pressure(t, table, dtable) / (RVGAS * t * density)
    index = int32(trunc(ap1 - 0.5))
    # Apply protections (bounds checking)
    # Ensures index is >= 0 AND it+1 <= es_table_length - 1
    # Keep Fortran's one-based interpolation coordinate; convert only the array index.
    index = max(1, min(index, SATURATION_TABLE_LENGTH - 1))
    dsat_p = float32(RDELT * (dtable.A[index - 1] + (ap1 - index) * (dtable.A[index] - dtable.A[index - 1])) / (RVGAS * t * density))
    return sat_p, dsat_p


@function
def saturation_specific_humidity_no_density(t: Float, p: Float, vapor: Float, table: GFDLMPV3SaturationTable, dtable: GFDLMPV3SaturationTable):
    """Compute the saturated specific humidity based on a desired table when density is not available.

    table_0/dtable_0 considers only water: useful for idealized experiments (it can also only be used in warm rain microphysics)
    table_1/dtable_1 considers water and ice: most realistic saturation water vapor pressure for the full temperature range
    table_2/dtable_2 considers water and ice: it is not designed for mixed-phase cloud microphysics. used for ice microphysics (< 0C) or warm rain microphysics (> 0 C)

    Args:
        t (Float): Input value. temperature
        p (Float): Input value. air pressure
        vapor (Float): Input value. water vapor mixing ratio
        table (GFDLMPV3SaturationTable): Input lookup table. saturation table
        dtable (GFDLMPV3SaturationTable): Input lookup table. derivative of the saturation table
    """

    density = p / (RDGAS * t * (1.0 + ZVIR * vapor))
    sat_p, dsat_p = saturation_specific_humidity(t, density, table, dtable)
    return sat_p, dsat_p


@function
def saturation_water_pressure(t: Float, table: GFDLMPV3SaturationTable, dtable: GFDLMPV3SaturationTable):
    """Compute the saturation water pressure based on a desired table.

    table_0/dtable_0 considers only water: useful for idealized experiments (it can also only be used in warm rain microphysics)
    table_1/dtable_1 considers water and ice: most realistic saturation water vapor pressure for the full temperature range
    table_2/dtable_2 considers water and ice: it is not designed for mixed-phase cloud microphysics. used for ice microphysics (< 0C) or warm rain microphysics (> 0 C)

    Args:
        t (Float): Input value. temperature
        table (GFDLMPV3SaturationTable): Input lookup table. saturation table
        dtable (GFDLMPV3SaturationTable): Input lookup table. derivative of the saturation table
    """
    ap1 = float32(RDELT * max(t - SATURATION_TABLE_TMIN, 0.0) + 1.0)
    ap1 = min(SATURATION_TABLE_LENGTH, ap1)
    index = int32(trunc(ap1))
    # Apply protections (bounds checking)
    # Ensures index is >= 0 AND index+1 <= es_table_length - 1
    index = max(1, min(index, SATURATION_TABLE_LENGTH - 1))
    return float32(table.A[index - 1] + (ap1 - index) * dtable.A[index - 1])
