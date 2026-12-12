import dataclasses

from ndsl import Quantity, State
from ndsl.constants import I_DIM, J_DIM, K_DIM
from ndsl.dsl.typing import Float


@dataclasses.dataclass
class GFDL1MState(State):
    """GFDL 1M-specific state and diagnostics."""

    @dataclasses.dataclass
    class Radar(State):
        """GFDL-specific radar exports."""

        ref_dbz: Quantity | None = dataclasses.field(
            metadata={
                "name": "ref_dbz",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "dBZ",
                "dtype": Float,
            }
        )
        ref_dbz_max: Quantity | None = dataclasses.field(
            metadata={
                "name": "ref_dbz_max",
                "dims": [I_DIM, J_DIM],
                "units": "dBZ",
                "dtype": Float,
            }
        )
        ref_dbz_1km: Quantity | None = dataclasses.field(
            metadata={
                "name": "ref_dbz_1km",
                "dims": [I_DIM, J_DIM],
                "units": "dBZ",
                "dtype": Float,
            }
        )
        ref_dbz_top: Quantity | None = dataclasses.field(
            metadata={
                "name": "ref_dbz_top",
                "dims": [I_DIM, J_DIM],
                "units": "m",
                "dtype": Float,
            }
        )
        ref_dbz_m10c: Quantity | None = dataclasses.field(
            metadata={
                "name": "ref_dbz_m10c",
                "dims": [I_DIM, J_DIM],
                "units": "dBZ",
                "dtype": Float,
            }
        )

    @dataclasses.dataclass
    class FallSpeed(State):
        """Terminal fall speeds for ice, rain, snow, and graupel."""

        graupel: Quantity = dataclasses.field(
            metadata={
                "name": "graupel",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m s-1",
                "dtype": Float,
            }
        )
        ice: Quantity = dataclasses.field(
            metadata={
                "name": "ice",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m s-1",
                "dtype": Float,
            }
        )
        rain: Quantity = dataclasses.field(
            metadata={
                "name": "rain",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m s-1",
                "dtype": Float,
            }
        )
        snow: Quantity = dataclasses.field(
            metadata={
                "name": "snow",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m s-1",
                "dtype": Float,
            }
        )

    @dataclasses.dataclass
    class FillNegativeTendencyCloudMacro(State):
        """Optional tendency outputs for negative-value corrections during macrophysics."""

        graupel: Quantity | None = dataclasses.field(
            metadata={
                "name": "graupel",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        convective_ice: Quantity | None = dataclasses.field(
            metadata={
                "name": "convective_ice",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        large_scale_ice: Quantity | None = dataclasses.field(
            metadata={
                "name": "large_scale_ice",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        convective_liquid: Quantity | None = dataclasses.field(
            metadata={
                "name": "convective_liquid",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        large_scale_liquid: Quantity | None = dataclasses.field(
            metadata={
                "name": "large_scale_liquid",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        rain: Quantity | None = dataclasses.field(
            metadata={
                "name": "rain",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        snow: Quantity | None = dataclasses.field(
            metadata={
                "name": "snow",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        vapor: Quantity | None = dataclasses.field(
            metadata={
                "name": "vapor",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )

    @dataclasses.dataclass
    class FillNegativeTendencyCloudMicro(State):
        """Optional tendency outputs for negative-value corrections during microphysics."""

        graupel: Quantity | None = dataclasses.field(
            metadata={
                "name": "graupel",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        convective_ice: Quantity | None = dataclasses.field(
            metadata={
                "name": "convective_ice",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        large_scale_ice: Quantity | None = dataclasses.field(
            metadata={
                "name": "large_scale_ice",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        convective_liquid: Quantity | None = dataclasses.field(
            metadata={
                "name": "convective_liquid",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        large_scale_liquid: Quantity | None = dataclasses.field(
            metadata={
                "name": "large_scale_liquid",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        rain: Quantity | None = dataclasses.field(
            metadata={
                "name": "rain",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        snow: Quantity | None = dataclasses.field(
            metadata={
                "name": "snow",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )
        vapor: Quantity | None = dataclasses.field(
            metadata={
                "name": "vapor",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg m-2 s-1",
                "dtype": Float,
            }
        )

    radar: Radar
    fall_speed: FallSpeed
    fill_negative_tendency_cloud_macro: FillNegativeTendencyCloudMacro
    fill_negative_tendency_cloud_micro: FillNegativeTendencyCloudMicro
