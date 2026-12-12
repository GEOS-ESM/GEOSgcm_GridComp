import dataclasses

from ndsl import Quantity, State
from ndsl.constants import I_DIM, J_DIM, K_DIM
from ndsl.dsl.typing import Float


@dataclasses.dataclass
class ShallowPrecipitation(State):
    """Precipitation source tendencies produced by shallow convection."""

    rain: Quantity | None = dataclasses.field(
        metadata={
            "name": "shallow_convection_rain",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )
    snow: Quantity | None = dataclasses.field(
        metadata={
            "name": "shallow_convection_snow",
            "dims": [I_DIM, J_DIM, K_DIM],
            "units": "kg kg-1 s-1",
            "dtype": Float,
        }
    )


@dataclasses.dataclass
class ConvectionState(State):
    """Fields produced by convection and future scheme-specific states."""

    shallow_precipitation: ShallowPrecipitation
