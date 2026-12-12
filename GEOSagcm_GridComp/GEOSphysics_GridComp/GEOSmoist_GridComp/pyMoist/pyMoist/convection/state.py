import dataclasses

from ndsl import State


@dataclasses.dataclass
class ConvectionState(State):
    """Fields produced by convection and future scheme-specific states."""
