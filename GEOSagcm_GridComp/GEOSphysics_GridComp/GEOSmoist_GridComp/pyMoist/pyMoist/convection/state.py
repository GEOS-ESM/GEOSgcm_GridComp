import dataclasses

from ndsl import State


@dataclasses.dataclass
class ConvectionState(State):
    """Container for future convection scheme states."""
