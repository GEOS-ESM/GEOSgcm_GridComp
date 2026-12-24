from dataclasses import dataclass

from ndsl.dsl.typing import Float, Int


@dataclass
class SHOCMFConfiguration:
    DTN: Float
    PRNUMBER: Float
    BUOYOPT: Int
    LENOPT: Int
    LENFAC1: Float
    LENFAC2: Float
    LENFAC3: Float
    CEFAC: Float
    CESFAC: Float
    CK: Float
    SHOC_LAMBDA: Float
