from dataclasses import dataclass

from ndsl.dsl.typing import Float, Int


@dataclass
class SHOCMFConfiguration:
    dtn: Float
    PRNUMBER: Float
    BUOYOPT: Int
    LENOPT: Int
    LENFAC1: Float
    LENFAC2: Float
    LENFAC3: Float
    CeFAC: Float
    CesFAC: Float
    Ck: Float
    shoc_lambda: Float
    # ET: Int
    # L0_EDMF: Float
    # L0fac: Float
    # NUP: int
    # DISCRETE: Int
    # AlphaW: Float
    # AlphaQT: Float
    # AlphaTH: Float
    # pwmin: Float
    # pwmax: Float
    # WCTHRESH: Float
    # UPABUOYDEP: Int
    # ICERAMP: Float
    # EntUFac: Float
    # PRCPCRIT: Float
    # WA: Float
    # WB: Float
    # WC: Float
    # MFLIMFAC: Float
    # dt: Float
    # IMPLICIT: Int
    # ENT0: Float
    # ENTRAIN: Int
    # STOCHFRAC: Float