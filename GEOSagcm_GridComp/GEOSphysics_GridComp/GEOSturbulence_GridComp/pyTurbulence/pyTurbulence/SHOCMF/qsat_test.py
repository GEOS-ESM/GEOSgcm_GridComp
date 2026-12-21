import dace
from ndsl import NDSLRuntime, OptimizationConfig, QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.dsl.gt4py import BACKWARD, FORWARD, PARALLEL, K, computation, erfc, exp, float32, int32, int64, interval, isnan, log, sqrt, tanh
from ndsl.dsl.typing import Bool, BoolFieldIJ, FloatField, FloatFieldIJ, IntField, IntFieldIJ, Int, Float

from pyTurbulence.SHOCMF.config import SHOCMFConfiguration
from pyTurbulence.SHOCMF.locals import SHOCMFLocals
from pyTurbulence.SHOCMF.state import SHOCMFState
import pyTurbulence.constants as constants
from pyMoist.saturation_tables.tables.liquid_exact import liquid_exact
from pyMoist.saturation_tables.tables.ice_exact import ice_exact
from pyMoist.saturation_tables.saturation_specific_humidity_functions import saturation_specific_humidity_frozen_surface,saturation_specific_humidity_liquid_surface, saturation_specific_humidity
from pyMoist.saturation_tables.formulation import SaturationFormulation
from pyMoist.saturation_tables import GlobalTable_saturation_tables
from pyMoist.saturation_tables.tables.constants import IceExactConstants, LiquidExactConstants


def qsat_test(
    t: FloatField,
    p: FloatField,
    qsat_liq: FloatField,
    qsat_ice: FloatField,
    dqsat_liq: FloatField,
    dqsat_ice: FloatField,
    frz: Float,
    lqu: Float,
    ese: GlobalTable_saturation_tables,
    esw: GlobalTable_saturation_tables,
):
    from __externals__ import k_end

    with computation(PARALLEL), interval(...):
        qsat_liq, dqsat_liq = saturation_specific_humidity_liquid_surface(esw,lqu,t,p)
        qsat_ice, dqsat_ice = saturation_specific_humidity_frozen_surface(ese,frz,t,p)













