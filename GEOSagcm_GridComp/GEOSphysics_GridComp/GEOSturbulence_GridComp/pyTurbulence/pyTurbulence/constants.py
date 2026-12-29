"""File containing MAPL constants and other constants used in pyTurbulence"""

import pyMoist.constants as constants
from ndsl.dsl.typing import Float, Int

# Constants used in SHOCMF
GGR = constants.MAPL_GRAV
CP = constants.MAPL_CP
RGAS = constants.MAPL_RGAS
RV = constants.MAPL_RVAP
LCOND = constants.MAPL_ALHL
LFUS = constants.MAPL_ALHS
PI = constants.MAPL_PI
MAPL_P00 = constants.MAPL_P00

LSUB = LCOND + LFUS
FAC_COND = LCOND / CP
FAC_FUS = LFUS / CP
FAC_SUB = LSUB / CP
GGRI = Float(1.0) / GGR
KAPA = RGAS / CP
GOCP = GGR / CP
ROG = RGAS * GGRI
TKEF1 = Float(0.5)
TKEF2 = Float(1.0) - TKEF1
TKHMAX = Float(1000.0)
EPSV = Float(1.0) / constants.MAPL_EPSILON - Float(1.0)

MIN_TKE = Float(1e-3)
MAX_TKE = Float(10.0)
VONK = Float(0.4)
MAX_EDDY_LENGTH_SCALE = Float(2000.0)
MIN_EDDY_LENGTH_SCALE = Float(40.0)
MAX_EDDY_DISSIPATION_TIME_SCALE = Float(2000.0)
PT19 = Float(0.19)
PT51 = Float(0.51)
BRUNTMIN = Float(1e-7)
PBLHMIN = Float(100.0)
NITR = Int(6)
CS = Float(0.15)
WSTARMIN = Float(1.0e-3)
NUP2 = Int(10)
