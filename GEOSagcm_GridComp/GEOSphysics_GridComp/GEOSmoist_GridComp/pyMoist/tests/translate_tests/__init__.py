"""All translate tests must be imported here to be automatically discoverable by `pytest"""

from .microphysics.gfdl_1m.translate_GFDL1M import TranslateGFDL1M
from .microphysics.gfdl_1m.translate_GFDL1M_Macrophysics import TranslateGFDL1M_Macrophysics
from .microphysics.gfdl_1m.translate_GFDL1M_Microphysics import TranslateGFDL1M_Microphysics
from .microphysics.gfdl_1m.translate_GFDLMPV3_Config import TranslateGFDLMPV3_Config
from .microphysics.gfdl_1m.translate_GFDLMPV3_IceCloud import TranslateGFDLMPV3_IceCloud
from .microphysics.gfdl_1m.translate_GFDLMPV3_MPFull import TranslateGFDLMPV3_MPFull
from .microphysics.gfdl_1m.translate_GFDLMPV3_Sedimentation import TranslateGFDLMPV3_Sedimentation
from .microphysics.gfdl_1m.translate_GFDLMPV3_SubgridProcesses import TranslateGFDLMPV3_SubgridProcesses
from .microphysics.gfdl_1m.translate_GFDLMPV3_WarmRain import TranslateGFDLMPV3_WarmRain
from .translate_saturation_specific_humidity_functions import Translatesaturation_specific_humidity_functions


__all__ = [
    "TranslateGFDL1M",
    "TranslateGFDL1M_Macrophysics",
    "TranslateGFDL1M_Microphysics",
    "TranslateGFDLMPV3_MPFull",
    "TranslateGFDLMPV3_Sedimentation",
    "TranslateGFDLMPV3_WarmRain",
    "TranslateGFDLMPV3_IceCloud",
    "TranslateGFDLMPV3_SubgridProcesses",
    "TranslateGFDLMPV3_Config",
    "Translatesaturation_specific_humidity_functions",
]
