
import dataclasses

from ndsl import Local, LocalState
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.dsl.typing import Float


@dataclasses.dataclass
class SHOCMFLocals(LocalState):
    """Working fields used in SHOCMF"""
    @dataclasses.dataclass
    class SHOC:
        zi: Local = dataclasses.field(
            metadata={
                "name": "zi",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        adzi: Local = dataclasses.field(
            metadata={
                "name": "adzi",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        ri: Local = dataclasses.field(
            metadata={
                "name": "ri",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        prnum: Local = dataclasses.field(
            metadata={
                "name": "prnum",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        brunt_edge: Local = dataclasses.field(
            metadata={
                "name": "brunt_edge",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        zl0: Local = dataclasses.field(
            metadata={
                "name": "zl0",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "?",
                "dtype": Float,
            }
        )

        # FloatFields
        zl: Local = dataclasses.field(
            metadata={
                "name": "zl",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        tkh: Local = dataclasses.field(
            metadata={
                "name": "tkh",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        prsl: Local = dataclasses.field(
            metadata={
                "name": "prsl",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        u: Local = dataclasses.field(
            metadata={
                "name": "u",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        v: Local = dataclasses.field(
            metadata={
                "name": "v",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        omega: Local = dataclasses.field(
            metadata={
                "name": "omega",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        tabs: Local = dataclasses.field(
            metadata={
                "name": "tabs",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        qwv: Local = dataclasses.field(
            metadata={
                "name": "qwv",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        qcl: Local = dataclasses.field(
            metadata={
                "name": "qcl",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        qci: Local = dataclasses.field(
            metadata={
                "name": "qci",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        cld_sgs: Local = dataclasses.field(
            metadata={
                "name": "cld_sgs",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        tke: Local = dataclasses.field(
            metadata={
                "name": "tke",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        wthv_sec: Local = dataclasses.field(
            metadata={
                "name": "wthv_sec",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        wthv_mf: Local = dataclasses.field(
            metadata={
                "name": "wthv_mf",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        qv: Local = dataclasses.field(
            metadata={
                "name": "qv",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        thv: Local = dataclasses.field(
            metadata={
                "name": "thv",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        qpl: Local = dataclasses.field(
            metadata={
                "name": "qpl",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        qpi: Local = dataclasses.field(
            metadata={
                "name": "qpi",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        total_water: Local = dataclasses.field(
            metadata={
                "name": "total_water",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        prespot: Local = dataclasses.field(
            metadata={
                "name": "prespot",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        hl: Local = dataclasses.field(
            metadata={
                "name": "hl",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        adzl: Local = dataclasses.field(
            metadata={
                "name": "adzl",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        def2: Local = dataclasses.field(
            metadata={
                "name": "def2",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        tkesbdiss: Local = dataclasses.field(
            metadata={
                "name": "tkesbdiss",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        tkesbshear: Local = dataclasses.field(
            metadata={
                "name": "tkesbshear",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        tkesbbuoy: Local = dataclasses.field(
            metadata={
                "name": "tkesbbuoy",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        brunt2: Local = dataclasses.field(
            metadata={
                "name": "brunt2",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        smixt: Local = dataclasses.field(
            metadata={
                "name": "smixt",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        smixt1: Local = dataclasses.field(
            metadata={
                "name": "smixt1",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        smixt2: Local = dataclasses.field(
            metadata={
                "name": "smixt2",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        smixt3: Local = dataclasses.field(
            metadata={
                "name": "smixt3",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        brunt: Local = dataclasses.field(
            metadata={
                "name": "brunt",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        tscale1: Local = dataclasses.field(
            metadata={
                "name": "tscale1",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        bet: Local = dataclasses.field(
            metadata={
                "name": "bet",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        dtqw: Local = dataclasses.field(
            metadata={
                "name": "dtqw",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        dtqi: Local = dataclasses.field(
            metadata={
                "name": "dtqi",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        gamaz: Local = dataclasses.field(
            metadata={
                "name": "gamaz",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        isotropy: Local = dataclasses.field(
            metadata={
                "name": "isotropy",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        ql: Local = dataclasses.field(
            metadata={
                "name": "ql",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        qi: Local = dataclasses.field(
            metadata={
                "name": "qi",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        qa: Local = dataclasses.field(
            metadata={
                "name": "qa",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        z: Local = dataclasses.field(
            metadata={
                "name": "z",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )
        plo: Local = dataclasses.field(
            metadata={
                "name": "plo",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "dtype": Float,
            }
        )

    shoc: SHOC
