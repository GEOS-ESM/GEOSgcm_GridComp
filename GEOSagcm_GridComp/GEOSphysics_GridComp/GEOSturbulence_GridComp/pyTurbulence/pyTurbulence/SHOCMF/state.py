import dataclasses

from ndsl import Quantity, State
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM, Float


@dataclasses.dataclass
class SHOCMFState(State):
    @dataclasses.dataclass
    class Input:
        phis: Quantity = dataclasses.field(
            metadata={
                "name": "PHIS",
                "dims": [I_DIM, J_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        evap: Quantity = dataclasses.field(
            metadata={
                "name": "EVAP",
                "dims": [I_DIM, J_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        frland: Quantity = dataclasses.field(
            metadata={
                "name": "FRLAND",
                "dims": [I_DIM, J_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        z: Quantity = dataclasses.field(
            metadata={
                "name": "Z",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        zl0: Quantity = dataclasses.field(
            metadata={
                "name": "ZL0",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        p_interface: Quantity = dataclasses.field(
            metadata={
                "name": "p_interface",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        rhoe: Quantity = dataclasses.field(
            metadata={
                "name": "RHOE",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        buoyf: Quantity = dataclasses.field(
            metadata={
                "name": "BUOYF",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        drycblh: Quantity = dataclasses.field(
            metadata={
                "name": "DRYCBLH",
                "dims": [I_DIM, J_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        mftke: Quantity = dataclasses.field(
            metadata={
                "name": "MFTKE",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        omega: Quantity = dataclasses.field(
            metadata={
                "name": "OMEGA",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        vapor: Quantity = dataclasses.field(
            metadata={
                "name": "vapor",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        fcld: Quantity = dataclasses.field(
            metadata={
                "name": "FCLD",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        qitot: Quantity = dataclasses.field(
            metadata={
                "name": "QITOT",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        qltot: Quantity = dataclasses.field(
            metadata={
                "name": "QLTOT",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        suspended_snow: Quantity = dataclasses.field(
            metadata={
                "name": "suspended_snow",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        suspended_graupel: Quantity = dataclasses.field(
            metadata={
                "name": "suspended_graupel",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        suspended_rain: Quantity = dataclasses.field(
            metadata={
                "name": "suspended_rain",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )

        sh: Quantity = dataclasses.field(
            metadata={
                "name": "sh",
                "dims": [I_DIM, J_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        t: Quantity = dataclasses.field(
            metadata={
                "name": "T",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        thl: Quantity = dataclasses.field(
            metadata={
                "name": "THL",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        thv: Quantity = dataclasses.field(
            metadata={
                "name": "THV",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        tkeshoc: Quantity = dataclasses.field(
            metadata={
                "name": "TKESHOC",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        u: Quantity = dataclasses.field(
            metadata={
                "name": "U",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m s-1",
                "intent": "?",
                "dtype": Float,
            }
        )
        v: Quantity = dataclasses.field(
            metadata={
                "name": "V",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m s-1",
                "intent": "?",
                "dtype": Float,
            }
        )
        zpbl: Quantity = dataclasses.field(
            metadata={
                "name": "ZPBL",
                "dims": [I_DIM, J_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        buoyancy_flux: Quantity = dataclasses.field(
            metadata={
                "name": "buoyancy_flux",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        z_interface: Quantity = dataclasses.field(
            metadata={
                "name": "z_interface",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        # LOBUKHOV is allocated if DO_SHOC/=0
        monin_obukhov_length: Quantity = dataclasses.field(
            metadata={
                "name": "monin_obukhov_length",
                "dims": [I_DIM, J_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )

    @dataclasses.dataclass
    class Input_Output:
        tkeshoc: Quantity = dataclasses.field(
            metadata={
                "name": "TKESHOC",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        tkh: Quantity = dataclasses.field(
            metadata={
                "name": "TKH",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )

    @dataclasses.dataclass
    class Output:

        isotropy: Quantity = dataclasses.field(
            metadata={
                "name": "ISOTROPY",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )

        km: Quantity = dataclasses.field(
            metadata={
                "name": "KM",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )
        tkediss: Quantity = dataclasses.field(
            metadata={
                "name": "TKEDISS",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )
        tkedissx: Quantity | None = dataclasses.field(
            metadata={
                "name": "TKEDISSx",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )
        # BRUNTSHOC is only allocated if PDFSHAPE >= 5
        brunt_vaisalla_frequency: Quantity | None = dataclasses.field(
            metadata={
                "name": "brunt_vaisalla_frequency",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        tkebuoy: Quantity | None = dataclasses.field(
            metadata={
                "name": "TKEBUOY",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        tkeshear: Quantity | None = dataclasses.field(
            metadata={
                "name": "TKESHEAR",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        lshoc: Quantity | None = dataclasses.field(
            metadata={
                "name": "LSHOC",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        lshoc1: Quantity | None = dataclasses.field(
            metadata={
                "name": "LSHOC1",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        lshoc2: Quantity | None = dataclasses.field(
            metadata={
                "name": "LSHOC2",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        lshoc3: Quantity | None = dataclasses.field(
            metadata={
                "name": "LSHOC3",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        richardson_number: Quantity | None = dataclasses.field(
            metadata={
                "name": "richardson_number",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )
        prandtl_number: Quantity | None = dataclasses.field(
            metadata={
                "name": "prandtl_number",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )
        kh: Quantity = dataclasses.field(
            metadata={
                "name": "KH",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        dry_a3: Quantity = dataclasses.field(
            metadata={
                "name": "dry_a3",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        moist_a3: Quantity = dataclasses.field(
            metadata={
                "name": "moist_a3",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        aw3: Quantity = dataclasses.field(
            metadata={
                "name": "aw3",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        aws3: Quantity = dataclasses.field(
            metadata={
                "name": "aws3",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        awqv3: Quantity = dataclasses.field(
            metadata={
                "name": "awqv3",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        awql3: Quantity = dataclasses.field(
            metadata={
                "name": "awql3",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        awqi3: Quantity = dataclasses.field(
            metadata={
                "name": "awqi3",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        awu3: Quantity = dataclasses.field(
            metadata={
                "name": "awu3",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        awv3: Quantity = dataclasses.field(
            metadata={
                "name": "awv3",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        mfwqt: Quantity = dataclasses.field(
            metadata={
                "name": "mfwqt",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        mfwhl: Quantity = dataclasses.field(
            metadata={
                "name": "mfwhl",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        mftke: Quantity = dataclasses.field(
            metadata={
                "name": "mftke",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        edmfmf: Quantity = dataclasses.field(
            metadata={
                "name": "edmfmf",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        ae3: Quantity = dataclasses.field(
            metadata={
                "name": "ae3",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        buoyf: Quantity = dataclasses.field(
            metadata={
                "name": "buoyf",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        mfw2: Quantity = dataclasses.field(
            metadata={
                "name": "mfw2",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        mfw3: Quantity = dataclasses.field(
            metadata={
                "name": "mfw3",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        mfqt3: Quantity = dataclasses.field(
            metadata={
                "name": "mfqt3",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        mfhl3: Quantity = dataclasses.field(
            metadata={
                "name": "mfhl3",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        mfhlqt: Quantity = dataclasses.field(
            metadata={
                "name": "mfhlqt",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        dqrdt: Quantity = dataclasses.field(
            metadata={
                "name": "dqrdt",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )
        dqsdt: Quantity = dataclasses.field(
            metadata={
                "name": "dqsdt",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "out",
                "dtype": Float,
            }
        )

    input: Input
    input_output: Input_Output
    output: Output
