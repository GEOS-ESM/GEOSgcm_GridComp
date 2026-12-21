import dataclasses

from ndsl import Quantity, State
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM, Float


@dataclasses.dataclass
class SHOCMFState(State):
    @dataclasses.dataclass
    class Input:
        PHIS: Quantity = dataclasses.field(
            metadata={
                "name": "PHIS",
                "dims": [I_DIM, J_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        EVAP: Quantity = dataclasses.field(
            metadata={
                "name": "EVAP",
                "dims": [I_DIM, J_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        FRLAND: Quantity = dataclasses.field(
            metadata={
                "name": "FRLAND",
                "dims": [I_DIM, J_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        Z: Quantity = dataclasses.field(
            metadata={
                "name": "Z",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        ZL0: Quantity = dataclasses.field(
            metadata={
                "name": "ZL0",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        ZLE: Quantity = dataclasses.field(
                    metadata={
                        "name": "ZLE",
                        "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                        "units": "",
                        "intent": "?",
                        "dtype": Float,
                    }
                )
        PLE: Quantity = dataclasses.field(
                            metadata={
                                "name": "PLE",
                                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                                "units": "",
                                "intent": "?",
                                "dtype": Float,
                            }
                        )
        RHOE: Quantity = dataclasses.field(
            metadata={
                "name": "RHOE",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        BUOYF: Quantity = dataclasses.field(
            metadata={
                "name": "BUOYF",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        DRYCBLH: Quantity = dataclasses.field(
            metadata={
                "name": "DRYCBLH",
                "dims": [I_DIM, J_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        MFTKE: Quantity = dataclasses.field(
            metadata={
                "name": "MFTKE",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        OMEGA: Quantity = dataclasses.field(
            metadata={
                "name": "OMEGA",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        PLE: Quantity = dataclasses.field(
            metadata={
                "name": "PLE",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        Q: Quantity = dataclasses.field(
            metadata={
                "name": "Q",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        FCLD: Quantity = dataclasses.field(
            metadata={
                "name": "FCLD",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        QITOT: Quantity = dataclasses.field(
            metadata={
                "name": "QITOT",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        QLTOT: Quantity = dataclasses.field(
            metadata={
                "name": "QLTOT",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        QSTOT: Quantity = dataclasses.field(
            metadata={
                "name": "QSTOT",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        QGTOT: Quantity = dataclasses.field(
            metadata={
                "name": "QGTOT",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        QRTOT: Quantity = dataclasses.field(
            metadata={
                "name": "QRTOT",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
   
        SH: Quantity = dataclasses.field(
            metadata={
                "name": "SH",
                "dims": [I_DIM, J_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        T: Quantity = dataclasses.field(
            metadata={
                "name": "T",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        THL: Quantity = dataclasses.field(
            metadata={
                "name": "THL",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        THV: Quantity = dataclasses.field(
            metadata={
                "name": "THV",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        TKESHOC: Quantity = dataclasses.field(
            metadata={
                "name": "TKESHOC",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        U: Quantity = dataclasses.field(
            metadata={
                "name": "U",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        V: Quantity = dataclasses.field(
            metadata={
                "name": "V",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        ZPBL: Quantity = dataclasses.field(
            metadata={
                "name": "ZPBL",
                "dims": [I_DIM, J_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        WTHV2: Quantity = dataclasses.field(
            metadata={
                "name": "WTHV2",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        ZLE: Quantity = dataclasses.field(
            metadata={
                "name": "ZLE",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        LOBUKHOV: Quantity = dataclasses.field(
            metadata={
                "name": "LOBUKHOV",
                "dims": [I_DIM, J_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )


    @dataclasses.dataclass
    class Input_Output:
        TKESHOC: Quantity = dataclasses.field(
            metadata={
                "name": "TKESHOC",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )
        TKH: Quantity = dataclasses.field(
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

        ISOTROPY: Quantity = dataclasses.field(
            metadata={
                "name": "ISOTROPY",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "f",
                "intent": "?",
                "dtype": Float,
            }
        )

        KM: Quantity = dataclasses.field(
            metadata={
                "name": "KM",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )
        TKEDISS: Quantity = dataclasses.field(
            metadata={
                "name": "TKEDISS",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )
        TKEDISSx: Quantity | None = dataclasses.field(
            metadata={
                "name": "TKEDISSx",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )
        BRUNTSHOC: Quantity | None = dataclasses.field(
            metadata={
                "name": "BRUNTSHOC",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        TKEBUOY: Quantity | None = dataclasses.field(
            metadata={
                "name": "TKEBUOY",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        TKESHEAR: Quantity | None = dataclasses.field(
            metadata={
                "name": "TKESHEAR",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        LSHOC: Quantity | None = dataclasses.field(
            metadata={
                "name": "LSHOC",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        LSHOC1: Quantity | None = dataclasses.field(
            metadata={
                "name": "LSHOC1",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        LSHOC2: Quantity | None = dataclasses.field(
            metadata={
                "name": "LSHOC2",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        LSHOC3: Quantity | None = dataclasses.field(
            metadata={
                "name": "LSHOC3",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        RI: Quantity | None = dataclasses.field(
            metadata={
                "name": "RI",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )
        SHOCPRNUM: Quantity | None = dataclasses.field(
            metadata={
                "name": "SHOCPRNUM",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )
        KH: Quantity = dataclasses.field(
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
