import dataclasses

from ndsl import Quantity, State
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM, Float


@dataclasses.dataclass
class SHOCMFState(State):
    @dataclasses.dataclass
    class SHOC:

        p_interface: Quantity = dataclasses.field(
            metadata={
                "name": "p_interface",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        z_interface: Quantity = dataclasses.field(
            metadata={
                "name": "z_interface",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        t: Quantity = dataclasses.field(
            metadata={
                "name": "T",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "K",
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
        omega: Quantity = dataclasses.field(
            metadata={
                "name": "OMEGA",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "Pa s-1",
                "intent": "?",
                "dtype": Float,
            }
        )
        vapor: Quantity = dataclasses.field(
            metadata={
                "name": "vapor",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg kg-1",
                "intent": "?",
                "dtype": Float,
            }
        )
        updraft_buoyancy_flux: Quantity = dataclasses.field(
            metadata={
                "name": "updraft_buoyancy_flux",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "K m s-1",
                "intent": "?",
                "dtype": Float,
            }
        )
        dry_mass_flux_depth: Quantity = dataclasses.field(
            metadata={
                "name": "dry_mass_flux_depth",
                "dims": [I_DIM, J_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )
        mass_flux_vertical_velocity_on_edges: Quantity = dataclasses.field(
            metadata={
                "name": "mass_flux_vertical_velocity_on_edges",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "m s-1",
                "intent": "?",
                "dtype": Float,
            }
        )
        cloud_fraction: Quantity = dataclasses.field(
            metadata={
                "name": "cloud_fraction",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "1",
                "intent": "?",
                "dtype": Float,
            }
        )
        frozen_condensate: Quantity = dataclasses.field(
            metadata={
                "name": "frozen_condensate",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg kg-1",
                "intent": "?",
                "dtype": Float,
            }
        )
        liquid_condensate: Quantity = dataclasses.field(
            metadata={
                "name": "liquid_condensate",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg kg-1",
                "intent": "?",
                "dtype": Float,
            }
        )
        suspended_snow: Quantity = dataclasses.field(
            metadata={
                "name": "suspended_snow",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg kg-1",
                "intent": "?",
                "dtype": Float,
            }
        )
        suspended_graupel: Quantity = dataclasses.field(
            metadata={
                "name": "suspended_graupel",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg kg-1",
                "intent": "?",
                "dtype": Float,
            }
        )
        suspended_rain: Quantity = dataclasses.field(
            metadata={
                "name": "suspended_rain",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "kg kg-1",
                "intent": "?",
                "dtype": Float,
            }
        )

        sensible_heat_flux: Quantity = dataclasses.field(
            metadata={
                "name": "sensible_heat_flux",
                "dims": [I_DIM, J_DIM],
                "units": "W m-2",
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

        # monin_obukhov_length is allocated if DO_SHOC/=0
        monin_obukhov_length: Quantity = dataclasses.field(
            metadata={
                "name": "monin_obukhov_length",
                "dims": [I_DIM, J_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )

        turbulent_kinetic_energy: Quantity = dataclasses.field(
            metadata={
                "name": "turbulent_kinetic_energy",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m2 s-2",
                "intent": "?",
                "dtype": Float,
            }
        )
        turbulent_diffusivity: Quantity = dataclasses.field(
            metadata={
                "name": "turbulent_diffusivity",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "m2 s-1",
                "intent": "?",
                "dtype": Float,
            }
        )

        isotropy: Quantity = dataclasses.field(
            metadata={
                "name": "ISOTROPY",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "",
                "intent": "?",
                "dtype": Float,
            }
        )

        momentum_diffusivity: Quantity = dataclasses.field(
            metadata={
                "name": "momentum_diffusivity",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "m2 s-1",
                "intent": "?",
                "dtype": Float,
            }
        )
        tke_dissipation: Quantity = dataclasses.field(
            metadata={
                "name": "tke_dissipation",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m2 s-3",
                "intent": "?",
                "dtype": Float,
            }
        )
        tke_dissipation_x: Quantity | None = dataclasses.field(
            metadata={
                "name": "tke_dissipation_x",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m2 s-3",
                "intent": "?",
                "dtype": Float,
            }
        )
        # brunt_vaisalla_frequency is only allocated if PDFSHAPE >= 5
        brunt_vaisalla_frequency: Quantity | None = dataclasses.field(
            metadata={
                "name": "brunt_vaisalla_frequency",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "?",
                "intent": "?",
                "dtype": Float,
            }
        )

        tke_buoyancy_tendency: Quantity | None = dataclasses.field(
            metadata={
                "name": "tke_buoyancy_tendency",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m2 s-3",
                "intent": "?",
                "dtype": Float,
            }
        )

        tke_shear_production: Quantity | None = dataclasses.field(
            metadata={
                "name": "tke_shear_production",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m2 s-3",
                "intent": "?",
                "dtype": Float,
            }
        )

        eddy_dissipation_length: Quantity | None = dataclasses.field(
            metadata={
                "name": "eddy_dissipation_length",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )

        dissipation_length_term1: Quantity | None = dataclasses.field(
            metadata={
                "name": "dissipation_length_term1",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )

        dissipation_length_term2: Quantity | None = dataclasses.field(
            metadata={
                "name": "dissipation_length_term2",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )

        dissipation_length_term3: Quantity | None = dataclasses.field(
            metadata={
                "name": "dissipation_length_term3",
                "dims": [I_DIM, J_DIM, K_DIM],
                "units": "m",
                "intent": "?",
                "dtype": Float,
            }
        )

        richardson_number: Quantity | None = dataclasses.field(
            metadata={
                "name": "richardson_number",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "1",
                "intent": "?",
                "dtype": Float,
            }
        )
        prandtl_number: Quantity | None = dataclasses.field(
            metadata={
                "name": "prandtl_number",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "1",
                "intent": "?",
                "dtype": Float,
            }
        )
        total_scalar_diffusivity: Quantity = dataclasses.field(
            metadata={
                "name": "total_scalar_diffusivity",
                "dims": [I_DIM, J_DIM, K_INTERFACE_DIM],
                "units": "m2 s-1",
                "intent": "?",
                "dtype": Float,
            }
        )


    shoc: SHOC

