# pyMoist

`pyMoist` is the [NDSL](https://github.com/NOAA-GFDL/NDSL) version of the NASA GMAO's GEOS Moist physics and it's required interface to GEOS.

The status of the ported schemes goes as follows:

- GFDL One Moment Microphysics (GFDL 1M): [ported](https://github.com/FlorianDeconinck/GEOSgcm_GridComp/tree/develop/UW_and_GFDL1M/GEOSagcm_GridComp/GEOSphysics_GridComp/GEOSmoist_GridComp/pyMoist/pyMoist/microphysics/GFDL_1M), [numerical regression done](https://github.com/FlorianDeconinck/GEOSgcm_GridComp/tree/develop/UW_and_GFDL1M/GEOSagcm_GridComp/GEOSphysics_GridComp/GEOSmoist_GridComp/pyMoist/tests/translate_tests/microphysics/GFDL_1M), scientific validation on single column in progress.

- University of Washington Shallow Convection (UW): [ported](https://github.com/FlorianDeconinck/GEOSgcm_GridComp/tree/develop/UW_and_GFDL1M/GEOSagcm_GridComp/GEOSphysics_GridComp/GEOSmoist_GridComp/pyMoist/pyMoist/convection/UW), [numerical regression done](https://github.com/FlorianDeconinck/GEOSgcm_GridComp/tree/develop/UW_and_GFDL1M/GEOSagcm_GridComp/GEOSphysics_GridComp/GEOSmoist_GridComp/pyMoist/tests/translate_tests/convection/UW), scientific validationon single column in progress.

- Greil-Freitas Deep Convection (GF2020): porting done, integration ongoing.

We have no plans of porting the BACM_1M, MGB2_3M, RAS or THOM_1M schemes.

## Testing

The `tests/savepoint` folder contains the numerical regression testing that served to port the code from the original Fortran. It tests that the difference from original Fortran is minimal.

Note: bit to bit equivalence is not possible considering the targeted hardware and the change of compiled language (NDSL uses C).

## Interface to Fortran

The `fortran/param_interfaces` contains the hook to the MAPL-powered Fortan-Python bridge

### Physics state

[`PhysicsState`](pyMoist/state.py) is composed of substates rather than
holding quantities directly. Each substate groups related fields; scheme-specific
states are nested under their process state:

```text
PhysicsState
|-- atmos, grid_data, surface, boundary_layer
|-- mixing_ratio, cloud_fraction, concentration
|-- convection_state: ConvectionState
|   `-- shallow_precipitation: rain, snow
`-- microphysics_state: MicrophysicsState
    |-- surface, vertical_motion, liquid_water_static_energy, total_water
    |-- cloud, radar, radiation_field, cloud_particle_effective_radius
    |-- anvil, tendencies, mass_fraction
    |-- precipitation_at_surface, non_anvil_large_scale
    `-- gfdl1m_state: GFDL1MState
        |-- radar, fall_speed
        `-- fill_negative_tendency_cloud_macro, fill_negative_tendency_cloud_micro
```

The top-level categories hold fields written by both convection and
microphysics, along with shared inputs and related fields kept together.
[`ConvectionState`](pyMoist/convection/state.py) holds fields written by
convection, including shallow precipitation sources read by microphysics. The
`grid_data` substate groups grid-cell area, the Moist prologue's convective
fraction, and surface type.
[`MicrophysicsState`](pyMoist/microphysics/state.py) groups fields written by
multiple microphysics schemes, while
[`GFDL1MState`](pyMoist/microphysics/gfdl_1m/state.py) holds GFDL-specific
fields. Related fields remain grouped even when some members have fewer writers;
for example, all mixing ratios remain together in `PhysicsState`. Fields used by
both GFDL stages have one copy. The GFDL runtime passes a substate to a lower
stage only when that stage uses all of its fields. Each substate inherits from
NDSL's `State` class and can be allocated independently.

GF and UW still use their own state classes and have not yet been migrated to
`PhysicsState`. The GFDL bridge maps the implemented fields to the existing
MAPL states.

## Contributing

Couple things to consider when contributing:

- Your branch name must contain the word `dsl`, lower case. somewhere. Good rule of thumb is to call them `dsl/xxxxxx`.
- Run `pre-commit run --all-files` before committing for code guidelines coherency.
- The convention for PR names is `[DSL] xxxx` to distinguish from other/general GEOS PRs.
