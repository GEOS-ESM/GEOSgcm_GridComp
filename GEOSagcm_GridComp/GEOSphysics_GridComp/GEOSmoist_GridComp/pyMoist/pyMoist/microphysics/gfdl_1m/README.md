# GFDL One Moment Microphysics - GEOS Flavored

This is DSL port of the GFDL_1M scheme called from `GEOS_GFDL_1M_InterfaceMod.F90`.

Last version ported: v11.11.0+

Note that only the GFDLMPV3 microphysics has been ported.

Numerical regression tests can be found in `./tests/translate_tests/GFDL_1M` with a script to run them in `./tests/scripts/run_tests`.

All code required for the default v11.11.0+ configuration has been ported. Other branches may occasionally be ported. If an unsupported option is specified, the system will alert the user and prevent execution.

Last updated 2026/12

### Numerical validation

All translate tests can be found in `tests/translate_tests/microphysics/gfdl_1m`.

✅: Validates. 🟡: Validates with threshold.  🔴: Doesn't validate. 🟣: Crashes

| Test                      | `GT4Py stencil mode` | `DaCe orchestration mode` |
| ------------------------- | :------------------: | :-----------------------: |
| GFDL1M                    |          ✅          |            🔴             |
| GFDL1M_Macrophysics       |          ✅          |            🔴             |
| GFDL1M_Microphysics       |          ✅          |            🔴             |
| GFDLMPV3_Config           |          ✅          |            🔴             |
| GFDLMPV3_IceCloud         |          ✅          |            🔴             |
| GFDLMPV3_MPFull           |          ✅          |            🔴             |
| GFDLMPV3_Sedimentation    |          ✅          |            🔴             |
| GFDLMPV3_SubgridProcesses |          ✅          |            🔴             |
| GFDLMPV3_WarmRain         |          ✅          |            🔴             |

Orchestration tested