# GFDL One Moment Microphysics - GEOS Flavored

This is DSL port of the GFDL_1M scheme called from `GEOS_GFDL_1M_InterfaceMod.F90`.

Current with GOES version ported: v11.11.0+

Numerical regression tests can be found in `./tests/translate_tests/GFDL_1M` with a script to run them in `./tests/scripts/run_tests`.

All code required for the default v11.11.0 configuration has been ported. Other options may occasionally be ported. If an unsupported option is requested, the system will alert the user and prevent execution.

Last updated 2026/12

### Numerical validation

All translate tests can be found in `tests/translate_tests/microphysics/gfdl_1m`.

✅: Validates. 🟡: Validates with lenient threshold.  🔴: Doesn't validate. 🟣: Crashes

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

All orchestration tests occasionally fail due to a numerical bug in orchestration. Upon repair of this bug, orchestration tests are expected to pass.
