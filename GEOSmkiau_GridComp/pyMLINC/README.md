# pyMLINC

pyMLINC computes a machine-learned temperature increment (`DTDT_ML`) for `GEOS_mkiauGridComp`. The Fortran side calls the Python function `pyMLINC.core.run` through MAPL's `MAPL_PythonCall`.

## Building

Configure with `-DBUILD_WITH_PYMLINC=ON`. MAPL must be built with `-DMAPL_ENABLE_PYTHON=ON`, which provides the `MAPL.python_call` target; without it, configuration stops with an error.

The build installs `pyMLINC` and `geos_state_bias` (from the `@geos_state_bias` submodule) to `lib/Python`, next to MAPL's `MAPL_PythonCall` package, and builds the `pymlinc-driver` executable.

## Pipeline

- `compute_ml_inc` in `GEOS_mkiauGridComp.F90` regrids `U`, `V`, `TV`, `QV`, `QLTOT`, `QITOT`, `QRTOT`, `QSTOT`, `QGTOT` and `PS` to a 360x181 lat-lon grid with 181 levels and gathers them on root.
- On root, it adds the arrays and the output `dtdt` to a `MAPL_PythonArgs` with `MAPL_PythonAddArg` and calls `MAPL_PythonCall('pyMLINC.core', 'run', args)`.
- The arrays reach Python as numpy views of the Fortran memory, without a copy: inputs are read-only, `dtdt` (declared `intent="out"`) is writable.
- `run` transposes the inputs to the (level, lat, lon) layout `geos_state_bias.processor.Processor` expects, predicts, and writes the transposed result into `dtdt`.
- Root scatters `dtdt` back, regrids it to the native grid and fills the `DTDT_ML` export.

## Running

At run time, `lib/Python` of the install must be on `PYTHONPATH`, and the Python environment needs numpy, cffi, torch and the other imports of `geos_state_bias`. The model checkpoints are read from the `ckpt_root_path` set in `pyMLINC/core.py`.

`pymlinc-driver` (Fortran, through `MAPL_PythonCall`) and `driver/driver.py` (Python, directly) read `U`, `V`, `T`, `QV`, `QL`, `QI`, `QR`, `QS`, `QG` (360x181x181) and `PS` (360x181) from the `geosgcm_prog` file whose path is set in each driver, call `pyMLINC.core.run` with them and print the sum, minimum and maximum of `dtdt`, to test the call outside the model.
