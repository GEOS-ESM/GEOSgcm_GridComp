# pyMLINC

Python part of the machine-learned increment in `GEOS_mkiauGridComp`.

Building: pass `-DBUILD_WITH_PYMLINC=ON` to `cmake`. MAPL must be built with `-DMAPL_ENABLE_PYTHON=ON`, which provides `MAPL_PythonCall`.

## Pipeline

- `compute_ml_inc` in `GEOS_mkiauGridComp.F90` regrids the inputs to a 1-degree lat-lon grid, gathers them on the root rank and adds them to a `MAPL_PythonArgs`.
- The root rank calls `MAPL_PythonCall('pyMLINC.core', 'pyMLINC_run', ...)`. MAPL starts the interpreter on the first call and passes the arrays to Python as Fortran-ordered numpy views of shape `(x, y, z)` that share memory with Fortran (no copy).
- `pyMLINC_run` in `pyMLINC/core.py` declares its arguments with `MAPL_PythonCall.mapl_function`, so MAPL checks names, dtypes and shapes before the call. It runs `geos_state_bias.Processor` and writes the result into `dtdt` in place.
- Fortran scatters `dtdt` and regrids it back to the native grid.

## Running python

`lib/Python` of the install tree (which holds `pyMLINC`, `geos_state_bias` and MAPL's `MAPL_PythonCall`) must be on `PYTHONPATH`, and the Python environment needs numpy and torch. To check, run in that environment:

```python
import pyMLINC.core
```
