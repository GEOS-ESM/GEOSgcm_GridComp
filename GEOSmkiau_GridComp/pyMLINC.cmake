message(STATUS "Building with pyMLINC (called through MAPL_PythonCall)")

# The Fortran side calls pyMLINC.core.pyMLINC_run through MAPL_PythonCall,
# so only the Python packages are installed here. lib/Python must be on
# PYTHONPATH at run time.
install(
  DIRECTORY pyMLINC/pyMLINC
  DESTINATION lib/Python
  USE_SOURCE_PERMISSIONS)
find_path(GEOS_STATE_BIAS_DIR processor.py HINTS ${CMAKE_CURRENT_SOURCE_DIR}/pyMLINC/*)
message(STATUS "GEOS STATE BIAS dir: ${GEOS_STATE_BIAS_DIR}")
install(
  FILES ${GEOS_STATE_BIAS_DIR}/processor.py
  DESTINATION lib/Python/geos_state_bias)
install(
  DIRECTORY ${GEOS_STATE_BIAS_DIR}/models ${GEOS_STATE_BIAS_DIR}/utils
  DESTINATION lib/Python/geos_state_bias
  USE_SOURCE_PERMISSIONS)
