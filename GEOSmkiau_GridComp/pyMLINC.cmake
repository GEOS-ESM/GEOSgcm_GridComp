message(STATUS "Building pyMLINC with MAPL_PythonCall")

# Standalone test of the Fortran to pyMLINC call
ecbuild_add_executable(
  TARGET pymlinc-driver
  SOURCES pyMLINC/driver/driver.F90
  LIBS MAPL.python_call NetCDF::NetCDF_Fortran)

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
