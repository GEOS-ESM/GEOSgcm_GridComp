esma_set_this()

set(srcs
  IAU_GridCompMod.F90
  GEOS_mkiauGridComp.F90
  DFI_GridComp.F90
  mkiau_specmod.F90
  DynVec_GridComp.F90)

if (BUILD_WITH_PYMLINC)
  # pyMLINC is called through MAPL_PythonCall, which exists only in a MAPL
  # built with MAPL_ENABLE_PYTHON=ON. MAPL does not export that option, so
  # with an external MAPL it is undefined here and not checked.
  if (DEFINED MAPL_ENABLE_PYTHON AND NOT MAPL_ENABLE_PYTHON)
    message(FATAL_ERROR "BUILD_WITH_PYMLINC needs MAPL built with MAPL_ENABLE_PYTHON=ON")
  endif ()
  add_compile_definitions(-DHAS_PYMLINC)
  include(pyMLINC.cmake)
endif ()

set(dependencies
  MAPL_cfio_r4
  NCEP_sp_r4i4
  GEOS_Shared
  GMAO_mpeu
  MAPL
  FVdycoreCubed_GridComp
  ESMF::ESMF
  NetCDF::NetCDF_Fortran)

esma_add_library(${this} SRCS ${srcs} DEPENDENCIES ${dependencies})
