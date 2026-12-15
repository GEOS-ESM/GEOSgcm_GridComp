esma_set_this()

set(srcs
  IAU_GridCompMod.F90
  GEOS_mkiauGridComp.F90
  DFI_GridComp.F90
  mkiau_specmod.F90
  mkiau_taper.F90
  DynVec_GridComp.F90)

if (BUILD_WITH_PYMLINC)
  if (NOT TARGET MAPL.python_call)
    message(FATAL_ERROR "BUILD_WITH_PYMLINC needs MAPL built with MAPL_ENABLE_PYTHON=ON")
  endif ()
  add_compile_definitions(-DHAS_PYMLINC)
  include(pyMLINC.cmake)
  set(dependencies MAPL.python_call)
endif ()

set(dependencies
  ${dependencies}
  MAPL_cfio_r4
  NCEP_sp_r4i4
  GEOS_Shared
  GMAO_mpeu
  MAPL
  FVdycoreCubed_GridComp
  ESMF::ESMF
  NetCDF::NetCDF_Fortran)

esma_add_library(${this} SRCS ${srcs} DEPENDENCIES ${dependencies})
