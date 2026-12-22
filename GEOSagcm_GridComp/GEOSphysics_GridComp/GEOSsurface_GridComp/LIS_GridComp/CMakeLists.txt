esma_set_this ()

# LIS_GridComp.F90 wraps LISF's core Fortran API directly
# (LIS_domain_init, LIS_surfaceModel_run, ...); no NUOPC/ESMF coupling
# layer is involved.

# The MAPL state specs come from LIS_StateSpecs.rc (via mapl_acg below).
# LIS_GridComp_thin.F90 is an uncompiled draft of the target design
# (ARCHITECTURE.md, section 8).
set (SRCS LIS_GridComp.F90 GeosLisTransfer.F90)

# LISF_cmake/ builds the `LIS` library target natively under CMake from
# @LISF's own source tree (see LISF_cmake/CMakeLists.txt for details).
add_subdirectory (LISF_cmake)

esma_add_library (${this}
  SRCS ${SRCS}
  DEPENDENCIES MAPL LIS
  TYPE SHARED
)

mapl_acg (${this} LIS_StateSpecs.rc
  IMPORT_SPECS EXPORT_SPECS
)

# Force the Fortran compiler driver as the linker -- otherwise CMake picks
# CXX (icpx) here, same as for LIS itself, and ESMF's link flags (e.g.
# -cxxlib, -threads from esmf.mk) are meant for the Fortran/MPI driver.
set_target_properties (${this} PROPERTIES LINKER_LANGUAGE Fortran)

# Baselibs' HDF4/HDF-EOS2 static archives (libmfhdf.a, libdf.a, libhdfeos.a,
# libhdf5_fortran.a, ...), pulled in transitively via LIS, weren't built
# with -fPIC, so linking them into this SHARED library fails with
# "relocation R_X86_64_32 ... can not be used when making a shared object".
# -z notext tells the linker to allow the resulting text relocations
# instead of requiring PIC everywhere.
target_link_options (${this} PRIVATE -Wl,-z,notext)

add_subdirectory (tests EXCLUDE_FROM_ALL)
