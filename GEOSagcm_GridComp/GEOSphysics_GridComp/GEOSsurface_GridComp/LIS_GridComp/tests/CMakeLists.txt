set (exe test_lis_to_geos.x)

ecbuild_add_executable (
  TARGET ${exe}
  NOINSTALL
  SOURCES test_lis_to_geos.F90
  LIBS LIS_GridComp
)
set_target_properties (${exe} PROPERTIES LINKER_LANGUAGE Fortran)
add_dependencies (build-tests ${exe})

add_test (NAME LIS_GridComp.lis_to_geos.np1
  COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${exe}>
)
add_test (NAME LIS_GridComp.lis_to_geos.np2
  COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${exe}>
)
add_test (NAME LIS_GridComp.lis_to_geos.np2_empty
  COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${exe}> empty
)
add_test (NAME LIS_GridComp.lis_to_geos.np2_shared
  COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${exe}> shared
)

set_tests_properties (LIS_GridComp.lis_to_geos.np1 PROPERTIES LABELS "GEOS-LIS" PROCESSORS 1)
set_tests_properties (LIS_GridComp.lis_to_geos.np2 LIS_GridComp.lis_to_geos.np2_empty LIS_GridComp.lis_to_geos.np2_shared PROPERTIES LABELS "GEOS-LIS" PROCESSORS 2)
