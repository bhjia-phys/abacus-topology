abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)
AddTest(
  TARGET MODULE_RI_dm_mixing_test
  LIBS parameter base device
  SOURCES dm_mixing_test.cpp ../mix_dmk_2d.cpp
)
AddTest(
  TARGET MODULE_RI_ri_cv_io_test
  LIBS base device parameter
  SOURCES ri_cv_io_test.cpp
)
if(ENABLE_LCAO)
  AddTest(
    TARGET MODULE_RI_exx_spin_pair_test
    LIBS base parameter device
    SOURCES exx_spin_pair_test.cpp
  )
  AddTest(
    TARGET MODULE_RI_exx_distribution_test
    LIBS base parameter device
    SOURCES exx_distribution_test.cpp
            ../exx_distribution.cpp
            ../../../source_base/test/mpi_test_main.cpp
  )
  if(ENABLE_MPI)
    add_test(
      NAME MODULE_RI_exx_distribution_mpi
      COMMAND mpirun -np 4 ./MODULE_RI_exx_distribution_test
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    set_tests_properties(MODULE_RI_exx_distribution_mpi PROPERTIES PROCESSORS 4)
  endif()
  AddTest(
    TARGET MODULE_RI_lri_cv_test
    LIBS base parameter device
    SOURCES lri_cv_cache_test.cpp
            ../../../source_basis/module_ao/orb_atomic_lm.cpp
  )
  target_compile_options(MODULE_RI_lri_cv_test PRIVATE -ffunction-sections -fdata-sections)
  target_link_options(MODULE_RI_lri_cv_test PRIVATE -Wl,--gc-sections)
endif()
add_executable(MODULE_RI_ewald_tail_utils_test ewald_tail_utils_test.cpp)
install(TARGETS MODULE_RI_ewald_tail_utils_test DESTINATION ${CMAKE_BINARY_DIR}/tests)
add_test(
  NAME MODULE_RI_ewald_tail_utils_test
  COMMAND ./MODULE_RI_ewald_tail_utils_test
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_executable(MODULE_RI_gaussian_abfs_cutoff_test gaussian_abfs_cutoff_test.cpp)
install(TARGETS MODULE_RI_gaussian_abfs_cutoff_test DESTINATION ${CMAKE_BINARY_DIR}/tests)
add_test(
  NAME MODULE_RI_gaussian_abfs_cutoff_test
  COMMAND ./MODULE_RI_gaussian_abfs_cutoff_test
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_executable(MODULE_RI_gaussian_abfs_2d_integrals_test gaussian_abfs_2d_integrals_test.cpp)
install(TARGETS MODULE_RI_gaussian_abfs_2d_integrals_test DESTINATION ${CMAKE_BINARY_DIR}/tests)
add_test(
  NAME MODULE_RI_gaussian_abfs_2d_integrals_test
  COMMAND ./MODULE_RI_gaussian_abfs_2d_integrals_test
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_executable(MODULE_RI_ewald_gaussian_cutoff_test ewald_gaussian_cutoff_test.cpp)
install(TARGETS MODULE_RI_ewald_gaussian_cutoff_test DESTINATION ${CMAKE_BINARY_DIR}/tests)
add_test(
  NAME MODULE_RI_ewald_gaussian_cutoff_test
  COMMAND ./MODULE_RI_ewald_gaussian_cutoff_test
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_executable(
  MODULE_RI_direct_2d_coulomb_test
  direct_2d_coulomb_test.cpp
  ../direct_2d_coulomb.cpp
)
target_include_directories(MODULE_RI_direct_2d_coulomb_test PRIVATE ${CMAKE_SOURCE_DIR}/source)
target_link_libraries(MODULE_RI_direct_2d_coulomb_test PRIVATE base ${math_libs} device parameter)
install(TARGETS MODULE_RI_direct_2d_coulomb_test DESTINATION ${CMAKE_BINARY_DIR}/tests)
add_test(
  NAME MODULE_RI_direct_2d_coulomb_test
  COMMAND ./MODULE_RI_direct_2d_coulomb_test
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_executable(
  MODULE_RI_direct_3d_coulomb_test
  direct_3d_coulomb_test.cpp
  ../direct_2d_coulomb.cpp
)
target_include_directories(MODULE_RI_direct_3d_coulomb_test PRIVATE ${CMAKE_SOURCE_DIR}/source)
target_link_libraries(MODULE_RI_direct_3d_coulomb_test PRIVATE base ${math_libs} device parameter)
install(TARGETS MODULE_RI_direct_3d_coulomb_test DESTINATION ${CMAKE_BINARY_DIR}/tests)
add_test(
  NAME MODULE_RI_direct_3d_coulomb_test
  COMMAND ./MODULE_RI_direct_3d_coulomb_test
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
if(ENABLE_MPI)
  add_executable(MODULE_RI_ewald_mpi_distribution_test ewald_mpi_distribution_test.cpp)
  target_link_libraries(MODULE_RI_ewald_mpi_distribution_test PRIVATE MPI::MPI_CXX)
  install(TARGETS MODULE_RI_ewald_mpi_distribution_test DESTINATION ${CMAKE_BINARY_DIR}/tests)
  add_test(
    NAME MODULE_RI_ewald_mpi_distribution_test_parallel
    COMMAND mpirun -np 4 ./MODULE_RI_ewald_mpi_distribution_test
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
  )
endif()

add_executable(MODULE_RI_exx_abfs_ctor_orbs_test exx_abfs_ctor_orbs_test.cpp)
target_include_directories(MODULE_RI_exx_abfs_ctor_orbs_test PRIVATE ${CMAKE_SOURCE_DIR})
install(TARGETS MODULE_RI_exx_abfs_ctor_orbs_test DESTINATION ${CMAKE_BINARY_DIR}/tests)
add_test(
  NAME MODULE_RI_exx_abfs_ctor_orbs_test
  COMMAND ./MODULE_RI_exx_abfs_ctor_orbs_test
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
