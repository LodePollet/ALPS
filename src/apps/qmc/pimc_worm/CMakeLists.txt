# Copyright (C) 2021-2026 by Jonas Greitemann, Nicolas Sadoune and Lode Pollet
# ALPS Project: https://alps.comp-phys.org/
# SPDX-License-Identifier: MIT

# Path integral Monte Carlo with worm-type updates for Bose-Hubbard and XXZ
# models, imported from https://github.com/LodePollet/worm; see README.md.

# One program, pimc_worm (pimc_worm_mpi with MPI), for every lattice of the
# ALPS lattice library with at most 12 neighbors of a site. The number of
# neighbors sizes every diagram element, so the simulation is compiled for
# several coordination numbers and runs the smallest that fits
# (worm.dispatch.hpp).
set(_pimc_worm_zc_values 2 3 4 6 8 12)  # the cases of pimc_worm::with_zc
set(PIMC_WORM_DSTRUC LIST CACHE STRING
  "pimc_worm diagram data structure: AVL, LIST or LIST_STACK")
set_property(CACHE PIMC_WORM_DSTRUC PROPERTY STRINGS AVL LIST LIST_STACK)
option(PIMC_WORM_CWINDOW "pimc_worm: canonical window for the Green's function" OFF)
option(PIMC_WORM_MATSUBARA "pimc_worm: G(k,omega_n) and binned G(k=0,tau) measurements" OFF)
option(PIMC_WORM_DEBUG "pimc_worm: check the configuration after every update" OFF)
option(PIMC_WORM_ED_TESTS "pimc_worm: test the inputs of test/*/parameter_files against their exact diagonalization (about an hour)" OFF)

# The winding vectors use Eigen, which ALPS treats as optional (see src/alps/CMakeLists.txt).
find_package(Eigen3 CONFIG QUIET)
if(NOT Eigen3_FOUND OR Eigen3_VERSION VERSION_LESS 3.3)
  message(STATUS "Eigen 3.3 or newer not found: pimc_worm is not built")
  return()
endif()

if(NOT PIMC_WORM_DSTRUC MATCHES "^(AVL|LIST|LIST_STACK)$")
  message(FATAL_ERROR "Unknown PIMC_WORM_DSTRUC ${PIMC_WORM_DSTRUC}")
endif()
set(_pimc_worm_definitions DSTRUC_${PIMC_WORM_DSTRUC})
# PIMC_WORM_UNIFORM=OFF selected per-site and per-bond couplings hard-coded in
# worm.cpp; the couplings are now set per site and bond type at run time.
if(DEFINED PIMC_WORM_UNIFORM AND NOT PIMC_WORM_UNIFORM)
  message(FATAL_ERROR "PIMC_WORM_UNIFORM was removed: pimc_worm sets its couplings per site and bond "
    "type at run time (t_hop0, t_hop1, ...; see src/apps/qmc/pimc_worm/README.md). "
    "Remove PIMC_WORM_UNIFORM from the build cache (cmake -U PIMC_WORM_UNIFORM).")
endif()
# PIMC_WORM_ZCMAX fixed the coordination number of pimc_worm_alps; pimc_worm
# chooses it at run time.
if(DEFINED PIMC_WORM_ZCMAX)
  if(NOT PIMC_WORM_ZCMAX STREQUAL "6")
    message(FATAL_ERROR "PIMC_WORM_ZCMAX was removed: pimc_worm chooses the coordination number at "
      "run time, up to 12. Remove it from the build cache (cmake -U PIMC_WORM_ZCMAX).")
  endif()
  unset(PIMC_WORM_ZCMAX CACHE)
endif()
# PIMC_WORM_LATTICES chose the programs with a lattice of their own
# (pimc_worm_chain, ...) and pimc_worm_alps; pimc_worm now runs every lattice.
if(DEFINED PIMC_WORM_LATTICES)
  if(NOT PIMC_WORM_LATTICES STREQUAL "chain;square;cubic;ladder;triangular;honeycomb;alps")
    message(FATAL_ERROR "PIMC_WORM_LATTICES was removed: pimc_worm runs every lattice of the ALPS lattice "
      "library, named with LATTICE (see src/apps/qmc/pimc_worm/README.md). Remove it from the build cache "
      "(cmake -U PIMC_WORM_LATTICES).")
  endif()
  unset(PIMC_WORM_LATTICES CACHE)
endif()
if(PIMC_WORM_CWINDOW)
  list(APPEND _pimc_worm_definitions CAN_WINDOW)
endif()
if(PIMC_WORM_MATSUBARA)
  list(APPEND _pimc_worm_definitions MATSUBARA_MEAS)
endif()
if(PIMC_WORM_DEBUG)
  list(APPEND _pimc_worm_definitions DEBUGMODE)
endif()

# one translation unit for each coordination number, compiled in parallel
add_library(pimc_worm_impl STATIC worm.parameters.cpp)
foreach(zc IN LISTS _pimc_worm_zc_values)
  add_library(pimc_worm_impl_zc${zc} OBJECT worm.instance.cpp)
  target_compile_definitions(pimc_worm_impl_zc${zc} PRIVATE ${_pimc_worm_definitions} PIMC_WORM_ZC=${zc})
  target_link_libraries(pimc_worm_impl_zc${zc} PRIVATE ALPS::alps Eigen3::Eigen)
  target_sources(pimc_worm_impl PRIVATE $<TARGET_OBJECTS:pimc_worm_impl_zc${zc}>)
endforeach()
target_compile_definitions(pimc_worm_impl PUBLIC ${_pimc_worm_definitions})
target_link_libraries(pimc_worm_impl PUBLIC ALPS::alps Eigen3::Eigen)

add_executable(pimc_worm worm.run.cpp)
target_link_libraries(pimc_worm PRIVATE pimc_worm_impl)
set(_pimc_worm_targets pimc_worm)
if(ALPS_ENABLE_MPI)
  add_executable(pimc_worm_mpi worm.run_mpi.cpp)
  target_link_libraries(pimc_worm_mpi PRIVATE pimc_worm_impl)
  list(APPEND _pimc_worm_targets pimc_worm_mpi)
endif()
alps_install_applications(${_pimc_worm_targets})

# Compares worm's former hand-written lattices (test/lattice.hpp) with their
# ALPS lattice library counterparts, and checks the input in ALPS conventions
# (alps_input.hpp).
if(ALPS_BUILD_TESTING)
  add_executable(pimc_worm_lattice_test test/lattice_test.cpp)
  target_link_libraries(pimc_worm_lattice_test PRIVATE ALPS::alps Eigen3::Eigen)
  alps_add_gtest(pimc_worm_lattice_test COMPONENT pimc_worm)

  add_executable(pimc_worm_input_test test/input_test.cpp)
  target_link_libraries(pimc_worm_input_test PRIVATE pimc_worm_impl)
  alps_add_gtest(pimc_worm_input_test COMPONENT pimc_worm)

  add_executable(pimc_worm_random_streams_test test/random_streams_test.cpp)
  alps_add_gtest(pimc_worm_random_streams_test COMPONENT pimc_worm)

  # Several ranks with frequent periodic checkpoints: one file per rank.
  if(TARGET pimc_worm_mpi AND MPIEXEC_EXECUTABLE)
    add_test(NAME pimc_worm.mpi_checkpoints.np4
      COMMAND "${CMAKE_COMMAND}" "-DMPIEXEC=${MPIEXEC_EXECUTABLE}" "-DNP_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        -DRANKS=4 "-DAPP=$<TARGET_FILE:pimc_worm_mpi>"
        "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/test-work/mpi_checkpoints"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/test/mpi_checkpoints.cmake")
    set_tests_properties(pimc_worm.mpi_checkpoints.np4 PROPERTIES
      PROCESSORS 4 TIMEOUT 300 LABELS "pimc_worm;mpi"
      ENVIRONMENT_MODIFICATION "ALPS_XML_PATH=set:${PROJECT_SOURCE_DIR}/src/alps/resources")
  endif()

  # Short runs on an open and a periodic chain against exact diagonalization
  # (about 30 s).
  add_executable(pimc_worm_open_chain_test test/open_chain_test.cpp)
  target_link_libraries(pimc_worm_open_chain_test PRIVATE pimc_worm_impl)
  alps_add_gtest(pimc_worm_open_chain_test COMPONENT pimc_worm)

  # Runs on a GRAPH, against exact diagonalization (about 10 s).
  add_executable(pimc_worm_graph_test test/graph_test.cpp)
  target_link_libraries(pimc_worm_graph_test PRIVATE pimc_worm_impl)
  alps_add_gtest(pimc_worm_graph_test COMPONENT pimc_worm)

  # The inputs of test/*/parameter_files on each lattice against the exact
  # diagonalization next to them, minutes per input: test/ed_test.cpp; one
  # test program per lattice, so that ctest -j runs them in parallel. The
  # canonical inputs run in a PIMC_WORM_CWINDOW build, the others without it. Their own option, not ALPS_BUILD_EXTENSIVE_TESTS, keeps
  # them out of the weekly extensive CI job; ctest -L pimc_worm -LE extensive
  # leaves them out.
  if(PIMC_WORM_ED_TESTS)
    foreach(lattice chain square cubic ladder triangular honeycomb)
      add_executable(pimc_worm_ed_${lattice}_test test/ed_test.cpp)
      target_link_libraries(pimc_worm_ed_${lattice}_test PRIVATE pimc_worm_impl)
      target_compile_definitions(pimc_worm_ed_${lattice}_test PRIVATE PIMC_WORM_ED_LATTICE="${lattice}")
      alps_add_gtest(pimc_worm_ed_${lattice}_test COMPONENT pimc_worm LABELS extensive scientific TIMEOUT 1800)
    endforeach()
  endif()
endif()
