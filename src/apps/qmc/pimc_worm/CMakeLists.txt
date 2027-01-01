# Copyright (C) 2021-2026 by Jonas Greitemann, Nicolas Sadoune and Lode Pollet
# ALPS Project: https://alps.comp-phys.org/
# SPDX-License-Identifier: MIT

# Path integral Monte Carlo with worm-type updates for Bose-Hubbard and XXZ
# models, imported from https://github.com/LodePollet/worm; see README.md.

# The lattice sets the maximum coordination number that sizes every diagram
# element, so it is chosen at compile time: one executable per lattice.
# "alps" builds pimc_worm_alps, which reads any lattice of the ALPS lattice
# library with at most 12 neighbors of a site: it is compiled for several
# coordination numbers and runs the smallest that fits (worm.dispatch.hpp).
set(PIMC_WORM_LATTICES chain square cubic ladder triangular honeycomb alps
  CACHE STRING "Lattices for which pimc_worm executables are built")
set(_pimc_worm_zc_values 2 3 4 6 8 12)  # the cases of pimc_worm::with_zc
set(PIMC_WORM_DSTRUC LIST CACHE STRING
  "pimc_worm diagram data structure: AVL, LIST or LIST_STACK")
set_property(CACHE PIMC_WORM_DSTRUC PROPERTY STRINGS AVL LIST LIST_STACK)
option(PIMC_WORM_CWINDOW "pimc_worm: canonical window for the Green's function" OFF)
option(PIMC_WORM_MATSUBARA "pimc_worm: G(k,omega_n) and binned G(k=0,tau) measurements" OFF)
option(PIMC_WORM_DEBUG "pimc_worm: check the configuration after every update" OFF)
option(PIMC_WORM_ED_TESTS "pimc_worm: test the inputs of test/*/parameter_files against their exact diagonalization (about an hour)" OFF)

# lattice.hpp uses Eigen, which ALPS treats as optional (see src/alps/CMakeLists.txt).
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
# PIMC_WORM_ZCMAX fixed the coordination number of pimc_worm_alps; it now
# chooses it at run time.
if(DEFINED PIMC_WORM_ZCMAX)
  if(NOT PIMC_WORM_ZCMAX STREQUAL "6")
    message(FATAL_ERROR "PIMC_WORM_ZCMAX was removed: pimc_worm_alps chooses the coordination number at "
      "run time, up to 12. Remove it from the build cache (cmake -U PIMC_WORM_ZCMAX).")
  endif()
  unset(PIMC_WORM_ZCMAX CACHE)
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

set(_pimc_worm_targets "")
foreach(lattice IN LISTS PIMC_WORM_LATTICES)
  if(NOT lattice MATCHES "^(chain|square|cubic|ladder|triangular|honeycomb|alps)$")
    message(FATAL_ERROR "Unknown pimc_worm lattice ${lattice}")
  endif()
  set(impl pimc_worm_${lattice}_impl)
  if(lattice STREQUAL "alps")
    set(definitions LATTICE=alps_lattice PIMC_WORM_ALPS_LATTICE ${_pimc_worm_definitions})
    # one translation unit for each coordination number, compiled in parallel
    add_library(${impl} STATIC worm.parameters.cpp)
    foreach(zc IN LISTS _pimc_worm_zc_values)
      add_library(${impl}_zc${zc} OBJECT worm.instance.cpp)
      target_compile_definitions(${impl}_zc${zc} PRIVATE ${definitions} PIMC_WORM_ZC=${zc})
      target_link_libraries(${impl}_zc${zc} PRIVATE ALPS::alps Eigen3::Eigen)
      target_sources(${impl} PRIVATE $<TARGET_OBJECTS:${impl}_zc${zc}>)
    endforeach()
  else()
    set(definitions LATTICE=${lattice} ${_pimc_worm_definitions})
    add_library(${impl} STATIC worm.instance.cpp worm.parameters.cpp)
  endif()
  target_compile_definitions(${impl} PUBLIC ${definitions})
  target_link_libraries(${impl} PUBLIC ALPS::alps Eigen3::Eigen)

  add_executable(pimc_worm_${lattice} worm.run.cpp)
  target_link_libraries(pimc_worm_${lattice} PRIVATE ${impl})
  list(APPEND _pimc_worm_targets pimc_worm_${lattice})

  if(ALPS_ENABLE_MPI)
    add_executable(pimc_worm_${lattice}_mpi worm.run_mpi.cpp)
    target_link_libraries(pimc_worm_${lattice}_mpi PRIVATE ${impl})
    list(APPEND _pimc_worm_targets pimc_worm_${lattice}_mpi)
  endif()
endforeach()
alps_install_applications(${_pimc_worm_targets})

# Compares the hand-written lattices with their ALPS lattice library
# counterparts, and checks the input in ALPS conventions (alps_input.hpp).
if(ALPS_BUILD_TESTING)
  add_executable(pimc_worm_lattice_test test/lattice_test.cpp)
  target_link_libraries(pimc_worm_lattice_test PRIVATE ALPS::alps Eigen3::Eigen)
  alps_add_gtest(pimc_worm_lattice_test COMPONENT pimc_worm)

  add_executable(pimc_worm_input_test test/input_test.cpp)
  target_link_libraries(pimc_worm_input_test PRIVATE ALPS::alps Eigen3::Eigen)
  alps_add_gtest(pimc_worm_input_test COMPONENT pimc_worm)

  add_executable(pimc_worm_random_streams_test test/random_streams_test.cpp)
  alps_add_gtest(pimc_worm_random_streams_test COMPONENT pimc_worm)

  # Several ranks with frequent periodic checkpoints: one file per rank.
  if(TARGET pimc_worm_chain_mpi AND MPIEXEC_EXECUTABLE)
    add_test(NAME pimc_worm.mpi_checkpoints.np4
      COMMAND "${CMAKE_COMMAND}" "-DMPIEXEC=${MPIEXEC_EXECUTABLE}" "-DNP_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        -DRANKS=4 "-DAPP=$<TARGET_FILE:pimc_worm_chain_mpi>"
        "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/test-work/mpi_checkpoints"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/test/mpi_checkpoints.cmake")
    set_tests_properties(pimc_worm.mpi_checkpoints.np4 PROPERTIES
      PROCESSORS 4 TIMEOUT 300 LABELS "pimc_worm;mpi")
  endif()

  # Short runs of pimc_worm_alps on an open and a periodic chain against exact
  # diagonalization (about 30 s).
  if(TARGET pimc_worm_alps_impl)
    add_executable(pimc_worm_open_chain_test test/open_chain_test.cpp)
    target_link_libraries(pimc_worm_open_chain_test PRIVATE pimc_worm_alps_impl)
    alps_add_gtest(pimc_worm_open_chain_test COMPONENT pimc_worm)
  endif()

  # pimc_worm_alps on a GRAPH, against exact diagonalization (about 10 s).
  if(TARGET pimc_worm_alps_impl)
    add_executable(pimc_worm_graph_test test/graph_test.cpp)
    target_link_libraries(pimc_worm_graph_test PRIVATE pimc_worm_alps_impl)
    alps_add_gtest(pimc_worm_graph_test COMPONENT pimc_worm)
  endif()

  # The inputs of test/*/parameter_files on each lattice against the exact
  # diagonalization next to them, minutes per input: test/ed_test.cpp, with
  # pimc_worm_alps; one test program per lattice, so that ctest -j runs them
  # in parallel. The canonical inputs run in a PIMC_WORM_CWINDOW build, the
  # others without it. Their own option, not ALPS_BUILD_EXTENSIVE_TESTS, keeps
  # them out of the weekly extensive CI job; ctest -L pimc_worm -LE extensive
  # leaves them out.
  if(PIMC_WORM_ED_TESTS AND NOT TARGET pimc_worm_alps_impl)
    message(FATAL_ERROR "PIMC_WORM_ED_TESTS runs pimc_worm_alps: add alps to PIMC_WORM_LATTICES")
  endif()
  if(PIMC_WORM_ED_TESTS)
    foreach(lattice chain square cubic ladder triangular honeycomb)
      add_executable(pimc_worm_ed_${lattice}_test test/ed_test.cpp)
      target_link_libraries(pimc_worm_ed_${lattice}_test PRIVATE pimc_worm_alps_impl)
      target_compile_definitions(pimc_worm_ed_${lattice}_test PRIVATE PIMC_WORM_ED_LATTICE="${lattice}")
      alps_add_gtest(pimc_worm_ed_${lattice}_test COMPONENT pimc_worm LABELS extensive scientific TIMEOUT 1800)
    endforeach()
  endif()
endif()
