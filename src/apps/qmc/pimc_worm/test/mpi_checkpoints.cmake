# Copyright (C) 2026 by Lode Pollet
# SPDX-License-Identifier: MIT
#
# Runs pimc_worm_chain_mpi on several ranks with frequent periodic
# checkpoints and requires a clean exit and one checkpoint file per rank.
# The periodic checkpoint used to go to the same file on every rank; with
# four ranks and the default Nsave, 4 of 10 runs aborted, and with
# Nsave = 1000 (hundreds of saves per rank) the ranks collide every time.
#
#   cmake -DMPIEXEC=<mpiexec> -DNP_FLAG=<-n> -DRANKS=4 -DAPP=<pimc_worm_chain_mpi>
#         -DWORK_DIR=<dir> -P mpi_checkpoints.cmake

foreach(var MPIEXEC NP_FLAG RANKS APP WORK_DIR)
  if(NOT DEFINED ${var})
    message(FATAL_ERROR "${var} is not set")
  endif()
endforeach()

file(REMOVE_RECURSE "${WORK_DIR}")
file(MAKE_DIRECTORY "${WORK_DIR}")
file(WRITE "${WORK_DIR}/job.ini" [=[
model = "BoseHubbard"
Lx = 4
Ly = 1
Lz = 1
pbcx = 0
pbcy = 0
pbcz = 0
t_hop = 0.3
U_on = 1.0
V_nn = 0.0
mu = 0.5
nmax = 3
beta = 2.0
thermalization = 10000
sweeps = 400000
runtimelimit = 300
seed = 7
Nsave = 1000
Ntest = 100000
]=])

execute_process(COMMAND "${MPIEXEC}" ${NP_FLAG} ${RANKS} "${APP}" job.ini
  WORKING_DIRECTORY "${WORK_DIR}"
  RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE output)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "${APP} on ${RANKS} ranks failed (${status}):\n${output}")
endif()

set(expected "${WORK_DIR}/job.clone.h5" "${WORK_DIR}/job.out.h5")
math(EXPR last "${RANKS} - 1")
foreach(rank RANGE 1 ${last})
  list(APPEND expected "${WORK_DIR}/job.clone.h5.${rank}")
endforeach()
foreach(file IN LISTS expected)
  if(NOT EXISTS "${file}")
    message(FATAL_ERROR "missing ${file} after the run")
  endif()
endforeach()
