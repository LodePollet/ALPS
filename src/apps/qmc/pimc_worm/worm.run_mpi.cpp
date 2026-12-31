/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 2021-2026 by Jonas Greitemann, Nicolas Sadoune and Lode Pollet
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#include "worm.dispatch.hpp"
#include "copyright.hpp"
#include "alps_input.hpp"
#include <iostream>
#include <stdexcept>
#include <algorithm>
#include <alps/mc/mpiadapter.hpp>

int main(int argc, char** argv) {
    alps::mpi::environment env(argc, argv);
    alps::mpi::communicator comm;
    const int rank = comm.rank();
    const bool is_master = (rank == 0);

    try {
        // Checked manually, independent of alps::params: when restoring
        // from a checkpoint, define_parameters() (and therefore any
        // CLI/INI override of an alps::params-defined parameter) never
        // runs, so "force reset statistics on restore" cannot be an
        // ordinary --key=value parameter. See
        // docs/reset_statistics_on_restore.md.
        bool reset_statistics_flag = std::any_of(argv + 1, argv + argc,
            [](const char* a) { return std::string(a) == "--reset-statistics"; });
        if (is_master) {
            std::cout << "# " << pimc_worm::code_name() << std::endl;
            print_copyright(std::cout);
            std::cout << "# Initializing parameters..." << std::endl;
        }

        // Parse parameters - all ranks get same parameters, also from a
        // pyalps input file and with ALPS parameter names (alps_input.hpp)
        pimc_worm_input::command_line cl(argc, argv, true);
        alps::params parameters(cl.argc(), cl.argv(), comm);
        pimc_worm_input::supply_input_file(parameters, cl.input_file());
        if (!parameters.is_restored()) {
            pimc_worm_input::supply_alps_names<LATTICE>(parameters);
        }
        // The parameters do not depend on ZC; worm<2> stands for any.
        alps::mcmpiadapter<worm<2>>::define_parameters(parameters);
        // Every rank simulates the disorder_file that rank 0 read.
        if (!parameters.is_restored()) {
            std::string disorder = parameters["disorder"].as<std::string>();
            alps::mpi::broadcast(comm, disorder, 0);
            parameters["disorder"] = disorder;
        }

        // Check help on all ranks, exit cleanly
        if (parameters.help_requested(std::cout)) {
            return 0;  // All ranks exit together (before any MPI ops)
        }

        // The simulation for the lattice's number of neighbors (worm.dispatch.hpp)
        return pimc_worm::with_zc(parameters, [&](auto zc) -> int {
            if (is_master) {
                std::cout << "# Constructing worm on rank " << rank << std::endl;
            }

            alps::mcmpiadapter<worm<decltype(zc)::value>> sim(parameters, comm);

            // Checkpoint file names
            std::string checkpoint_file = parameters["checkpoint"].as<std::string>();
            if (!is_master) checkpoint_file += "." + std::to_string(rank);
            sim.set_checkpoint_file(checkpoint_file);  // also for the periodic checkpoints

            if (parameters.is_restored()) {
                std::cout << "# Restoring checkpoint from " << checkpoint_file 
                          << " on rank " << rank << std::endl;
                try {
                    sim.load(checkpoint_file);
                    if (reset_statistics_flag) {
                        if (is_master) std::cout << "# --reset-statistics given: resetting statistics" << std::endl;
                        sim.force_reset_statistics();
                    }
                }
                catch (const std::exception& e) {
                    std::cerr << "# ERROR on rank " << rank << " loading checkpoint: "
                              << e.what() << std::endl;
                    env.abort(1);
                }
            }
            else {
                sim.initialize();
            }

            if (is_master) {
                std::cout << std::endl << "# Simulation parameters:" << std::endl;
                sim.print_params(std::cout);
            }

            if (is_master) {
                std::cout << "# Running simulation..." << std::endl;
            }

            // All ranks run together
            sim.run(alps::stop_callback(size_t(parameters["runtimelimit"])));

            // Test configuration - all ranks must complete
            if (is_master) {
                std::cout << "# Testing configuration..." << std::endl;
            }
            try {
                sim.test_conf();
            }
            catch (const std::exception& e) {
                std::cerr << "# ERROR on rank " << rank << " in test_conf: " 
                          << e.what() << std::endl;
                env.abort(1);  // Coordinate abort across all ranks
            }

            if (is_master) {
                std::cout << "# Saving checkpoints..." << std::endl;
            }
            try {
                sim.save(checkpoint_file);
            }
            catch (const std::exception& e) {
                std::cerr << "# WARNING on rank " << rank << " saving checkpoint: " 
                          << e.what() << std::endl;
                // Continue to results collection
            }

            // Collective operation - all ranks must participate
            auto results = alps::collect_results(sim);

            if (is_master) {
                std::cout << "# Simulation ran for " << results["Total_Energy"].count() 
                          << " steps." << std::endl;
                std::cout << "# Result:" << std::endl;
                std::cout << results << std::endl;

                std::string output_file = parameters["outputfile"].as<std::string>();
                try {
                    std::cout << "# Saving results to " << output_file << std::endl;
                    alps::hdf5::archive ar(output_file, "w");
                    ar["/parameters"] << parameters;
                    ar["/simulation/results"] << results;
                    std::cout << "# Finished successfully.\n";
                }
                catch (const std::exception& e) {
                    std::cerr << "# ERROR saving results: " << e.what() << std::endl;
                    return 1;
                }
            }

            return 0;
        });

    }
    catch (const std::exception& e) {
        std::cerr << "# FATAL ERROR on rank " << rank << ": " << e.what() << std::endl;
        env.abort(1);
    }
    catch (...) {
        std::cerr << "# FATAL ERROR on rank " << rank << ": Unknown exception" << std::endl;
        env.abort(1);
    }
    return 0;
}
