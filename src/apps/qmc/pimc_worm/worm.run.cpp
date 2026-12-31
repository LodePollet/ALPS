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

int main(int argc, char** argv) {
    try {
        // Checked manually, independent of alps::params: when restoring
        // from a checkpoint, define_parameters() (and therefore any
        // CLI/INI override of an alps::params-defined parameter) never
        // runs, so "force reset statistics on restore" cannot be an
        // ordinary --key=value parameter. See
        // docs/reset_statistics_on_restore.md.
        bool reset_statistics_flag = std::any_of(argv + 1, argv + argc,
            [](const char* a) { return std::string(a) == "--reset-statistics"; });

        std::cout << "# " << pimc_worm::code_name() << std::endl;
        print_copyright(std::cout);

        // Creates the parameters for the simulation, also from a pyalps
        // input file and with ALPS parameter names (alps_input.hpp)
        std::cout << "# Initializing parameters..." << std::endl;
        pimc_worm_input::command_line cl(argc, argv);
        alps::params parameters(cl.argc(), cl.argv(), "/parameters");
        pimc_worm_input::supply_input_file(parameters, cl.input_file());
        if (!parameters.is_restored()) {
            pimc_worm_input::supply_alps_names<LATTICE>(parameters);
        }

        // Define parameters BEFORE parsing
        pimc_worm::define_parameters(parameters);
        
        if (parameters.help_requested(std::cout)) {
            return 0;  // Use return instead of exit
        }

        // The simulation for the lattice's number of neighbors (worm.dispatch.hpp)
        return pimc_worm::with_zc(parameters, [&](auto zc) -> int {
            std::cout << "# Constructing worm..." << std::endl;
            worm<decltype(zc)::value> sim(parameters);

            // Get checkpoint and output files EXPLICITLY
            std::string checkpoint_file = parameters["checkpoint"].as<std::string>();
            std::string output_file = parameters["outputfile"].as<std::string>();

            // Restore from checkpoint if available
            if (parameters.is_restored()) {
                std::cout << "# Restoring checkpoint from " << checkpoint_file << std::endl;
                try {
                    sim.load(checkpoint_file);
                    if (reset_statistics_flag) {
                        std::cout << "# --reset-statistics given: resetting statistics" << std::endl;
                        sim.force_reset_statistics();
                    }
                }
                catch (const std::exception& e) {
                    std::cerr << "# ERROR restoring checkpoint: " << e.what() << std::endl;
                    return 1;
                }
            }
            else {
                sim.initialize();
            }

            std::cout << std::endl << "# Simulation parameters:" << std::endl;
            sim.print_params(std::cout);

            // Run the simulation
            std::cout << "# Running simulation..." << std::endl;
            sim.run(alps::stop_callback(size_t(parameters["runtimelimit"])));

            // Test configuration
            std::cout << "# Testing configuration..." << std::endl;
            try {
                sim.test_conf();
                std::cout << "# Configuration test passed." << std::endl;
            }
            catch (const std::exception& e) {
                std::cerr << "# ERROR in configuration test: " << e.what() << std::endl;
                return 1;
            }

            // Checkpoint the simulation
            std::cout << "# Saving checkpoint..." << std::endl;
            try {
                sim.save(checkpoint_file);
            }
            catch (const std::exception& e) {
                std::cerr << "# WARNING: Failed to save checkpoint: " << e.what() << std::endl;
                // Continue to save results anyway
            }

            // Collect and save results
            auto results = alps::collect_results(sim);

            std::cout << "# Result:" << std::endl;
            std::cout << results << std::endl;

            std::cout << "# Saving results to " << output_file << std::endl;
            try {
                alps::hdf5::archive ar(output_file, "w");
                ar["/parameters"] << parameters;
                ar["/simulation/results"] << results;
            }
            catch (const std::exception& e) {
                std::cerr << "# ERROR saving results: " << e.what() << std::endl;
                return 1;
            }

            std::cout << "# Simulation completed successfully.\n";
            return 0;
        });

    }
    catch (const std::exception& e) {
        std::cerr << "# FATAL ERROR: " << e.what() << std::endl;
        return 1;
    }
    catch (...) {
        std::cerr << "# FATAL ERROR: Unknown exception" << std::endl;
        return 1;
    }
    return 0;
}

