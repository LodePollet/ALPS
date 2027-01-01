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

// The parameters of pimc_worm, which do not depend on ZC: they are defined
// before the lattice, and so ZC, is known.

#include "worm.hpp"
#include "disorder.hpp"

#include <alps/params/convenience_params.hpp>

std::string pimc_worm::code_name() {
    return "Simulation of the Bose-Hubbard or the XXZ model with the worm algorithm";
}

// Defines the parameters for the worm simulation
void pimc_worm::define_parameters(alps::params & parameters) {
    alps_lattice::refuse_worm_names(parameters);
    // If the parameters are restored, they are already defined
    if (parameters.is_restored()) {
        return;
    }
    
    // Adds the parameters of the base class
    alps::mcbase::define_parameters(parameters);
    // Adds the convenience parameters (for save/load)
    // followed by the worm specific parameters
    alps::define_convenience_parameters(parameters)
        .description(pimc_worm::code_name())
        .define<size_t>("runtimelimit",         60,      "run time limit in seconds")
        .define<double>("beta",                 1.0,     "inverse temperature")
        .define<int>("sweeps",                  1000,    "maximum number of sweeps")
        .define<int>("thermalization",          200,     "number of sweeps for thermalization")
        .define<size_t>("seed",                 91,      "seed for random number generation")
        .define<double>("E_off",                1.0,     "energy offset (technical parameter in move update")
        .define<double>("C_worm",               2.0,     "weight factor of worm configurations vs diagonal configurations (technical parameter in insertworm/glueworm updates")
        .define<int>("canonical",               -1,       "-1 for grand-canonical measurement; a positive number indicates the canonical measurement at this value")
        .define<unsigned long>("Ntest",         10000,    "test configuration after this number of updates "  )
        .define<unsigned long>("Nsave",         100000,   "save configuration after this number of updates"   )
        .define<size_t>("Nmeasure",             1,        "measure O(1) observables after this number of updates"   )
        .define<size_t>("Nmeasure2",            1,        "measure O(N) observables after this number of updates"   )
        .define<double>("p_insertworm",         1.0,      "update probability to insert worm in diagonal configuration")
        .define<double>("p_moveworm",           0.3,      "update probability to move worm head around")
        .define<double>("p_insertkink",         0.2,      "update probability to insert kink at position of worm head")
        .define<double>("p_deletekink",         0.2,      "update probability tp remove kink at position of worm head")
        .define<double>("p_glueworm",           0.3,      "update_probability to glue worm head and tail together and go back to diagonal configuration")
        .define<double>("dtol_scale",           1.0,      "multiplier applied to the automatically computed floating-point time tolerance dtol (increase to mitigate rare chronology round-off errors)");

  
  
  alps_lattice::define_parameters(parameters);
  model::define_parameters(parameters);

  // The file is read once, at the start: its text is kept as a parameter, so
  // the run and its checkpoint keep the couplings even if the file changes.
  if (parameters.supplied("disorder"))
    throw std::runtime_error("disorder is set from disorder_file; give disorder_file");
  parameters.define<std::string>("disorder_file", "", "text file with the couplings of single sites and bonds")
            .define<std::string>("disorder", "", "the contents of disorder_file at the start of the run");
  if (!parameters["disorder_file"].as<std::string>().empty())
    parameters["disorder"] = pimc_worm_disorder::read_file(parameters["disorder_file"].as<std::string>());

#ifdef MATSUBARA_MEAS
  parameters.define<size_t>("Nfreq", 0, "number of non-negative bosonic Matsubara frequencies n for G(k,omega_n); 0 disables measurement");
  parameters.define<size_t>("Ntau_bins", 0, "number of imaginary-time bins over [0,beta) for the direct binned G(k=0,tau) diagnostic; 0 disables measurement");
#endif

  std::string ModelClassifierName = parameters["model"].as<std::string>();
  if ( ModelClassifierName == "BoseHubbard" ) {
    BoseHubbard::define_custom_model_parameters(parameters);
  }
  else if ( ModelClassifierName == "XXZ" ) {
    XXZ::define_custom_model_parameters(parameters);
  }
  else {
    throw std::runtime_error("Invalid Model \"" + ModelClassifierName + "\"");
  }

}
