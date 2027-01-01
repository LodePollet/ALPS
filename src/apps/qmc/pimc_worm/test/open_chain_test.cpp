/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 2026 by Lode Pollet
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

// Runs pimc_worm_alps on four-site soft-core Bose-Hubbard chains, ALPS's
// open chain lattice and chain lattice, and compares with exact diagonalization. On the open chain the
// end sites have one neighbor and the others two, which exercises the
// coordination-number factors of INSERTKINK/DELETEKINK: before the DELETEKINK
// fix the kinetic energy here was -1.620 instead of -1.548, about 20
// standard errors at this run length.
//
// H = -t sum_i (b_i^+ b_{i+1} + h.c.) + U/2 sum_i n_i (n_i - 1) - mu sum_i n_i
// on sites 0..3, n_i <= 3, t = 0.3, U = 1, mu = 0.5, T = 0.5 (the reproducer
// of ALPSim/ALPS#295); the exact grand-canonical averages below come from a
// full diagonalization of the 256 states.

#include "../worm.dispatch.hpp"

#include <alps/mc/api.hpp>
#include <alps/mc/stop_callback.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <string>
#include <vector>

namespace {

struct args {
    explicit args(std::vector<std::string> a) : strings(std::move(a)) {
        for (std::string& s : strings) pointers.push_back(&s[0]);
    }
    int argc() { return int(pointers.size()); }
    char** argv() { return pointers.data(); }
    std::vector<std::string> strings;
    std::vector<char*> pointers;
};

// Runs pimc_worm_alps on the parameters and returns its results.
alps::accumulators::result_set run(alps::params const& parameters) {
    alps::accumulators::result_set results;
    pimc_worm::with_zc(parameters, [&](auto zc) {
        worm<decltype(zc)::value> sim(parameters);
        sim.initialize();
        sim.run(alps::stop_callback(size_t(parameters["runtimelimit"])));
        ASSERT_GE(sim.fraction_completed(), 1.) << "the run stopped on its time limit";
        sim.test_conf();
        results = alps::collect_results(sim);
    });
    return results;
}

} // namespace

TEST(OpenChain, SoftCoreBosonsAgreeWithExactDiagonalization) {
    args a({"pimc_worm_open_chain_test",
            "--model=BoseHubbard", "--LATTICE=open chain lattice", "--L=4",
            "--t_hop=0.3", "--U_on=1.0", "--V_nn=0.0", "--mu=0.5", "--nmax=3", "--beta=2.0",
            "--thermalization=100000", "--sweeps=3000000", "--runtimelimit=600", "--seed=2026",
            "--Ntest=1000000", "--Nsave=1000000000000"});  // no checkpoint files
    alps::params parameters(a.argc(), a.argv());
    pimc_worm::define_parameters(parameters);
    ASSERT_FALSE(parameters.has_missing());

    const auto results = run(parameters);
    if (HasFatalFailure()) return;
    const struct { const char* name; double exact; } expected[] = {
        {"Kinetic_Energy",      -1.548107},
        {"Potential_Energy",    -0.792633},
        {"Total_Energy",        -2.340740},
        {"Number_of_particles",  4.915584},
    };
    for (const auto& e : expected) {
        const double mean = results[e.name].mean<double>();
        const double error = results[e.name].error<double>();
        EXPECT_GT(error, 0.) << e.name;
        EXPECT_LT(error, 0.02) << e.name << ": the run is too short to resolve the bias it guards against";
        EXPECT_LE(std::abs(mean - e.exact), 4 * error)
            << e.name << " = " << mean << " +/- " << error << ", exact " << e.exact;
    }
}

// The density matrix of a periodic four-site soft-core chain, where a site is
// at the highest occupation nmax = 2 with probability 0.398. Its same-site
// entry <b+_0 b_0> is the density. Before the fix of the same-site estimator
// it was short by (nmax / 2) P(n = nmax), 0.927 instead of 1.325: at nmax a
// worm can only be b+ b, and that one had counted half.
//
// H = -t sum_i (b_i^+ b_{i+1} + h.c.) + U/2 sum_i n_i (n_i - 1) - mu sum_i n_i
// with t = 0.5, U = 1, mu = 1, n_i <= 2, T = 0.5; the exact values below come
// from a full diagonalization of the 81 states.
TEST(PeriodicChain, DensityMatrixAgreesWithExactDiagonalization) {
    args a({"pimc_worm_open_chain_test",
            "--model=BoseHubbard", "--LATTICE=chain lattice", "--L=4",
            "--t_hop=0.5", "--U_on=1.0", "--V_nn=0.0", "--mu=1.0", "--nmax=2", "--beta=2.0",
            "--thermalization=100000", "--sweeps=2000000", "--Nmeasure2=20", "--runtimelimit=600",
            "--seed=2027", "--Ntest=1000000", "--Nsave=1000000000000"});  // no checkpoint files
    alps::params parameters(a.argc(), a.argv());
    pimc_worm::define_parameters(parameters);
    ASSERT_FALSE(parameters.has_missing());

    const auto results = run(parameters);
    if (HasFatalFailure()) return;
    const auto mean = results["Density_Matrix"].mean<std::vector<double>>();
    const auto error = results["Density_Matrix"].error<std::vector<double>>();
    ASSERT_EQ(mean.size(), 4u);
    const double exact[] = {1.325471, 0.796459};  // distance 0 and 1
    for (size_t r = 0; r < 2; ++r) {
        EXPECT_GT(error[r], 0.) << "distance " << r;
        EXPECT_LT(error[r], 0.02) << "distance " << r << ": the run is too short to resolve the bias it guards against";
        EXPECT_LE(std::abs(mean[r] - exact[r]), 4 * error[r])
            << "Density_Matrix at distance " << r << " = " << mean[r] << " +/- " << error[r] << ", exact " << exact[r];
    }
}
