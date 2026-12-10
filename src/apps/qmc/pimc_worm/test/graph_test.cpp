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

// pimc_worm_alps on a GRAPH from the ALPS lattice library, which has no
// lattice directions: winding numbers and Stiffness are not measured, the
// rest is. The graph is a "kite", a triangle 0-1-2 with a site 3 bonded to
// site 2: a frustrated loop and coordination numbers 1, 2, 2 and 3.
// pimc_worm_alps used to stop on any GRAPH ("dimension 1 to 3, not 0", or
// "both GRAPH and LATTICE were specified" with GRAPH=...).
//
// H = -t sum_<ij> (b_i^+ b_j + h.c.) + U/2 sum_i n_i (n_i - 1) - mu sum_i n_i
// with n_i <= 2, t = 0.5, U = 2, mu = 1, T = 0.5; the exact grand-canonical
// averages below come from a full diagonalization of the 81 states.

#include "../worm.hpp"

#include <alps/hdf5/archive.hpp>
#include <alps/mc/api.hpp>
#include <alps/mc/stop_callback.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include <unistd.h>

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

// A lattice library with the kite, the kite stating a dimension, and a graph
// with a site without bonds.
std::filesystem::path write_library(std::filesystem::path const& dir) {
    std::filesystem::create_directories(dir);
    std::filesystem::path const file = dir / "graphs.xml";
    std::ofstream(file) << R"(<LATTICES>
<GRAPH name="kite" vertices="4">
  <EDGE type="0" source="1" target="2"/>
  <EDGE type="0" source="2" target="3"/>
  <EDGE type="0" source="3" target="1"/>
  <EDGE type="0" source="3" target="4"/>
</GRAPH>
<GRAPH name="kite with a dimension" vertices="4" dimension="2">
  <EDGE type="0" source="1" target="2"/>
  <EDGE type="0" source="2" target="3"/>
  <EDGE type="0" source="3" target="1"/>
  <EDGE type="0" source="3" target="4"/>
</GRAPH>
<GRAPH name="kite with a lone site" vertices="5">
  <EDGE type="0" source="1" target="2"/>
  <EDGE type="0" source="2" target="3"/>
  <EDGE type="0" source="3" target="1"/>
  <EDGE type="0" source="3" target="4"/>
</GRAPH>
</LATTICES>
)";
    return file;
}

std::filesystem::path work_dir() {
    return std::filesystem::temp_directory_path() / ("pimc_worm_graph_test_" + std::to_string(::getpid()));
}

alps_lattice make_lattice(std::filesystem::path const& library, std::string const& key, std::string const& name) {
    args a({"pimc_worm_graph_test", "--LATTICE_LIBRARY=" + library.string(), "--" + key + "=" + name});
    alps::params p(a.argc(), a.argv());
    alps_lattice::define_parameters(p);
    return alps_lattice(p);
}

} // namespace

// ALPS names a graph with GRAPH, or with LATTICE when the library has a
// graph of that name; both give one cell of all sites and no directions,
// also for a graph that states a dimension.
TEST(Graph, IsReadUnderBothNames) {
    std::filesystem::path const library = write_library(work_dir());
    for (std::string const key : {"GRAPH", "LATTICE"}) {
        alps_lattice const g = make_lattice(library, key, "kite");
        EXPECT_EQ(make_lattice(library, key, "kite with a dimension").get_dim(), 0u) << key;
        EXPECT_EQ(g.get_dim(), 0u) << key;
        EXPECT_EQ(g.get_Nsites(), 4u) << key;
        EXPECT_EQ(g.get_nbasis(), 4u) << key;
        EXPECT_EQ(g.get_Nbonds(), 4u) << key;
        const size_t zc[] = {2, 2, 3, 1};
        for (int s = 0; s < 4; ++s) {
            EXPECT_EQ(g.get_zcoord(s), zc[s]) << key << " site " << s;
            for (size_t d = 0; d < g.get_zcoord(s); ++d)
                EXPECT_TRUE(g.winding_vector(s, d).isZero()) << key << " site " << s;
        }
    }
    std::filesystem::remove_all(work_dir());
}

// INSERTKINK picks one of a site's bonds; a site without any is refused.
TEST(Graph, SiteWithoutBondsIsRefused) {
    std::filesystem::path const library = write_library(work_dir());
    try {
        make_lattice(library, "GRAPH", "kite with a lone site");
        ADD_FAILURE() << "a site without bonds was accepted";
    }
    catch (std::runtime_error const& e) {
        EXPECT_NE(std::string(e.what()).find("site 4 has no bonds"), std::string::npos) << e.what();
    }
    std::filesystem::remove_all(work_dir());
}

// The run saves its checkpoint and results (a winding measurement of size 0
// could not be saved) and agrees with exact diagonalization.
TEST(Graph, SoftCoreBosonsAgreeWithExactDiagonalization) {
    std::filesystem::path const dir = work_dir();
    std::filesystem::path const library = write_library(dir);
    args a({"pimc_worm_graph_test", "--LATTICE_LIBRARY=" + library.string(), "--GRAPH=kite",
            "--model=BoseHubbard", "--t_hop=0.5", "--U_on=2.0", "--V_nn=0.0", "--mu=1.0", "--nmax=2", "--beta=2.0",
            "--thermalization=100000", "--sweeps=2000000", "--runtimelimit=600", "--seed=2026",
            "--Ntest=1000000", "--Nsave=1000000000000"});  // no periodic checkpoints
    alps::params parameters(a.argc(), a.argv());
    worm::define_parameters(parameters);
    ASSERT_FALSE(parameters.has_missing());

    worm sim(parameters);
    sim.initialize();
    sim.run(alps::stop_callback(size_t(parameters["runtimelimit"])));
    ASSERT_GE(sim.fraction_completed(), 1.) << "the run stopped on its time limit";
    sim.test_conf();

    sim.save((dir / "kite.clone.h5").string());
    const auto results = alps::collect_results(sim);
    {
        alps::hdf5::archive ar((dir / "kite.out.h5").string(), "w");
        ar["/parameters"] << parameters;
        ar["/simulation/results"] << results;
    }

    const struct { const char* name; double exact; } expected[] = {
        {"Kinetic_Energy",      -3.030053},
        {"Potential_Energy",    -2.627503},
        {"Total_Energy",        -5.657556},
        {"Number_of_particles",  4.468325},
    };
    for (const auto& e : expected) {
        const double mean = results[e.name].mean<double>();
        const double error = results[e.name].error<double>();
        EXPECT_GT(error, 0.) << e.name;
        EXPECT_LE(std::abs(mean - e.exact), 4 * error)
            << e.name << " = " << mean << " +/- " << error << ", exact " << e.exact;
    }
    std::filesystem::remove_all(dir);
}
