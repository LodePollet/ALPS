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
//
// The "typed kite" gives its bonds and sites types, which select the
// couplings by their ALPS names t0, t1, t', U1, ...: bonds 0-1 and 2-0 of
// type 0, 1-2 of type 1, 2-3 of type 2, and site 3 of type 1, with
// t = 0.5 (type 0), t' = 0.2 (type 1), t2 = 0.8, V = 0.1, V1 = 0.3, U = 2,
// U1 = 1, mu = 1 and mu1 = 0.4 (V, U and mu for the types without values of
// their own). Swapping bond types 0 and 1 gives Etot = -3.87, swapping the
// site types -3.69, and t instead of t' on type 1 -5.03 (exact -4.53).
//
// ALPS's spin model on the typed kite, as pimc_worm's XXZ with spin 1:
// H = sum_b [Jz_b Sz_i Sz_j + Jxy_b (S+_i S-_j + h.c.)/2] - sum_i h_i Sz_i
// with J = -1 and Jz = 0.6 (type 0: Jz = 0.6, Jxy = -1), J' = -0.4 (type 1),
// Jz2 = 0.3, Jxy2 = -0.7, h = 0.3, h1 = -0.2, local_S = 1 and T = 1; exact
// Etot = -2.828936 and N = sum (Sz + S) = 4.178767 from the 81 states.
// Jpm = +Jxy gives Etot = -2.23, swapped bond types -1.97, spin 1/2 -0.51,
// a flipped field N = 3.82.

#include "../worm.hpp"
#include "../alps_input.hpp"

#include <alps/hdf5/archive.hpp>
#include <alps/mc/api.hpp>
#include <alps/mc/stop_callback.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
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

// A lattice library with the kite, the kite stating a dimension, the typed
// kite, and a graph with a site without bonds.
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
<GRAPH name="typed kite" vertices="4">
  <VERTEX id="4" type="1"/>
  <EDGE type="0" source="1" target="2"/>
  <EDGE type="1" source="2" target="3"/>
  <EDGE type="0" source="3" target="1"/>
  <EDGE type="2" source="3" target="4"/>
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

// The parameters of a run on the typed kite in ALPS names, as pimc_worm_alps
// reads them, with `extra` added.
alps::params typed_kite_parameters(std::filesystem::path const& library, std::vector<std::string> extra = {}) {
    std::vector<std::string> v{"pimc_worm_graph_test", "--LATTICE_LIBRARY=" + library.string(), "--GRAPH=typed kite",
            "--MODEL=boson Hubbard", "--t=0.5", "--t'=0.2", "--t2=0.8", "--V=0.1", "--V1=0.3", "--U=2", "--U1=1",
            "--mu=1", "--mu1=0.4", "--Nmax=2", "--T=0.5",
            "--thermalization=100000", "--sweeps=2000000", "--runtimelimit=600", "--seed=2026",
            "--Ntest=1000000", "--Nsave=1000000000000"};
    v.insert(v.end(), extra.begin(), extra.end());
    args a(v);
    alps::params p(a.argc(), a.argv());
    pimc_worm_input::supply_alps_names<alps_lattice>(p);
    worm::define_parameters(p);
    return p;
}

std::string printed_parameters(worm const& sim) {
    std::ostringstream os;
    sim.print_params(os);
    return os.str();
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


// Bond and site types select their couplings, a type without a value of its
// own takes the untyped one, t' is the coupling of bond type 1, and the
// couplings survive a checkpoint.
TEST(Graph, TypedCouplingsAgreeWithExactDiagonalization) {
    std::filesystem::path const dir = work_dir();
    std::filesystem::path const library = write_library(dir);
    alps::params parameters = typed_kite_parameters(library);
    ASSERT_FALSE(parameters.has_missing());

    worm sim(parameters);
    sim.initialize();
    sim.run(alps::stop_callback(size_t(parameters["runtimelimit"])));
    ASSERT_GE(sim.fraction_completed(), 1.) << "the run stopped on its time limit";
    sim.test_conf();
    const auto results = alps::collect_results(sim);
    const struct { const char* name; double exact; } expected[] = {
        {"Kinetic_Energy",      -2.970249},
        {"Potential_Energy",    -1.561782},
        {"Total_Energy",        -4.532032},
        {"Number_of_particles",  4.074850},
    };
    for (const auto& e : expected) {
        const double mean = results[e.name].mean<double>();
        const double error = results[e.name].error<double>();
        EXPECT_GT(error, 0.) << e.name;
        EXPECT_LE(std::abs(mean - e.exact), 4 * error)
            << e.name << " = " << mean << " +/- " << error << ", exact " << e.exact;
    }

    // A run restored from the checkpoint has the same couplings.
    std::string const clone = (dir / "typed_kite.clone.h5").string();
    sim.save(clone);
    args r({"pimc_worm_graph_test", clone});
    alps::params restored(r.argc(), r.argv(), "/parameters");
    ASSERT_TRUE(restored.is_restored());
    worm::define_parameters(restored);
    worm resumed(restored);
    EXPECT_EQ(printed_parameters(resumed), printed_parameters(sim));
    EXPECT_NE(printed_parameters(sim).find("t_hop (bond type 1)                       : 0.2"), std::string::npos)
        << printed_parameters(sim);
    std::filesystem::remove_all(dir);
}

// A coupling for a type the graph does not have, a negative hopping, and a
// coupling given under both names are refused.
TEST(Graph, ImpossibleTypedCouplingsAreRefused) {
    std::filesystem::path const library = write_library(work_dir());
    auto refused = [&](std::vector<std::string> const& extra, std::string const& message) {
        try {
            alps::params p = typed_kite_parameters(library, extra);
            worm sim(p);
            ADD_FAILURE() << extra.front() << " was accepted";
        }
        catch (std::runtime_error const& e) {
            EXPECT_NE(std::string(e.what()).find(message), std::string::npos) << e.what();
        }
    };
    refused({"--t3=0.1"}, "t_hop3 is given, but the lattice has no bonds of type 3");
    refused({"--U2=0.1"}, "U_on2 is given, but the lattice has no sites of type 2");
    refused({"--t1=-0.2"}, "negative t_hop");      // t1 takes precedence over t'
    refused({"--t_hop1=0.2"}, "Both t' (ALPS name) and t_hop1 are given");
    refused({"--t01=0.2"}, "t01: write the type without a leading zero");
    refused({"--U_on01=0.2"}, "U_on01: write the type without a leading zero");
    std::filesystem::remove_all(work_dir());
}


// ALPS's spin model by its ALPS names, with couplings by bond and site type.
TEST(Graph, SpinModelAgreesWithExactDiagonalization) {
    std::filesystem::path const dir = work_dir();
    std::filesystem::path const library = write_library(dir);
    args a({"pimc_worm_graph_test", "--LATTICE_LIBRARY=" + library.string(), "--GRAPH=typed kite",
            "--MODEL=spin", "--J=-1", "--Jz=0.6", "--J'=-0.4", "--Jz2=0.3", "--Jxy2=-0.7", "--h=0.3", "--h1=-0.2",
            "--local_S=1", "--T=1",
            "--thermalization=100000", "--sweeps=2000000", "--runtimelimit=600", "--seed=2026",
            "--Ntest=1000000", "--Nsave=1000000000000"});
    alps::params parameters(a.argc(), a.argv());
    pimc_worm_input::supply_alps_names<alps_lattice>(parameters);
    worm::define_parameters(parameters);
    ASSERT_FALSE(parameters.has_missing());

    worm sim(parameters);
    sim.initialize();
    sim.run(alps::stop_callback(size_t(parameters["runtimelimit"])));
    ASSERT_GE(sim.fraction_completed(), 1.) << "the run stopped on its time limit";
    sim.test_conf();
    const auto results = alps::collect_results(sim);
    const struct { const char* name; double exact; } expected[] = {
        {"Kinetic_Energy",      -2.288246},
        {"Potential_Energy",    -0.540690},
        {"Total_Energy",        -2.828936},
        {"Number_of_particles",  4.178767},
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


// On the typed kite, a bond type with only one of Jz and Jxy of its own is
// refused: ALPS gives the other 0, pimc_worm would take the untyped one.
TEST(Graph, SpinBondTypeWithOnlyJzIsRefused) {
    std::filesystem::path const library = write_library(work_dir());
    args a({"pimc_worm_graph_test", "--LATTICE_LIBRARY=" + library.string(), "--GRAPH=typed kite",
            "--MODEL=spin", "--J=-1", "--Jz'=0.5"});
    alps::params p(a.argc(), a.argv());
    try {
        pimc_worm_input::supply_alps_names<alps_lattice>(p);
        ADD_FAILURE() << "Jz' without Jxy' was accepted";
    }
    catch (std::runtime_error const& e) {
        EXPECT_NE(std::string(e.what()).find("Jz' is given, but not Jxy for bonds of type 1"), std::string::npos)
            << e.what();
    }
    std::filesystem::remove_all(work_dir());
}
