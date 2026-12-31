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

#include "../worm.dispatch.hpp"
#include "../alps_input.hpp"
#include "../disorder.hpp"
#include <fstream>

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
    pimc_worm::define_parameters(p);
    return p;
}

// Runs body(sim) on the simulation for the lattice of the parameters, with
// the ZC the programs choose for it (worm.dispatch.hpp).
template <class F> void with_simulation(alps::params const& parameters, F&& body) {
    pimc_worm::with_zc(parameters, [&](auto zc) {
        worm<decltype(zc)::value> sim(parameters);
        body(sim);
    });
}

template <class Simulation> std::string printed_parameters(Simulation const& sim) {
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
    pimc_worm::define_parameters(parameters);
    ASSERT_FALSE(parameters.has_missing());

    with_simulation(parameters, [&](auto& sim) {
        sim.initialize();
        sim.run(alps::stop_callback(size_t(parameters["runtimelimit"])));
        ASSERT_GE(sim.fraction_completed(), 1.) << "the run stopped on its time limit";
        sim.test_conf();

        sim.save((dir / "kite.clone.h5").string());
        const alps::accumulators::result_set results = alps::collect_results(sim);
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
            const double mean = results[e.name].template mean<double>();
            const double error = results[e.name].template error<double>();
            EXPECT_GT(error, 0.) << e.name;
            EXPECT_LE(std::abs(mean - e.exact), 4 * error)
                << e.name << " = " << mean << " +/- " << error << ", exact " << e.exact;
        }
    });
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

    with_simulation(parameters, [&](auto& sim) {
        sim.initialize();
        sim.run(alps::stop_callback(size_t(parameters["runtimelimit"])));
        ASSERT_GE(sim.fraction_completed(), 1.) << "the run stopped on its time limit";
        sim.test_conf();
        const alps::accumulators::result_set results = alps::collect_results(sim);
        const struct { const char* name; double exact; } expected[] = {
            {"Kinetic_Energy",      -2.970249},
            {"Potential_Energy",    -1.561782},
            {"Total_Energy",        -4.532032},
            {"Number_of_particles",  4.074850},
        };
        for (const auto& e : expected) {
            const double mean = results[e.name].template mean<double>();
            const double error = results[e.name].template error<double>();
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
        pimc_worm::define_parameters(restored);
        std::decay_t<decltype(sim)> resumed(restored);
        EXPECT_EQ(printed_parameters(resumed), printed_parameters(sim));
        EXPECT_NE(printed_parameters(sim).find("t_hop (bond type 1)                       : 0.2"), std::string::npos)
            << printed_parameters(sim);
    });
    std::filesystem::remove_all(dir);
}

// The kite runs with ZC = 3 (its site 2 has three neighbors). A checkpoint
// written with another ZC, such as one of pimc_worm_alps before it chose ZC
// (always 6), holds rows of another width and is refused, as is one that
// does not record its ZC.
TEST(Graph, CheckpointOfAnotherZcIsRefused) {
    std::filesystem::path const dir = work_dir();
    std::filesystem::path const library = write_library(dir);
    alps::params parameters = typed_kite_parameters(library);
    std::string const file = (dir / "zc.clone.h5").string();
    std::string const zc = "/simulation/realizations/0/clones/0/checkpoint/configuration/ZC";
    EXPECT_EQ(pimc_worm::choose_zc(alps_lattice(parameters).max_degree()), 3u);
    with_simulation(parameters, [&](auto& sim) {
        sim.initialize();
        sim.save(file);
        auto refused = [&](std::string const& message) {
            std::decay_t<decltype(sim)> resumed(parameters);
            try {
                resumed.load(file);
                ADD_FAILURE() << "the checkpoint was accepted";
            }
            catch (std::runtime_error const& e) {
                EXPECT_NE(std::string(e.what()).find(message), std::string::npos) << e.what();
            }
        };
        {
            alps::hdf5::archive ar(file, "a");
            ar[zc] << std::size_t(6);
        }
        refused("written for 6 neighbors of a site, this lattice runs with 3");
        {
            alps::hdf5::archive ar(file, "a");
            ar.delete_data(zc);
        }
        refused("does not record");
    });
    std::filesystem::remove_all(dir);
}

// A coupling for a type the graph does not have, a frustrated hopping, and a
// coupling given under both names are refused.
TEST(Graph, ImpossibleTypedCouplingsAreRefused) {
    std::filesystem::path const library = write_library(work_dir());
    auto refused = [&](std::vector<std::string> const& extra, std::string const& message) {
        try {
            alps::params p = typed_kite_parameters(library, extra);
            with_simulation(p, [](auto&) {});
            ADD_FAILURE() << extra.front() << " was accepted";
        }
        catch (std::runtime_error const& e) {
            EXPECT_NE(std::string(e.what()).find(message), std::string::npos) << e.what();
        }
    };
    refused({"--t3=0.1"}, "t_hop3 is given, but the lattice has no bonds of type 3");
    refused({"--U2=0.1"}, "U_on2 is given, but the lattice has no sites of type 2");
    refused({"--t1=-0.2"}, "negative product around a closed loop"); // t1 over t'; frustrated
    refused({"--t_hop1=0.2"}, "Both t' (ALPS name) and t_hop1 are given");
    refused({"--t01=0.2"}, "t01: write the type without a leading zero");
    refused({"--U_on01=0.2"}, "U_on01: write the type without a leading zero");
    std::filesystem::remove_all(work_dir());
}


struct exact_value { const char* name; double value; };

// Runs pimc_worm_alps on the ALPS-named input `input` (after the program
// name) and checks the scalar results against exact values, within four
// error bars; returns the results.
alps::accumulators::result_set run_against_exact(std::vector<std::string> input,
                                                 std::vector<exact_value> const& expected) {
    input.insert(input.begin(), "pimc_worm_graph_test");
    for (std::string const option : {"--runtimelimit=600", "--seed=2026", "--Ntest=1000000",
                                     "--Nsave=1000000000000"})
        input.push_back(option);
    args a(input);
    alps::params parameters(a.argc(), a.argv());
    pimc_worm_input::supply_alps_names<alps_lattice>(parameters);
    pimc_worm::define_parameters(parameters);
    EXPECT_FALSE(parameters.has_missing());

    alps::accumulators::result_set results;
    with_simulation(parameters, [&](auto& sim) {
        sim.initialize();
        sim.run(alps::stop_callback(size_t(parameters["runtimelimit"])));
        EXPECT_GE(sim.fraction_completed(), 1.) << "the run stopped on its time limit";
        sim.test_conf();
        results = alps::collect_results(sim);
        for (const auto& e : expected) {
            const double mean = results[e.name].mean<double>();
            const double error = results[e.name].error<double>();
            EXPECT_GT(error, 0.) << e.name;
            EXPECT_LE(std::abs(mean - e.value), 4 * error)
                << e.name << " = " << mean << " +/- " << error << ", exact " << e.value;
        }
    });
    return results;
}

// ALPS's spin model by its ALPS names, with couplings by bond and site type.
TEST(Graph, SpinModelAgreesWithExactDiagonalization) {
    std::filesystem::path const dir = work_dir();
    std::filesystem::path const library = write_library(dir);
    run_against_exact({"--LATTICE_LIBRARY=" + library.string(), "--GRAPH=typed kite", "--MODEL=spin", "--J=-1",
                       "--Jz=0.6", "--J'=-0.4", "--Jz2=0.3", "--Jxy2=-0.7", "--h=0.3", "--h1=-0.2", "--local_S=1",
                       "--T=1", "--thermalization=100000", "--sweeps=2000000"},
                      {{"Kinetic_Energy", -2.288246}, {"Potential_Energy", -0.540690},
                       {"Total_Energy", -2.828936}, {"Number_of_particles", 4.178767}});
    std::filesystem::remove_all(dir);
}

// Antiferromagnetic Jxy on bond types 0 and 2 of the typed kite, ferromagnetic
// on type 1: the triangle has two antiferromagnetic bonds, so a gauge makes
// every weight positive. The spectrum is that of all-ferromagnetic Jxy
// (exact values as above). The gauge does not depend on the model, so this
// covers negative hopping t too. A frustrated pattern (--t1=-0.2 in
// ImpossibleTypedCouplingsAreRefused) is refused; taking |Jxy| there would
// give Etot = -2.23.
TEST(Graph, AntiferromagneticSpinsAgreeWithExactDiagonalization) {
    std::filesystem::path const dir = work_dir();
    std::filesystem::path const library = write_library(dir);
    run_against_exact({"--LATTICE_LIBRARY=" + library.string(), "--GRAPH=typed kite", "--MODEL=spin", "--J=1",
                       "--Jz=0.6", "--J'=-0.4", "--Jz2=0.3", "--Jxy2=0.7", "--h=0.3", "--h1=-0.2", "--local_S=1",
                       "--T=1", "--thermalization=100000", "--sweeps=2000000"},
                      {{"Kinetic_Energy", -2.288246}, {"Potential_Energy", -0.540690},
                       {"Total_Energy", -2.828936}, {"Number_of_particles", 4.178767}});
    std::filesystem::remove_all(dir);
}

// The spin-1/2 Heisenberg antiferromagnet on a periodic chain of 8 sites at
// T = 0.5 (exact, 256 states): Etot = -2.745674 and the density matrix
// <S+_0 S-_r + h.c.> = 1, -0.457612, 0.152559, -0.081543, 0.059294, ...,
// whose sign alternates; without the gauge sign on the worm estimators it
// would be the positive |.|.
TEST(Graph, HeisenbergChainAgreesWithExactDiagonalization) {
    const auto results = run_against_exact(
        {"--LATTICE=chain lattice", "--L=8", "--MODEL=spin", "--J=1", "--T=0.5", "--thermalization=100000",
         "--sweeps=2000000"},
        {{"Kinetic_Energy", -1.830450}, {"Potential_Energy", -0.915225}, {"Total_Energy", -2.745674},
         {"Number_of_particles", 4.}});
    const double exact[] = {1., -0.457612, 0.152559, -0.081543, 0.059294, -0.081543, 0.152559, -0.457612};
    const auto mean = results["Density_Matrix"].mean<std::vector<double>>();
    const auto error = results["Density_Matrix"].error<std::vector<double>>();
    ASSERT_EQ(mean.size(), 8u);
    for (size_t r = 1; r < 8; ++r)
        EXPECT_LE(std::abs(mean[r] - exact[r]), 4 * error[r] + 1e-12)
            << "Density_Matrix[" << r << "] = " << mean[r] << " +/- " << error[r] << ", exact " << exact[r];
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


// The typed kite with couplings of single sites and bonds from a file: sites
// 0 and 2 get their own mu (and site 2 its own U), bonds 0-1 and 1-2 a
// negative hopping (two on the triangle, so a gauge removes the sign), and
// bond 2-3 its own V. Exact (T = 0.5, 81 states): Etot = -4.551170,
// N = 3.946796, site densities 1.198296, 0.947370, 0.714875, 1.086256. With
// the file ignored Etot = -4.532 and N = 4.075; with the site numbers off by
// one the densities are 0.956, 1.113, 1.032, 0.718.
TEST(Graph, DisorderFileAgreesWithExactDiagonalization) {
    std::filesystem::path const dir = work_dir();
    std::filesystem::path const library = write_library(dir);
    std::filesystem::path const file = dir / "disorder.txt";
    std::ofstream(file) << "# site mu\nsite 0 1.5\n# site mu U_on\nsite 2 0.2 3\n"
                           "# bond i j t_hop V_nn\nbond 0 1 -0.6 0.25\n# bond t_hop\nbond 2 1 -0.35\n"
                           "# bond V_nn\nbond 2 3 0.05\n";
    alps::params parameters = typed_kite_parameters(library, {"--disorder_file=" + file.string()});
    ASSERT_FALSE(parameters.has_missing());

    with_simulation(parameters, [&](auto& sim) {
        sim.initialize();
        sim.run(alps::stop_callback(size_t(parameters["runtimelimit"])));
        ASSERT_GE(sim.fraction_completed(), 1.) << "the run stopped on its time limit";
        sim.test_conf();
        const alps::accumulators::result_set results = alps::collect_results(sim);
        const struct { const char* name; double exact; } expected[] = {
            {"Kinetic_Energy",      -3.167484},
            {"Potential_Energy",    -1.383685},
            {"Total_Energy",        -4.551170},
            {"Number_of_particles",  3.946796},
        };
        for (const auto& e : expected) {
            const double mean = results[e.name].template mean<double>();
            const double error = results[e.name].template error<double>();
            EXPECT_LE(std::abs(mean - e.exact), 4 * error)
                << e.name << " = " << mean << " +/- " << error << ", exact " << e.exact;
        }
        const double density[] = {1.198296, 0.947370, 0.714875, 1.086256};
        const auto mean = results["Density_Distribution"].template mean<std::vector<double>>();
        const auto error = results["Density_Distribution"].template error<std::vector<double>>();
        ASSERT_EQ(mean.size(), 4u);
        for (size_t s = 0; s < 4; ++s)
            EXPECT_LE(std::abs(mean[s] - density[s]), 4 * error[s])
                << "Density_Distribution[" << s << "] = " << mean[s] << " +/- " << error[s] << ", exact " << density[s];

        // A run restored from the checkpoint keeps the couplings it started
        // with, even though the file has changed since.
        std::string const clone = (dir / "disorder.clone.h5").string();
        sim.save(clone);
        std::ofstream(file) << "# site mu\nsite 0 -3\n";
        args r({"pimc_worm_graph_test", clone});
        alps::params restored(r.argc(), r.argv(), "/parameters");
        ASSERT_TRUE(restored.is_restored());
        pimc_worm::define_parameters(restored);
        std::decay_t<decltype(sim)> resumed(restored);
        EXPECT_EQ(printed_parameters(resumed), printed_parameters(sim));
        EXPECT_EQ(restored["disorder"].as<std::string>(), parameters["disorder"].as<std::string>());
    });
    std::filesystem::remove_all(dir);
}

// Density_Matrix and DensDens_CorrFun on ALPS's periodic honeycomb lattice
// with L = 2 (8 sites, two per cell), in the classes (b1, b2, r) of a pair
// of sites, index (b1 * 2 + b2) * 4 + r, r the displacement of their cells
// (x fastest), averaged over the 4 pairs of a class. Bosons with t = 1,
// U = 3, V = 0.3, mu = 1, n <= 2, T = 0.5; exact values from a full
// diagonalization of the 6561 states, clean and with a disorder file. The
// pair of A site 0 and B site 5 (class 5) is not a bond. Counting a pair in
// one cell as one site would put classes 4 and 8 into the diagonal, without
// the factor 2 of the basis Density_Matrix would be half, and from a single
// reference site the classes of the other sublattice would be empty. The
// same-site classes 0 and 12 of Density_Matrix are not <n>: they are only
// compared with each other, equal on the clean lattice.
TEST(Graph, HoneycombCorrelationsAgreeWithExactDiagonalization) {
    std::filesystem::path const dir = work_dir();
    std::filesystem::create_directories(dir);
    std::filesystem::path const file = dir / "disorder.txt";
    std::ofstream(file) << "# site mu\nsite 0 1.8\n# site U_on\nsite 5 1\n# bond i j t_hop\nbond 0 1 0.6\n"
                           "bond 4 3 0.8\n# bond i j t_hop V_nn\nbond 2 5 1.4 0.6\n";
    std::vector<std::string> const input{"--LATTICE=honeycomb lattice", "--L=2", "--MODEL=boson Hubbard", "--t=1",
                                         "--U=3", "--V=0.3", "--mu=1", "--Nmax=2", "--T=0.5",
                                         "--thermalization=100000", "--sweeps=1000000"};
    struct exact_correlations {
        std::vector<std::string> extra;
        double energy;
        std::vector<double> dm, dd;
    };
    exact_correlations const cases[] = {
        {{}, -18.308291,
         {0, 0.689690, 0.689690, 0.689690, 0.751669, 0.667670, 0.751669, 0.751669,
          0.751669, 0.667670, 0.751669, 0.751669, 0, 0.689690, 0.689690, 0.689690},
         {1.321630, 0.892524, 0.892524, 0.892524, 0.813194, 0.896808, 0.813194, 0.813194,
          0.813194, 0.896808, 0.813194, 0.813194, 1.321630, 0.892524, 0.892524, 0.892524}},
        {{"--disorder_file=" + file.string()}, -19.062799,
         {0, 0.691368, 0.683201, 0.685816, 0.743119, 0.666733, 0.756276, 0.764968,
          0.743119, 0.666733, 0.756276, 0.764968, 0, 0.696696, 0.687783, 0.690456},
         {1.351424, 0.920561, 0.920744, 0.923006, 0.852538, 0.935662, 0.844119, 0.835365,
          0.852538, 0.935662, 0.844119, 0.835365, 1.375389, 0.930325, 0.934063, 0.932897}},
    };
    for (auto const& c : cases) {
        std::vector<std::string> in = input;
        in.insert(in.end(), c.extra.begin(), c.extra.end());
        auto const results = run_against_exact(in, {{"Total_Energy", c.energy}});
        for (auto const& [name, exact] : {std::pair{"Density_Matrix", c.dm}, std::pair{"DensDens_CorrFun", c.dd}}) {
            auto const mean = results[name].mean<std::vector<double>>();
            auto const error = results[name].error<std::vector<double>>();
            ASSERT_EQ(mean.size(), 16u) << name;
            for (size_t i = 0; i < 16; ++i) {
                if (exact[i] == 0) continue;  // a same-site class of Density_Matrix
                EXPECT_LE(std::abs(mean[i] - exact[i]), 4 * error[i])
                    << name << "[" << i << "] = " << mean[i] << " +/- " << error[i] << ", exact " << exact[i]
                    << (c.extra.empty() ? "" : " (with the disorder file)");
            }
            // Without disorder the sublattices are equivalent, and so are
            // their same-site classes.
            if (c.extra.empty() && std::string(name) == "Density_Matrix")
                EXPECT_LE(std::abs(mean[0] - mean[12]), 4 * std::hypot(error[0], error[12]))
                    << "Density_Matrix[0] = " << mean[0] << ", [12] = " << mean[12];
        }
    }
    std::filesystem::remove_all(dir);
}

// A file that leaves one negative hopping on the triangle is refused (the
// file is applied before the gauge), and so is a bond between sites that are
// not neighbors.
TEST(Graph, ImpossibleDisorderFileIsRefused) {
    std::filesystem::path const dir = work_dir();
    std::filesystem::path const library = write_library(dir);
    auto refused = [&](std::string const& text, std::string const& message) {
        std::filesystem::path const file = dir / "disorder.txt";
        std::ofstream(file) << text;
        try {
            alps::params p = typed_kite_parameters(library, {"--disorder_file=" + file.string()});
            with_simulation(p, [](auto&) {});
            ADD_FAILURE() << text << " was accepted";
        }
        catch (std::runtime_error const& e) {
            EXPECT_NE(std::string(e.what()).find(message), std::string::npos) << e.what();
        }
    };
    refused("# bond t_hop\nbond 0 1 -0.6\n", "negative product around a closed loop");
    refused("# bond t_hop\nbond 0 3 1\n", "sites 0 and 3 are not neighbors");
    refused("# site Jpm\nsite 0 1\n", "Jpm is not a site coupling of this model (U_on, mu)");
    std::filesystem::remove_all(dir);
}

// The parser refuses what it cannot read unambiguously.
TEST(DisorderFile, MalformedFilesAreRefused) {
    std::vector<std::string> const site{"U_on", "mu"}, bond{"V_nn", "t_hop"};
    auto refused = [&](std::string const& text, std::string const& message) {
        try {
            pimc_worm_disorder::parse(text, "f", 4, site, bond);
            ADD_FAILURE() << text << " was accepted";
        }
        catch (std::runtime_error const& e) {
            EXPECT_NE(std::string(e.what()).find(message), std::string::npos) << e.what();
        }
    };
    refused("site 0 1\n", "f, line 1: a site line before a header");
    refused("# bond t\nbond 0 1 1\n", "t is not a bond coupling of this model (V_nn, t_hop)");
    refused("# site mu\nsite 0 1 2\n", "f, line 2: 3 entries, but the header asks for 1 site and 1 coupling");
    refused("# site mu\nsite 4 1\n", "site 4 does not exist; the sites are 0 to 3");
    refused("# site mu\nsite 0 1\nsite 0 2\n", "this site's mu is given twice");
    refused("# bond t_hop\nbond 0 1 1\nbond 1 0 2\n", "this bond's t_hop is given twice");
    refused("# site mu\nsite 0 1/2\n", "1/2 is not a number");
    refused("# site mu mu\n", "mu is named twice");
    refused("site0 1\n", "a line starts with site, bond or #");
    refused("# site mu\nsite 0 nan\n", "nan is not a number");
    refused("# only a comment\n# site mu\n", "f has no site or bond line");
    refused("", "f has no site or bond line");

    // Comments, an untouched coupling of a site given twice, and a bond in
    // either order are read.
    auto const c = pimc_worm_disorder::parse("# comment\n\n# site mu\nsite 1 0.5\n# site U_on\nsite 1 3\n"
                                             "# bond i j t_hop\nbond 3 2 0.7\n", "f", 4, site, bond);
    EXPECT_EQ(0.5, c.sites.at(1).at(1));
    EXPECT_EQ(3., c.sites.at(1).at(0));
    EXPECT_EQ(0.7, c.bonds.at({2, 3}).at(1));
}
