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

// Checks alps_input.hpp: the arguments pyalps.runApplication adds, pyalps
// input files, and the translation of ALPS parameter names; and that the
// lattice is named with ALPS names only (alps_lattice.hpp).

#include "../alps_input.hpp"
#include "../alps_lattice.hpp"
#include "../worm.hpp"

#include <alps/hdf5/archive.hpp>
#include <alps/utilities/temporary_filename.hpp>

#include <gtest/gtest.h>

#include <cstdio>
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

std::vector<std::string> as_vector(pimc_worm_input::command_line& cl) {
    return std::vector<std::string>(cl.argv(), cl.argv() + cl.argc());
}

// A /parameters group as pyalps.writeInputH5Files writes it
std::string write_plain_input(const std::string& name) {
    alps::hdf5::archive ar(name, "w");
    ar["/parameters/LATTICE"] << std::string("square lattice");
    ar["/parameters/MODEL"] << std::string("boson Hubbard");
    ar["/parameters/L"] << 6;
    ar["/parameters/T"] << 0.05;
    ar["/parameters/t"] << 0.055;
    ar["/parameters/U"] << 1.0;
    ar["/parameters/Nmax"] << 2;
    ar["/parameters/SWEEPS"] << 600000;
    return name;
}

} // namespace

TEST(CommandLine, RewritesWhatPyalpsAdds) {
    args a({"pimc_worm_mpi", "--mpi", "job.ini", "-T", "100", "--Tmin", "5", "--TMax", "60", "--write-xml"});
    pimc_worm_input::command_line cl(a.argc(), a.argv(), true);
    EXPECT_EQ(std::vector<std::string>({"pimc_worm_mpi", "job.ini", "--runtimelimit=100", "--Tmin=5",
                                        "--Tmax=60"}),
              as_vector(cl));
    EXPECT_TRUE(cl.input_file().empty());
}

TEST(CommandLine, TheSerialProgramRefusesMpi) {
    args a({"pimc_worm", "--mpi", "job.ini"});
    EXPECT_THROW(pimc_worm_input::command_line(a.argc(), a.argv()), std::runtime_error);
}

TEST(CommandLine, TakesOutAPlainInputFile) {
    const std::string input = write_plain_input(alps::temporary_filename("pimc_worm_input") + ".task1.in.h5");
    args a({"pimc_worm", input, "--seed=3"});
    pimc_worm_input::command_line cl(a.argc(), a.argv());
    EXPECT_EQ(input, cl.input_file());
    EXPECT_EQ(std::vector<std::string>({"pimc_worm", "--seed=3"}), as_vector(cl));
    std::remove(input.c_str());
}

TEST(CommandLine, LeavesACheckpointToAlpsParams) {
    const std::string checkpoint = alps::temporary_filename("pimc_worm_input") + ".clone.h5";
    {
        alps::params p;
        p.define<int>("nmax", 2, "maximum occupation");
        alps::hdf5::archive ar(checkpoint, "w");
        ar["/parameters"] << p;
    }
    args a({"pimc_worm", checkpoint});
    pimc_worm_input::command_line cl(a.argc(), a.argv());
    EXPECT_TRUE(cl.input_file().empty());
    EXPECT_EQ(2, cl.argc());
    std::remove(checkpoint.c_str());
}

TEST(InputFile, SuppliesValuesAndNamesTheOutputAfterTheTask) {
    const std::string stem = alps::temporary_filename("pimc_worm_input") + ".task2";
    const std::string input = write_plain_input(stem + ".in.h5");
    args a({"pimc_worm", "--L=8"});
    alps::params p(a.argc(), a.argv());
    pimc_worm_input::supply_input_file(p, input);
    EXPECT_EQ("8", p.supplied_text().at("L"));  // the command line wins
    EXPECT_EQ("0.055", p.supplied_text().at("t"));
    EXPECT_EQ(stem + ".out.h5", p.supplied_text().at("outputfile"));
    EXPECT_EQ(stem + ".clone.h5", p.supplied_text().at("checkpoint"));
    std::remove(input.c_str());
}

TEST(AlpsNames, TranslatesToPimcWormNames) {
    args a({"pimc_worm", "--LATTICE=square lattice", "--MODEL=boson Hubbard", "--L=6", "--T=0.05",
            "--t=0.055", "--U=1", "--V=0.1", "--Nmax=2", "--SWEEPS=600000", "--THERMALIZATION=1000", "--SEED=7"});
    alps::params p(a.argc(), a.argv());
    pimc_worm_input::supply_alps_names(p);
    p.define<std::string>("model", "", "")
     .define<double>("beta", 1., "").define<double>("t_hop", 1., "").define<double>("U_on", 4., "")
     .define<double>("V_nn", 0., "").define<int>("nmax", 10, "").define<int>("sweeps", 1, "")
     .define<int>("thermalization", 1, "").define<size_t>("seed", 1, "");
    EXPECT_EQ("BoseHubbard", p["model"].as<std::string>());
    EXPECT_DOUBLE_EQ(20., p["beta"].as<double>());
    EXPECT_DOUBLE_EQ(0.055, p["t_hop"].as<double>());
    EXPECT_DOUBLE_EQ(1., p["U_on"].as<double>());
    EXPECT_DOUBLE_EQ(0.1, p["V_nn"].as<double>());
    EXPECT_EQ(2, p["nmax"].as<int>());
    EXPECT_EQ(600000, p["sweeps"].as<int>());
    EXPECT_EQ(1000, p["thermalization"].as<int>());
    EXPECT_EQ(7u, p["seed"].as<size_t>());
}

// A model named by its ALPS name starts from ALPS's defaults: pimc_worm's
// U_on = 4, mu = 0.7 and h = 0.2 are not what an ALPS input means.
TEST(AlpsNames, ModelsTakeAlpsDefaults) {
    args a({"pimc_worm", "--MODEL=boson Hubbard", "--t=0.1"});
    alps::params p(a.argc(), a.argv());
    pimc_worm_input::supply_alps_names(p);
    EXPECT_EQ("0", p.supplied_text().at("U_on"));
    EXPECT_EQ("0", p.supplied_text().at("mu"));

    args b({"pimc_worm", "--MODEL=spin", "--Jz=0.5"});
    alps::params q(b.argc(), b.argv());
    pimc_worm_input::supply_alps_names(q);
    EXPECT_EQ("0", q.supplied_text().at("h"));
    EXPECT_EQ("0", q.supplied_text().at("Jpm"));
}

// ALPS's spin model is pimc_worm's XXZ: Jz = Jzz, Jxy = -Jpm (ALPS's exchange
// term is Jxy (S+S- + h.c.)/2, XXZ's -Jpm (S+S- + h.c.)/2), nmax = 2 local_S.
TEST(AlpsNames, SpinModelIsXXZ) {
    args a({"pimc_worm", "--MODEL=spin", "--J=-1", "--Jz=0.6", "--h=0.3", "--local_S=3/2"});
    alps::params p(a.argc(), a.argv());
    pimc_worm_input::supply_alps_names(p);
    EXPECT_EQ("XXZ", p.supplied_text().at("model"));
    EXPECT_DOUBLE_EQ(0.6, std::stod(p.supplied_text().at("Jzz")));
    EXPECT_DOUBLE_EQ(1., std::stod(p.supplied_text().at("Jpm")));
    EXPECT_EQ("0.3", p.supplied_text().at("h"));
    EXPECT_EQ("3", p.supplied_text().at("nmax"));

    args b({"pimc_worm", "--MODEL=spin", "--J=1"});             // antiferromagnetic
    alps::params q(b.argc(), b.argv());
    pimc_worm_input::supply_alps_names(q);
    EXPECT_DOUBLE_EQ(-1., std::stod(q.supplied_text().at("Jpm")));

    auto refuses = [](std::vector<std::string> v) {
        args a(std::move(v));
        alps::params p(a.argc(), a.argv());
        EXPECT_THROW(pimc_worm_input::supply_alps_names(p), std::runtime_error) << a.strings[2];
    };
    refuses({"pimc_worm", "--MODEL=spin", "--J=-1", "--D=0.2"}); // not in XXZ
    refuses({"pimc_worm", "--MODEL=spin", "--local_S=1", "--local_S1=1/2"});
    refuses({"pimc_worm", "--MODEL=spin", "--local_S=0.3"});
    refuses({"pimc_worm", "--MODEL=spin", "--J=-1", "--Jpm=1"});  // both names
    refuses({"pimc_worm", "--MODEL=spin", "--model=BoseHubbard"});
    refuses({"pimc_worm", "--MODEL=spin", "--J=-1/2"});         // an expression
    refuses({"pimc_worm", "--MODEL=spin", "--J=-1", "--Jz=0.5*J"});
    refuses({"pimc_worm", "--MODEL=spin", "--J=-1", "--Nmax=2"}); // not the spin
    refuses({"pimc_worm", "--MODEL=spin", "--J=-1", "--local_S1=1"}); // without local_S
    refuses({"pimc_worm", "--MODEL=spin", "--J=-1", "--U=3"});   // a boson coupling
    refuses({"pimc_worm", "--model=XXZ", "--J=-1"});             // spin names need MODEL
    refuses({"pimc_worm", "--MODEL=boson Hubbard", "--t=-1/2"}); // an expression
}

// pimc_worm measures these anyway, and a switch that is off asks for nothing.
TEST(AlpsNames, AcceptsTheMeasurementsItMakes) {
    args a({"pimc_worm", "--MEASURE[Correlations]=true", "--MEASURE[Local Density]=true",
            "--MEASURE[Structure Factor]=false"});
    alps::params p(a.argc(), a.argv());
    EXPECT_NO_THROW(pimc_worm_input::supply_alps_names(p));
}

TEST(AlpsNames, RefusesWhatItCannotRepresent) {
    auto refuses = [](std::vector<std::string> v) {
        args a(std::move(v));
        alps::params p(a.argc(), a.argv());
        EXPECT_THROW(pimc_worm_input::supply_alps_names(p), std::runtime_error) << a.strings[1];
    };
    refuses({"pimc_worm", "--T=0.1", "--beta=10"});              // both names
    refuses({"pimc_worm", "--t=0.1", "--t_hop=0.1"});
    refuses({"pimc_worm", "--MODEL=fermion Hubbard"});           // another model

    refuses({"pimc_worm", "--MEASURE[Structure Factor]=true"});  // not measured
    refuses({"pimc_worm", "--MEASURE_AVERAGE[nn]=n*n"});
}

// worm's names of its lattices are refused, in an input and in the
// parameters of a checkpoint of the former per-lattice programs, which
// define them; so is an input that names no lattice.
TEST(Lattice, OnlyAlpsNames) {
    for (std::string const name : {"Lx", "Ly", "Lz", "pbcx", "pbcy", "pbcz"}) {
        args a({"pimc_worm", "--LATTICE=chain lattice", "--" + name + "=4"});
        alps::params p(a.argc(), a.argv());
        EXPECT_THROW(alps_lattice::refuse_worm_names(p), std::runtime_error) << name;

        args b({"pimc_worm"});
        alps::params checkpoint(b.argc(), b.argv());
        checkpoint.define<size_t>(name, 4, "");
        EXPECT_THROW(alps_lattice::refuse_worm_names(checkpoint), std::runtime_error) << name;
    }

    args a({"pimc_worm", "--L=4"});
    alps::params p(a.argc(), a.argv());
    alps_lattice::define_parameters(p);
    EXPECT_THROW(alps_lattice{p}, std::runtime_error);
}

// A lattice needs its linear size, as in ALPS: there is no default L (a
// GRAPH, also one named by LATTICE, needs none; graph_test).
TEST(Lattice, NeedsItsLinearSize) {
    for (std::vector<std::string> v : {std::vector<std::string>{"pimc_worm", "--LATTICE=square lattice"},
                                       {"pimc_worm", "--LATTICE=square lattice", "--L=0"},
                                       {"pimc_worm", "--LATTICE=square lattice", "--L=-2"}}) {
        args a(v);
        alps::params p(a.argc(), a.argv());
        alps_lattice::define_parameters(p);
        EXPECT_THROW(alps_lattice{p}, std::exception) << a.strings.back();
    }
    args a({"pimc_worm", "--LATTICE=square lattice", "--L=3"});
    alps::params p(a.argc(), a.argv());
    alps_lattice::define_parameters(p);
    EXPECT_EQ(9u, alps_lattice{p}.get_Nsites());
}

// The drivers define no parameters on a restored run; the check runs anyway.
TEST(Lattice, ACheckpointOfAPerLatticeProgramIsRefused) {
    const std::string checkpoint = alps::temporary_filename("pimc_worm_input") + ".clone.h5";
    {
        alps::params p;
        p.define<size_t>("Lx", 8, "number of unitcells along x axis of the lattice");
        alps::hdf5::archive ar(checkpoint, "w");
        ar["/parameters"] << p;
    }
    args a({"pimc_worm", checkpoint});
    alps::params restored(a.argc(), a.argv());
    ASSERT_TRUE(restored.is_restored());
    EXPECT_THROW(pimc_worm::define_parameters(restored), std::runtime_error);
    std::remove(checkpoint.c_str());
}
