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

// Runs the inputs in test/<model>/parameter_files on one lattice and compares
// with the exact diagonalization in test/<model>/ED_*/<input>.json: the
// kinetic, potential and total energies, and the Density_Matrix and
// DensDens_CorrFun of site 0 with sites 0, 1 and N/2 where the input is
// periodic in every direction (not the ladder or the open cubic inputs). Each input is one test, whose
// comparisons share the level 1e-3 (alps/testing/mc_hypothesis.hpp): a correct
// code fails one input with probability 1e-3 after a change of the random
// stream. The runs take minutes, so these tests are built only with
// PIMC_WORM_ED_TESTS, and every run completes its sweeps whatever the input's
// runtimelimit, so that it reproduces its seed (minutes in a Release build).
//
// The inputs of the grand-canonical and the XXZ models run in a build without
// PIMC_WORM_CWINDOW, those of BoseHubbard_Canonical in one with it.

#include "../worm.hpp"
#include "../alps_input.hpp"

#include <alps/mc/api.hpp>
#include <alps/mc/stop_callback.hpp>

#include "alps/testing/mc_hypothesis.hpp"
#include "alps/testing/temporary_directory.hpp"

#include <gtest/gtest.h>

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

namespace fs = std::filesystem;

struct input {
    std::string model;  // a directory of test/
    std::string name;   // parameter_files/<name>.ini and ED_*/<name>.json
};

std::ostream& operator<<(std::ostream& os, input const& in) { return os << in.model << "/" << in.name; }

// The inputs run with this lattice's executable.
std::vector<input> inputs() {
    const std::string lattice = PIMC_WORM_ED_LATTICE;
#ifdef CAN_WINDOW
    return {{"BoseHubbard_Canonical", lattice}};
#else
    std::vector<input> list = {{"BoseHubbard_GrandCanonical", lattice}, {"XXZ_SpinOneHalf", lattice}};
    if (lattice == "chain") list.push_back({"XXZ_SpinOne", "chain"});
    if (lattice == "square") list.push_back({"XXZ_SpinOneHalf", "square_XXZ"});
    return list;
#endif
}

// The exact values of an ED_*/<name>.json file: flat, each key a number or a
// list of numbers, and no string value equal to a key.
class exact_values {
public:
    explicit exact_values(fs::path const& file) {
        std::ifstream stream(file);
        if (!stream) throw std::runtime_error("cannot read " + file.string());
        std::ostringstream text;
        text << stream.rdbuf();
        text_ = text.str();
    }

    std::vector<double> list(std::string const& key) const {
        std::size_t at = text_.find("\"" + key + "\"");
        if (at == std::string::npos) throw std::runtime_error("no " + key + " in the exact values");
        at = text_.find(':', at) + 1;
        while (std::isspace(static_cast<unsigned char>(text_[at]))) ++at;
        const bool bracketed = text_[at] == '[';
        if (bracketed) ++at;
        std::vector<double> values;
        for (;;) {
            char const* begin = text_.c_str() + at;
            char* end = nullptr;
            values.push_back(std::strtod(begin, &end));
            if (end == begin) throw std::runtime_error(key + " is not a number or a list of numbers");
            at += end - begin;
            while (std::isspace(static_cast<unsigned char>(text_[at]))) ++at;
            if (!bracketed || text_[at] != ',') break;
            ++at;
        }
        if (bracketed && text_[at] != ']') throw std::runtime_error(key + " is not a list of numbers");
        return values;
    }

    double number(std::string const& key) const {
        const auto values = list(key);
        if (values.size() != 1) throw std::runtime_error(key + " is not a number");
        return values.front();
    }

private:
    std::string text_;
};

// Entry j of the row of site 0 in a pimc_worm correlation vector, indexed by
// (b1 * n_basis + b2) * n_cells + r (worm<ZC>::corr_class), in the order of the
// exact values, where site j is in cell j / n_basis with basis site j % n_basis.
std::size_t site0_entry(std::size_t j, std::size_t size, std::size_t nsites) {
    const std::size_t nb = size / nsites;
    if (nb * nsites != size) throw std::runtime_error("the correlations do not fit the sites");
    const std::size_t nc = nsites / nb;
    return (j % nb) * nc + j / nb;
}

struct comparison {
    std::string name;
    double mean, error, exact;
};

class Ed : public ::testing::TestWithParam<input> {};

TEST_P(Ed, AgreesWithExactDiagonalization) {
    const input in = GetParam();
    const fs::path dir = fs::path(ALPS_TEST_SOURCE_DIR) / "test" / in.model;
    const fs::path ini = dir / "parameter_files" / (in.name + ".ini");
    fs::path json;
    for (auto const& entry : fs::directory_iterator(dir))
        if (entry.is_directory() && entry.path().filename().string().rfind("ED_", 0) == 0)
            json = entry.path() / (in.name + ".json");
    ASSERT_FALSE(json.empty()) << "no ED_* directory in " << dir;
    const exact_values ed(json);

    // As worm.run.cpp, without checkpoints: the run reproduces its seed only
    // when it completes its sweeps, so the time limit is far beyond them.
    alps::testing::TemporaryDirectory work;
    const std::vector<std::string> args = {"pimc_worm_ed_test", ini.string(), "--Nsave=1000000000000000",
                                           "--checkpoint=" + (work.path() / "clone.h5").string()};
    std::vector<char*> argv;
    for (auto const& a : args) argv.push_back(const_cast<char*>(a.c_str()));
    pimc_worm_input::command_line cl(int(argv.size()), argv.data());
    alps::parameters_type<worm<LATTICE::zcmax>>::type parameters(cl.argc(), cl.argv());
    pimc_worm_input::supply_alps_names<LATTICE>(parameters);
    worm<LATTICE::zcmax>::define_parameters(parameters);
    ASSERT_FALSE(parameters.has_missing());
    std::cout << in << ": seed " << parameters["seed"].as<int>() << std::endl;

    worm<LATTICE::zcmax> sim(parameters);
    sim.initialize();
    sim.run(alps::stop_callback(size_t(36000)));
    ASSERT_GE(sim.fraction_completed(), 1.) << "the run stopped on its time limit";
    sim.test_conf();
    const auto results = alps::collect_results(sim);

    // In the canonical ensemble pimc_worm's energies include -mu N, those of
    // the exact values do not.
    const bool canonical = in.model == "BoseHubbard_Canonical";
    const bool grand_canonical = in.model == "BoseHubbard_GrandCanonical";
    const double shift = canonical ? double(parameters["mu"]) * ed.number("Np") : 0.;
    std::vector<comparison> checks;
    auto scalar = [&](std::string const& observable, std::string const& key, double add) {
        checks.push_back({observable, results[observable].mean<double>() + add,
                          results[observable].error<double>(), ed.number(key)});
    };
    scalar("Kinetic_Energy", "Ekin", 0.);
    scalar("Potential_Energy", grand_canonical ? "Epot_gc" : "Epot", shift);
    scalar("Total_Energy", "Etot", shift);

    // pimc_worm measures correlations only on a lattice periodic in every
    // direction; the ladder's rungs are open.
    const std::string lattice = PIMC_WORM_ED_LATTICE;
    const int dim = lattice == "chain" || lattice == "ladder" ? 1 : lattice == "cubic" ? 3 : 2;
    bool correlations = lattice != "ladder";
    for (int d = 0; d < dim; ++d)
        correlations = correlations && parameters[std::string("pbc") + "xyz"[d]].as<bool>();
    for (auto const& [observable, key] : {std::pair<std::string, std::string>{"Density_Matrix", "dm"},
                                          {"DensDens_CorrFun", "dd"}}) {
        ASSERT_EQ(results[observable].count() > 0, correlations) << observable << " measured";
        if (!correlations) continue;
        const std::vector<double> exact = ed.list(key);
        const auto mean = results[observable].mean<std::vector<double>>();
        const auto error = results[observable].error<std::vector<double>>();
        for (std::size_t j : {std::size_t(0), std::size_t(1), exact.size() / 2}) {
            const std::size_t k = site0_entry(j, mean.size(), exact.size());
            checks.push_back({observable + "[0," + std::to_string(j) + "]", mean[k], error[k], exact[j]});
        }
    }

    // An entry fixed by the model, such as <Sz Sz> = 1/4 on one site for
    // spin 1/2, has no error and is exact.
    int statistical = 0;
    for (auto const& c : checks) statistical += c.error != 0;
    mc_hypothesis::family family(statistical);
    for (auto const& c : checks) {
        if (c.error == 0)
            EXPECT_NEAR(c.mean, c.exact, 1e-12) << c.name;
        else
            family.expect(c.name, c.mean, c.error, c.exact);
    }
}

INSTANTIATE_TEST_SUITE_P(PimcWorm, Ed, ::testing::ValuesIn(inputs()),
                         [](::testing::TestParamInfo<input> const& info) {
                             return info.param.model + "_" + info.param.name;
                         });

} // namespace
