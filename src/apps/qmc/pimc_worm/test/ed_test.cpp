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

// Runs the inputs in test/<model>/parameter_files of one lattice with
// pimc_worm_alps and compares with the exact diagonalization in
// test/<model>/ED_*/<input>.json: the kinetic, potential and total energies,
// and the Density_Matrix and DensDens_CorrFun of site 0 with sites 0, 1 and
// N/2 (with every site on the honeycomb lattice) where the lattice is
// periodic in every direction (not the ladder or the open cubic inputs).
// Each input is one test, whose
// comparisons share the level 1e-3 (alps/testing/mc_hypothesis.hpp): a correct
// code fails one input with probability 1e-3 after a change of the random
// stream. The runs take minutes, so these tests are built only with
// PIMC_WORM_ED_TESTS, and every run completes its sweeps whatever the input's
// runtimelimit, so that it reproduces its seed (minutes in a Release build).
//
// The inputs of the grand-canonical and the XXZ models run in a build without
// PIMC_WORM_CWINDOW, those of BoseHubbard_Canonical in one with it.

#include "../worm.dispatch.hpp"
#include "../alps_input.hpp"

#include <alps/mc/api.hpp>
#include <alps/mc/stop_callback.hpp>

#include "alps/testing/mc_hypothesis.hpp"
#include "alps/testing/temporary_directory.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

namespace fs = std::filesystem;

struct input {
    std::string model;   // a directory of test/
    std::string name;    // parameter_files/<name>.ini and ED_*/<name>.json
    bool correlations;   // Density_Matrix and DensDens_CorrFun are measured
};

std::ostream& operator<<(std::ostream& os, input const& in) { return os << in.model << "/" << in.name; }

// The inputs of this test's lattice. The ladder's rungs and the cubic inputs
// are open, so their correlations are not measured.
std::vector<input> inputs() {
    const std::string lattice = PIMC_WORM_ED_LATTICE;
    const bool correlations = lattice != "ladder" && lattice != "cubic";
#ifdef CAN_WINDOW
    return {{"BoseHubbard_Canonical", lattice, correlations}};
#else
    std::vector<input> list = {{"BoseHubbard_GrandCanonical", lattice, correlations},
                               {"XXZ_SpinOneHalf", lattice, correlations}};
    if (lattice == "chain") list.push_back({"XXZ_SpinOne", "chain", correlations});
    if (lattice == "square") list.push_back({"XXZ_SpinOneHalf", "square_XXZ", correlations});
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

// The exact values number the sites as the lattices of lattice.hpp did: site
// j has basis j % n_basis and cell j / n_basis = x + L*(y + W*z). Their cell
// (x, y, z) is the ALPS cell (x, y, z), except on the honeycomb lattice, whose
// primitive vectors differ: there it is the ALPS cell (-y, x + y)
// (lattice_test). Returns the entry of site j in the row of site 0 of a
// pimc_worm correlation vector, indexed by (b1 * n_basis + b2) * n_cells + r
// (worm<ZC>::corr_class), site 0 being in cell 0 with basis 0.
class reference_sites {
public:
    reference_sites(alps_lattice const& lattice, bool honeycomb) : lattice_(lattice), honeycomb_(honeycomb) {
        for (int s = 0; s < int(lattice.get_Nsites()); ++s)
            site_[{lattice.cell_offset(s), s % int(lattice.get_nbasis())}] = s;
        if (lattice.cell_offset(0) != std::array<int, alps_lattice::dim>{})
            throw std::runtime_error("site 0 is not in cell 0");
    }

    std::size_t site0_entry(std::size_t j) const {
        const int nb = int(lattice_.get_nbasis());
        const int nc = int(lattice_.get_Nsites()) / nb;
        int const L[3] = {int(lattice_.get_Ls(0)), int(lattice_.get_Ls(1)), int(lattice_.get_Ls(2))};
        const int cell = int(j) / nb;
        std::array<int, alps_lattice::dim> c{cell % L[0], cell / L[0] % L[1], cell / (L[0] * L[1])};
        if (honeycomb_) c = {-c[1], c[0] + c[1], 0};
        for (int d = 0; d < 3; ++d) c[d] = (c[d] % L[d] + L[d]) % L[d];
        const int s = site_.at({c, int(j) % nb});
        return std::size_t(s % nb) * nc + lattice_.relNumbering(0, s);
    }

private:
    alps_lattice const& lattice_;
    bool honeycomb_;
    std::map<std::pair<std::array<int, alps_lattice::dim>, int>, int> site_;
};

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
    alps::params parameters(cl.argc(), cl.argv());
    pimc_worm_input::supply_alps_names<alps_lattice>(parameters);
    pimc_worm::define_parameters(parameters);
    ASSERT_FALSE(parameters.has_missing());
    std::cout << in << ": seed " << parameters["seed"].as<int>() << std::endl;

    alps::accumulators::result_set results;
    pimc_worm::with_zc(parameters, [&](auto zc) {
        worm<decltype(zc)::value> sim(parameters);
        sim.initialize();
        sim.run(alps::stop_callback(size_t(36000)));
        ASSERT_GE(sim.fraction_completed(), 1.) << "the run stopped on its time limit";
        sim.test_conf();
        results = alps::collect_results(sim);
    });
    if (HasFatalFailure()) return;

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

    const alps_lattice lattice(parameters);
    const reference_sites sites(lattice, in.name == "honeycomb");
    const bool correlations = in.correlations;
    for (auto const& [observable, key] : {std::pair<std::string, std::string>{"Density_Matrix", "dm"},
                                          {"DensDens_CorrFun", "dd"}}) {
        ASSERT_EQ(results[observable].count() > 0, correlations) << observable << " measured";
        if (!correlations) continue;
        const std::vector<double> exact = ed.list(key);
        const auto mean = results[observable].mean<std::vector<double>>();
        const auto error = results[observable].error<std::vector<double>>();
        // On the honeycomb lattice the whole row: at sites 0, 1 and N/2 a
        // wrong cell map gives the same values (it does at 5 and 7 for L = 2).
        std::vector<std::size_t> compared = {0, 1, exact.size() / 2};
        if (in.name == "honeycomb") {
            compared.clear();
            for (std::size_t j = 0; j < exact.size(); ++j) compared.push_back(j);
        }
        for (std::size_t j : compared) {
            ASSERT_EQ(mean.size(), lattice.get_nbasis() * exact.size()) << observable;
            const std::size_t k = sites.site0_entry(j);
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
