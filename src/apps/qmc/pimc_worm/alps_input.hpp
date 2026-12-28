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

// Input in the conventions of ALPS's other programs, so that pimc_worm runs
// from pyalps as well as from its own .ini files:
//   - the arguments pyalps.runApplication adds (-T, --Tmin, --TMax,
//     --write-xml, --mpi),
//   - an input file written by pyalps.writeInputH5Files (a /parameters group
//     without ALPSCore's attributes), as opposed to a checkpoint,
//   - the ALPS parameter names (T, t, U, V, mu, Nmax, MODEL, LATTICE, L, W,
//     H, SWEEPS, THERMALIZATION, SEED), translated to pimc_worm's own, and
//     for pimc_worm_alps the couplings by type (t0, t1, t', V0, U0, mu0, ...),
//   - ALPS's spin model (MODEL="spin": J, Jz, Jxy, h, local_S, by type) as
//     pimc_worm's XXZ model.

#ifndef PIMC_WORM_ALPS_INPUT_HPP
#define PIMC_WORM_ALPS_INPUT_HPP

#include <alps/hdf5/archive.hpp>
#include <alps/params.hpp>
#include <alps/params/text_values.hpp>

#include <cctype>
#include <cmath>
#include <initializer_list>
#include <map>
#include <regex>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace pimc_worm_input {

// True for an HDF5 file whose /parameters group lacks ALPSCore's attributes,
// as pyalps.writeInputH5Files writes it; a checkpoint has them.
inline bool is_plain_input(const std::string& name) {
    if (name.size() < 3 || name.compare(name.size() - 3, 3, ".h5") != 0) return false;
    try {
        alps::hdf5::archive ar(name, "r");
        return ar.is_group("/parameters") && !ar.is_attribute("/parameters@status");
    }
    catch (const std::exception&) {
        return false;
    }
}

// The command line with pyalps's additions rewritten for alps::params:
// "-T n" is the run time limit, "--Tmin n"/"--TMax n" become "--Tmin=n" and
// "--Tmax=n" (read by the MPI driver), --write-xml is dropped, and a plain
// input file is taken out to be supplied separately. --mpi, which
// runApplication(..., MPI=n) adds, is dropped by the MPI driver and refused
// by the serial one, whose copies would all write the same files.
class command_line {
public:
    command_line(int argc, char** argv, bool mpi_driver = false) {
        args_.push_back(argv[0]);
        for (int i = 1; i < argc; ++i) {
            const std::string arg = argv[i];
            const bool has_value = i + 1 < argc;
            if (arg == "-T" && has_value) {
                args_.push_back("--runtimelimit=" + std::string(argv[++i]));
            }
            else if (arg == "--Tmin" && has_value) {
                args_.push_back("--Tmin=" + std::string(argv[++i]));
            }
            else if ((arg == "--TMax" || arg == "--Tmax") && has_value) {
                args_.push_back("--Tmax=" + std::string(argv[++i]));
            }
            else if (arg == "--mpi") {
                if (!mpi_driver)
                    throw std::runtime_error("--mpi: this program is serial; run pimc_worm_<lattice>_mpi "
                                             "under mpirun instead");
            }
            else if (arg == "--write-xml") {
                continue;
            }
            else if (input_file_.empty() && is_plain_input(arg)) {
                input_file_ = arg;
            }
            else {
                args_.push_back(arg);
            }
        }
        for (const std::string& a : args_) argv_.push_back(const_cast<char*>(a.c_str()));
        argv_.push_back(nullptr);
    }

    int argc() const { return int(args_.size()); }
    char** argv() { return argv_.data(); }
    const std::string& input_file() const { return input_file_; }

private:
    std::vector<std::string> args_;
    std::vector<char*> argv_;
    std::string input_file_;
};

namespace detail {

inline bool has(const alps::params& p, const std::string& name) {
    return p.supplied_text().count(name) != 0;
}

inline const std::string& text(const alps::params& p, const std::string& name) {
    return p.supplied_text().at(name);
}

// The number `name` = `v`. ALPS evaluates expressions such as -1/2 or 0.5*J;
// they are refused here rather than read up to the first character that is
// not part of a number.
inline double number(const std::string& name, const std::string& v) {
    std::size_t end = 0;
    double x = 0;
    try {
        x = std::stod(v, &end);
    }
    catch (const std::exception&) {
        end = 0;
    }
    while (end < v.size() && std::isspace(static_cast<unsigned char>(v[end]))) ++end;
    if (end == 0 || end != v.size())
        throw std::runtime_error(name + " = " + v + " is not a number; pimc_worm does not evaluate expressions");
    return x;
}

// Supplies `native` from the ALPS name `alps` unless `native` is supplied
// too, in which case the two must not both be given.
inline void alias(alps::params& p, const std::string& alps, const std::string& native) {
    if (!has(p, alps)) return;
    if (has(p, native))
        throw std::runtime_error("Both " + alps + " (ALPS name) and " + native + " are given; give one of them");
    p.supply(native, text(p, alps));
}

// The ALPS names of a coupling by type: name0, name1, ... In ALPS models
// name' (t', V') is the default of name1.
inline std::map<std::string, std::string> typed_names(const alps::params& p, const std::string& name) {
    const std::regex typed(name + "([0-9]+)");
    std::map<std::string, std::string> names;  // ALPS name -> type
    std::smatch m;
    for (const auto& kv : p.supplied_text()) {
        if (!std::regex_match(kv.first, m, typed)) continue;
        if (m[1].length() > 1 && m[1].str()[0] == '0')
            throw std::runtime_error(kv.first + ": write the type without a leading zero");
        names[kv.first] = m[1].str();
    }
    if ((name == "t" || name == "V") && has(p, name + "'") && !has(p, name + "1")) names[name + "'"] = "1";
    return names;
}

// A coupling by type, for pimc_worm_alps: name -> native, name0 -> native0,
// name1 (or name') -> native1, ... A type without a value of its own takes
// the untyped one (model.hpp).
inline void typed_coupling(alps::params& p, const std::string& name, const std::string& native) {
    if (has(p, name)) number(name, text(p, name));
    for (const auto& n : typed_names(p, name)) number(n.first, text(p, n.first));
    if (name != native) alias(p, name, native);
    for (const auto& n : typed_names(p, name)) {
        if (n.first != native + n.second) alias(p, n.first, native + n.second);
    }
}

// A bond coupling for the programs with a fixed lattice: `name` or the
// bond-type values name0, name1 (or name'), ..., which they accept only when
// they are all equal (one coupling for every bond).
inline void bond_coupling(alps::params& p, const std::string& name, const std::string& native) {
    std::vector<std::string> values;
    if (has(p, name)) values.push_back(text(p, name));
    const auto typed = typed_names(p, name);
    bool has_type_0 = has(p, name);
    for (const auto& n : typed) {
        values.push_back(text(p, n.first));
        has_type_0 = has_type_0 || n.second == "0";
    }
    if (values.empty()) return;
    // name1 alone would set every bond of this program; ALPS gives it only to
    // the bonds of type 1.
    if (!has_type_0)
        throw std::runtime_error(typed.begin()->first + " is given without " + name + " or " + name + "0; this "
                                 "program has one " + native + " for every bond, so give " + name);
    for (const std::string& v : values) {
        if (number(name, v) != number(name, values.front()))
            throw std::runtime_error("Bond-type couplings " + name + "0, " + name + "1, ... must all be equal "
                                     "in this program, which has one " + native + " for every bond; "
                                     "pimc_worm_alps takes them by bond type");
    }
    if (has(p, native))
        throw std::runtime_error("Both " + name + " or " + name + "0, " + name + "1, ... (ALPS names) and " + native
                                 + " are given; give one of them");
    p.supply(native, values.front());
}

// Supplies `native` = `value` for the ALPS name `from`, unless `native` is
// given as well.
inline void supply_native(alps::params& p, const std::string& native, double value, const std::string& from) {
    if (has(p, native))
        throw std::runtime_error("Both " + from + " (ALPS name) and " + native + " are given; give one of them");
    p.supply(native, alps::params_ns::to_text(value));
}

// The value of the first of `names` that is given.
inline bool first_given(const alps::params& p, std::initializer_list<std::string> names, std::string& name,
                        double& value) {
    for (const std::string& n : names) {
        if (has(p, n)) {
            name = n;
            value = number(n, text(p, n));
            return true;
        }
    }
    return false;
}

// S = local_S, "1/2" or "1" or 0.5, as an integer 2S.
inline int twice_spin(const std::string& name, const std::string& v) {
    const std::size_t slash = v.find('/');
    const double S = slash == std::string::npos ? number(name, v)
                                                : number(name, v.substr(0, slash)) / number(name, v.substr(slash + 1));
    if (!(S > 0) || std::abs(2 * S - std::round(2 * S)) > 1e-12)
        throw std::runtime_error(name + " = " + v + " is not a positive integer or half-integer spin");
    return int(std::round(2 * S));
}

// ALPS's "spin" model, H = sum_<ij> [Jz# Sz_i Sz_j + Jxy# (S+_i S-_j + h.c.)/2]
// - sum_i h# Sz_i, as pimc_worm's XXZ: Jzz = Jz, Jpm = -Jxy, h = h, nmax =
// 2 local_S. As in ALPS, Jz and Jxy default to J and J to J0; bond type 1
// takes Jz1 or Jz', J', J1 (and Jxy1, Jxy', J', J1), type k >= 2 Jzk or Jk. A
// type without a value of its own takes the untyped one (in ALPS: 0 for the
// types from 1 on). Gamma, D and K are refused unless 0.
inline void spin_model(alps::params& p, bool typed_bonds) {
    const std::regex unsupported("(Gamma|D|K)([0-9]+)?'?");
    for (const auto& kv : p.supplied_text())
        if (std::regex_match(kv.first, unsupported) && number(kv.first, kv.second) != 0)
            throw std::runtime_error(kv.first + " = " + kv.second + " is not available: pimc_worm's XXZ model has "
                                     "Jz, Jxy and h only");

    // local_S, with local_S0, local_S1, ... (and local_spin) only if equal to
    // it: one spin for all sites. Nmax is not the spin.
    if (has(p, "Nmax"))
        throw std::runtime_error("Nmax is not a parameter of the spin model; give local_S (spin 1/2 by default)");
    std::string spin_name;
    int nmax = 0;
    const std::regex spin_names("local_S([0-9]+)?|local_spin");
    for (const auto& kv : p.supplied_text()) {
        if (!std::regex_match(kv.first, spin_names)) continue;
        if (kv.first != "local_S" && !has(p, "local_S"))
            throw std::runtime_error(kv.first + " is given without local_S; pimc_worm has one spin for all sites, "
                                     "so give local_S");
        const int n = twice_spin(kv.first, kv.second);
        if (nmax && n != nmax)
            throw std::runtime_error(spin_name + " and " + kv.first + " differ; pimc_worm has one spin for all sites");
        spin_name = kv.first;
        nmax = n;
    }
    if (nmax) supply_native(p, "nmax", nmax, spin_name);

    // The couplings of the boson Hubbard model belong to another model.
    const std::regex boson("(t|V|U|mu)([0-9]+)?'?");
    for (const auto& kv : p.supplied_text())
        if (std::regex_match(kv.first, boson))
            throw std::runtime_error(kv.first + " is a coupling of the boson Hubbard model, not of MODEL=\"spin\"");

    // The bond couplings of each type: Jz and Jxy
    std::map<int, std::pair<std::string, double>> jz, jxy;  // type -> (ALPS name, value)
    std::string name;
    double value;
    if (first_given(p, {"Jz", "J", "J0"}, name, value)) jz[-1] = {name, value};
    if (first_given(p, {"Jxy", "J", "J0"}, name, value)) jxy[-1] = {name, value};
    std::set<int> types;
    std::smatch m;
    const std::regex typed("(J|Jz|Jxy)([0-9]+)");
    for (const auto& kv : p.supplied_text()) {
        if (!std::regex_match(kv.first, m, typed)) continue;
        if (m[2].length() > 1 && m[2].str()[0] == '0')
            throw std::runtime_error(kv.first + ": write the type without a leading zero");
        if (m[2].length() > 9) throw std::runtime_error(kv.first + ": no such bond type");
        types.insert(std::stoi(m[2].str()));
    }
    if (has(p, "J'") || has(p, "Jz'") || has(p, "Jxy'")) types.insert(1);
    for (int k : types) {
        const std::string K = std::to_string(k);
        if (k == 0) {
            // J0 is the default of J, so it is the untyped value
            if (first_given(p, {"Jz0"}, name, value)) jz[0] = {name, value};
            if (first_given(p, {"Jxy0"}, name, value)) jxy[0] = {name, value};
        }
        else if (k == 1) {
            if (first_given(p, {"Jz1", "Jz'", "J'", "J1"}, name, value)) jz[1] = {name, value};
            if (first_given(p, {"Jxy1", "Jxy'", "J'", "J1"}, name, value)) jxy[1] = {name, value};
        }
        else {
            if (first_given(p, {"Jz" + K, "J" + K}, name, value)) jz[k] = {name, value};
            if (first_given(p, {"Jxy" + K, "J" + K}, name, value)) jxy[k] = {name, value};
        }
    }
    // A bond type from 1 on with only one of Jz and Jxy of its own would take
    // the other from the untyped coupling, where ALPS gives it 0.
    for (int k : types) {
        if (k == 0 || jz.count(k) == jxy.count(k)) continue;
        const auto& given = jz.count(k) ? jz.at(k) : jxy.at(k);
        throw std::runtime_error(given.first + " is given, but not " + (jz.count(k) ? "Jxy" : "Jz")
                                 + " for bonds of type " + std::to_string(k) + "; give both (or J"
                                 + std::to_string(k) + ")");
    }
    const auto supply = [&](const std::map<int, std::pair<std::string, double>>& c, const std::string& native,
                            double sign) {
        if (!typed_bonds && !c.empty()) {
            // one bond type in this program: every typed value must be the untyped one
            const int base_type = c.count(-1) ? -1 : 0;
            if (!c.count(base_type))
                throw std::runtime_error(c.begin()->second.first + " is given without J or J0; this program has "
                                         "one " + native + " for every bond, so give J (or Jz, Jxy)");
            const auto& base = c.at(base_type);
            for (const auto& v : c)
                if (v.second.second != base.second)
                    throw std::runtime_error("Bond-type couplings " + base.first + " and " + v.second.first
                                             + " differ in this program, which has one " + native + " for every "
                                             "bond; pimc_worm_alps takes them by bond type");
            supply_native(p, native, sign * base.second, base.first);
            return;
        }
        for (const auto& v : c)
            supply_native(p, native + (v.first < 0 ? "" : std::to_string(v.first)), sign * v.second.second,
                          v.second.first);
    };
    supply(jz, "Jzz", 1.);
    supply(jxy, "Jpm", -1.);
    // ALPS's defaults, J = h = 0, rather than pimc_worm's (Jpm = Jzz = 1, h = 0.2)
    if (!jz.count(-1) && !has(p, "Jzz")) p.supply("Jzz", "0");
    if (!jxy.count(-1) && !has(p, "Jpm")) p.supply("Jpm", "0");
    if (!has(p, "h")) p.supply("h", "0");
}

} // namespace detail

// Supplies the values of a plain input file. Values given on the command
// line take precedence. The output file is named after the input,
// prefix.taskN.in.h5 -> prefix.taskN.out.h5, as pyalps.getResultFiles
// expects, and the checkpoint prefix.taskN.clone.h5, one per task (the
// default would drop every extension and give all tasks prefix.clone.h5).
inline void supply_input_file(alps::params& p, const std::string& input_file) {
    if (input_file.empty()) return;
    alps::params plain;
    {
        alps::hdf5::archive ar(input_file, "r");
        ar.set_context("/parameters");
        alps::params_ns::supply_plain_group(ar, plain);
    }
    for (const auto& kv : plain.supplied_text()) {
        if (!detail::has(p, kv.first)) p.supply(kv.first, kv.second);
    }
    std::string stem = input_file.substr(0, input_file.size() - 3);  // without .h5
    const std::string in_ext = ".in";
    if (stem.size() > in_ext.size() && stem.compare(stem.size() - in_ext.size(), in_ext.size(), in_ext) == 0)
        stem.erase(stem.size() - in_ext.size());
    if (!detail::has(p, "outputfile")) p.supply("outputfile", stem + ".out.h5");
    if (!detail::has(p, "checkpoint")) p.supply("checkpoint", stem + ".clone.h5");
}

// Translates the ALPS parameter names to pimc_worm's. Call before
// define_parameters() on parameters that are not restored from a checkpoint.
template <typename Lattice>
void supply_alps_names(alps::params& p) {
    using detail::has;
    using detail::text;

    // worm's MEASURE[...] switches. pimc_worm always measures the local
    // densities and the correlations (the latter where the lattice allows), so
    // these may be given; every other measurement is refused, not ignored.
    {
        const std::regex measure("MEASURE(_[A-Z_]+)?\\[(.*)\\]");
        std::smatch m;
        for (const auto& kv : p.supplied_text()) {
            if (!std::regex_match(kv.first, m, measure)) continue;
            const bool off = m[1].length() == 0 && (kv.second == "false" || kv.second == "0");
            const bool measured = m[1].length() == 0
                && (m[2] == "Correlations" || m[2] == "Local Density" || m[2] == "Local Magnetization");
            if (!off && !measured)
                throw std::runtime_error(kv.first + " is not measured by pimc_worm; see the README for the "
                                         "observables of worm it has");
        }
    }

#ifdef PIMC_WORM_ALPS_LATTICE
    const bool typed_bonds = true;
#else
    const bool typed_bonds = false;
#endif
    // The ALPS names of the spin model are read with MODEL="spin" only.
    if (!has(p, "MODEL") || text(p, "MODEL") != "spin") {
        const std::regex spin("(J|Jz|Jxy)([0-9]+)?'?|local_S([0-9]+)?|local_spin");
        for (const auto& kv : p.supplied_text())
            if (std::regex_match(kv.first, spin))
                throw std::runtime_error(kv.first + " is an ALPS name of the spin model; give MODEL=\"spin\" "
                                         "(or pimc_worm's Jzz, Jpm, h and nmax with model=\"XXZ\")");
    }
    if (has(p, "MODEL")) {
        const std::string model = text(p, "MODEL");
        if (model != "boson Hubbard" && model != "spin")
            throw std::runtime_error("MODEL=\"" + model + "\" is not available with ALPS names; "
                                     "pimc_worm takes MODEL=\"boson Hubbard\" or MODEL=\"spin\"");
        const std::string native = model == "spin" ? "XXZ" : "BoseHubbard";
        if (has(p, "model") && text(p, "model") != native)
            throw std::runtime_error("MODEL=\"" + model + "\" (ALPS name) and model=\"" + text(p, "model")
                                     + "\" differ");
        if (!has(p, "model")) p.supply("model", native);
        if (model == "spin") detail::spin_model(p, typed_bonds);
        // ALPS's defaults U = mu = 0, rather than pimc_worm's U_on = 4, mu = 0.7
        if (model == "boson Hubbard") {
            if (!has(p, "U") && !has(p, "U_on")) p.supply("U_on", "0");
            if (!has(p, "mu")) p.supply("mu", "0");
        }
    }
    if (has(p, "T")) {
        if (has(p, "beta"))
            throw std::runtime_error("Both T (ALPS name) and beta are given; give one of them");
        p.supply("beta", alps::params_ns::to_text(1.0 / detail::number("T", text(p, "T"))));
    }
    // The lattices of the fixed-lattice programs have one site type and one
    // bond type, where ALPS's ladder and honeycomb have several bond types.
#ifdef PIMC_WORM_ALPS_LATTICE
    detail::typed_coupling(p, "t", "t_hop");
    detail::typed_coupling(p, "V", "V_nn");
#else
    detail::bond_coupling(p, "t", "t_hop");
    detail::bond_coupling(p, "V", "V_nn");
#endif
    detail::typed_coupling(p, "U", "U_on");
    detail::typed_coupling(p, "mu", "mu");
    detail::alias(p, "Nmax", "nmax");
    detail::alias(p, "SWEEPS", "sweeps");
    detail::alias(p, "THERMALIZATION", "thermalization");
    detail::alias(p, "SEED", "seed");

#ifndef PIMC_WORM_ALPS_LATTICE
    // pimc_worm_alps reads LATTICE, L, W, H itself; here they must describe
    // this executable's lattice, with periodic boundaries.
    if (has(p, "LATTICE") && text(p, "LATTICE") != Lattice::alps_name)
        throw std::runtime_error("LATTICE=\"" + text(p, "LATTICE") + "\" is not the lattice of this program (\""
                                 + Lattice::alps_name + "\"); use pimc_worm_alps for other ALPS lattices");
    if (has(p, "GRAPH"))
        throw std::runtime_error("GRAPH=\"" + text(p, "GRAPH") + "\" is not the lattice of this program (\""
                                 + Lattice::alps_name + "\"); use pimc_worm_alps for graphs");
    if (has(p, "L")) {
        const std::string L = text(p, "L");
        const std::string W = has(p, "W") ? text(p, "W") : L;
        const std::string H = has(p, "H") ? text(p, "H") : L;
        if (std::is_same<Lattice, honeycomb>::value && W != L)
            throw std::runtime_error("pimc_worm_honeycomb agrees with the ALPS honeycomb lattice only for W = L; "
                                     "use pimc_worm_alps");
        std::map<std::string, std::string> extents{{"Lx", L}};
        if (Lattice::dim >= 2 && !std::is_same<Lattice, ladder>::value) extents["Ly"] = W;
        if (Lattice::dim >= 3) extents["Lz"] = H;
        for (const auto& e : extents) {
            if (has(p, e.first))
                throw std::runtime_error("Both L/W/H (ALPS names) and " + e.first + " are given; give one of them");
            p.supply(e.first, e.second);
        }
    }
#endif
}

} // namespace pimc_worm_input

#endif // PIMC_WORM_ALPS_INPUT_HPP
