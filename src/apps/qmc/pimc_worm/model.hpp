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

#pragma once

#include "lattice.hpp"
#include <math.h>
#include <map>
#include <ostream>
#include <regex>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

// A model gives the weights of the worm algorithm as a coupling of a site or
// bond times an occupation-number factor that is the same for every site and
// bond:
//   site, diagonal:      interaction * site_interaction(n) + field * site_field(n)
//   site, off-diagonal:  site_offdiag(n1, n2), the matrix element of the worm
//   bond, diagonal:      diag * bond_diag(n, m)
//   bond, off-diagonal:  offdiag * bond_offdiag(n1, n2, m1, m2)
// The couplings depend on the site or bond type of the lattice: the value of
// `t_hop` for bonds of type 1 is `t_hop1` when given, otherwise `t_hop`.
class model {
public:
  using StateType = int;

  struct site_coupling { double interaction; double field; };
  struct bond_coupling { double diag; double offdiag; };

  model(alps::params const& params) {
    model_name = params["model"].as<std::string>();
    nmin = 0;
    nmax = 100;
  };

  virtual ~model() {}

  virtual double site_interaction(const StateType n) const = 0;
  virtual double site_field(const StateType n) const = 0;
  virtual double site_offdiag(const StateType n1, const StateType n2) const = 0;
  virtual double bond_diag(const StateType n, const StateType m) const = 0;
  virtual double bond_offdiag(const StateType n1, const StateType n2, const StateType m1, const StateType m2) const = 0;

  virtual double stateval(const StateType n) const = 0;

  StateType get_nmax() const { return nmax;}
  StateType get_nmin() const { return nmin;}

  static void define_parameters(alps::params& params) {
    params.define<std::string>("model", "BoseHubbard", "name of the Hamiltonian. Choose either BoseHubbard or XXZ");
  }

  static bool parameters_supplied(alps::params const& params) {
    return params.supplied("model");
  }

  bool range_fail(const StateType n) const {
    return n < nmin || n > nmax;
  }
  std::string get_name() const { return model_name;}

  // Reads the couplings of the site and bond types the lattice has. A typed
  // coupling for a type the lattice does not have is refused, and so is a
  // negative off-diagonal coupling, which would give negative weights.
  void set_types(alps::params const& params, std::set<int> const& site_types, std::set<int> const& bond_types) {
    check_typed(params, site_names(), site_types, "site");
    check_typed(params, bond_names(), bond_types, "bond");
    if (!params.is_restored()) {
      check_untyped(params, site_names(), site_types, "site");
      check_untyped(params, bond_names(), bond_types, "bond");
    }
    site_types_ = site_types;
    bond_types_ = bond_types;
    site_c.clear();
    bond_c.clear();
    for (int k : site_types) site_c[k] = read_site(params, k);
    for (int k : bond_types) {
      bond_c[k] = read_bond(params, k);
      if (bond_c[k].offdiag < 0)
        throw std::runtime_error(bond_names().back() + " = " + std::to_string(bond_c[k].offdiag) + " for bonds of type "
                                 + std::to_string(k) + ": a negative " + bond_names().back()
                                 + " gives negative weights (a sign problem), which pimc_worm cannot simulate");
    }
  }

  site_coupling const& site_couplings(const int type) const { return site_c.at(type); }
  bond_coupling const& bond_couplings(const int type) const { return bond_c.at(type); }

  void print_params(std::ostream& os) const {
    os << "# model : name                                      : " << model_name << "\n";
    os << "# model : nmin, nmax                                : " << nmin << "\t" << nmax << "\n";
    print_couplings(os, site_names(), site_types_, "site", [this](int k) {
      site_coupling const& c = site_c.at(k);
      return std::vector<double>{c.interaction, c.field};
    });
    print_couplings(os, bond_names(), bond_types_, "bond", [this](int k) {
      bond_coupling const& c = bond_c.at(k);
      return std::vector<double>{c.diag, c.offdiag};
    });
  }

protected:
  // Native names of the couplings, in the order of site_coupling
  // (interaction, field) and bond_coupling (diag, offdiag); an empty name is
  // a coupling the model does not have.
  virtual std::vector<std::string> site_names() const = 0;
  virtual std::vector<std::string> bond_names() const = 0;
  virtual site_coupling read_site(alps::params const& params, int type) const = 0;
  virtual bond_coupling read_bond(alps::params const& params, int type) const = 0;

  // Defines the typed couplings name0, name1, ... that are supplied, so that
  // they are read, checked and saved with the checkpoint.
  static void define_typed(alps::params& params, std::vector<std::string> const& names) {
    std::vector<std::string> typed_names;
    for (auto const& kv : params.supplied_text())
      for (std::string const& name : names) {
        if (name.empty() || !std::regex_match(kv.first, std::regex(name + "[0-9]+"))) continue;
        if (std::regex_match(kv.first, std::regex(name + "0[0-9]+")))
          throw std::runtime_error(kv.first + ": write the type without a leading zero");
        typed_names.push_back(kv.first);
      }
    for (std::string const& n : typed_names)
      if (!params.defined(n)) params.define<double>(n, "coupling " + n + " for sites or bonds of that type");
  }

  // The coupling `name` of sites or bonds of type `type`.
  static double typed(alps::params const& params, std::string const& name, int type) {
    std::string const n = name + std::to_string(type);
    return params.defined(n) ? params[n].as<double>() : params[name].as<double>();
  }

  std::string model_name;
  StateType nmax;
  StateType nmin;

private:
  // A typed coupling for a type the lattice does not have is refused unless
  // it is 0, as generic ALPS input sets t' = 0 for lattices of one bond type.
  static void check_typed(alps::params const& params, std::vector<std::string> const& names,
                          std::set<int> const& types, std::string const& what) {
    for (auto const& kv : params) {
      for (std::string const& name : names) {
        std::smatch m;
        if (name.empty() || !std::regex_match(kv.first, m, std::regex(name + "([0-9]+)"))) continue;
        if (m[1].length() > 9 || !types.count(std::stoi(m[1].str()))) {
          if (params[kv.first].as<double>() == 0) continue;
          std::string have;
          for (int k : types) have += (have.empty() ? "" : ", ") + std::to_string(k);
          throw std::runtime_error(kv.first + " is given, but the lattice has no " + what + "s of type "
                                   + m[1].str() + " (its " + what + " types: " + have + ")");
        }
      }
    }
  }

  // Typed couplings given for some types: every other type needs the untyped
  // value given too, rather than taking pimc_worm's default (t_hop = 1,
  // U_on = 4, ...), which ALPS would not give it either.
  static void check_untyped(alps::params const& params, std::vector<std::string> const& names,
                            std::set<int> const& types, std::string const& what) {
    for (std::string const& name : names) {
      if (name.empty() || params.supplied(name)) continue;
      std::string given;
      for (int k : types)
        if (params.defined(name + std::to_string(k))) given = name + std::to_string(k);
      if (given.empty()) continue;
      for (int k : types)
        if (!params.defined(name + std::to_string(k)))
          throw std::runtime_error(given + " is given, but neither " + name + std::to_string(k) + " nor " + name
                                   + " for the " + what + "s of type " + std::to_string(k));
    }
  }

  template <typename Values>
  static void print_couplings(std::ostream& os, std::vector<std::string> const& names, std::set<int> const& types,
                              std::string const& what, Values values) {
    for (int k : types) {
      std::vector<double> const v = values(k);
      for (size_t i = 0; i < names.size(); ++i) {
        if (names[i].empty()) continue;
        std::string label = names[i];
        if (types.size() > 1) label += " (" + what + " type " + std::to_string(k) + ")";
        label.resize(std::max<size_t>(label.size(), 42), ' ');
        os << "# model : " << label << ": " << v[i] << "\n";
      }
    }
  }

  std::set<int> site_types_, bond_types_;
  std::map<int, site_coupling> site_c;
  std::map<int, bond_coupling> bond_c;
};


// H = - sum_<ij> t (b^dagger_i b_j + h.c.) + sum_<ij> V n_i n_j
//     + sum_i (U/2 n_i (n_i - 1) - mu n_i)
class BoseHubbard : public model {
public:
  BoseHubbard(alps::params const& params)
    : model(params)
  {
    nmin = 0;
    nmax = params["nmax"].as<StateType>();
  }

  static void define_custom_model_parameters(alps::params & params) {
    params
      .define<double>("t_hop",                1.0,    "hopping amplitude in the Bose-Hubbard model t b^{\\dagger}_i b_j; t_hop0, t_hop1, ... for bond types")
      .define<double>("U_on",                 4.0,    "on-site density-density repulsion in Bose-Hubbard model U n_i(n_i-1); U_on0, ... for site types")
      .define<double>("V_nn",                 0.0,    "nearest neighbor density density repulsion in Bose-Hubbard model V n_i n_j; V_nn0, ... for bond types")
      .define<double>("mu",                   0.7,    "chemical potential - mu n_i; mu0, mu1, ... for site types")
      .define<int>("nmax",                    10,     "maximum occupation number");
    define_typed(params, {"U_on", "mu", "V_nn", "t_hop"});
  }

  double stateval(const StateType n) const override {
    return n*1.;
  }

  double site_offdiag(const StateType n1, const StateType n2) const override {
    if (range_fail(n1) || range_fail(n2)) return 0;
    if (n1 == n2 + 1) {
      return sqrt(n1 * 1.);
    }
    else if (n2 == n1 + 1) {
      return sqrt(n2 * 1.);
    }
    return 0;
  }

  double site_interaction(const StateType n) const override { return n * (n-1.)/2.; }
  double site_field(const StateType n) const override { return -n * 1.; }

  double bond_diag(const StateType n, const StateType m) const override { return n * m * 1.; }

  double bond_offdiag(const StateType n1, const StateType n2, const StateType m1, const StateType m2) const override {
    if (range_fail(n1) || range_fail(n2) || range_fail(m1) || range_fail(m2))  return 0;
    if ((n1 == n2 + 1) && (m2 == m1 + 1)) {
      return sqrt(n1 * m2 * 1.);
    }
    else if  ((n2 == n1 + 1) && (m1 == m2 + 1)) {
      return sqrt(n2 * m1 * 1.);
    }
    return 0.;
  }

protected:
  std::vector<std::string> site_names() const override { return {"U_on", "mu"}; }
  std::vector<std::string> bond_names() const override { return {"V_nn", "t_hop"}; }
  site_coupling read_site(alps::params const& p, int k) const override { return {typed(p, "U_on", k), typed(p, "mu", k)}; }
  bond_coupling read_bond(alps::params const& p, int k) const override { return {typed(p, "V_nn", k), typed(p, "t_hop", k)}; }
};


//the Hamiltonian is H_XXZ =
//         + \sum_{\langle i, j\rangle}( Jzz*(S_i^z*S_j^z) - 1/2 * Jpm*(S_i^{+}S_j^{-} + S_i^{-}S_j^{+}) ) +
//         - \sum_i h * S_i^z
class XXZ : public model {
public:
  XXZ(alps::params const& params)
    : model(params)
  {
    nmin = 0;
    nmax = params["nmax"].as<StateType>();
    Sspin = nmax/2.0;
  }

  static void define_custom_model_parameters(alps::params & params) {
    params
      .define<double>("Jpm",            1.0,    "XX coupling; Jpm0, Jpm1, ... for bond types")
      .define<double>("Jzz",            1.0,    "Z coupling; Jzz0, Jzz1, ... for bond types")
      .define<double>("h",              0.2,    "ext. field coupling; h0, h1, ... for site types")
      .define<int>("nmax",                1,    "2S (two times spin)");
    define_typed(params, {"h", "Jzz", "Jpm"});
  }

  double site_offdiag(const StateType n1, const StateType n2) const override {
    if (range_fail(n1) || range_fail(n2)) return 0;
    if (n2 == n1 + 1) return sqrt( Sspin * (Sspin + 1.) - stateval(n1) * stateval(n2));
    if (n1 == n2 + 1) return sqrt( Sspin * (Sspin + 1.) - stateval(n1) * stateval(n2));
    return 0;
  }

  double stateval(const StateType n) const override{
    return (n - Sspin);
  }

  double site_interaction(const StateType) const override { return 0.; }
  double site_field(const StateType n) const override { return -stateval(n); }

  double bond_diag(const StateType n, const StateType m) const override {
    return stateval(n) * stateval(m);
  }

  double bond_offdiag(const StateType n1, const StateType n2, const StateType m1, const StateType m2) const override {
    if (range_fail(n1) || range_fail(n2) || range_fail(m1) || range_fail(m2))  return 0;
    double sq1 = sqrt(Sspin * (Sspin+1.) - stateval(n1)*stateval(n2));
    double sq2 = sqrt(Sspin * (Sspin+1.) - stateval(m1)*stateval(m2));
    if ((n2 == n1 + 1 && m1 == m2 + 1) || (n1 == n2 + 1 && m2 == m1 + 1)) {
        return 0.5 * sq1 * sq2;
    }
    return 0;
  }

protected:
  std::vector<std::string> site_names() const override { return {"", "h"}; }
  std::vector<std::string> bond_names() const override { return {"Jzz", "Jpm"}; }
  site_coupling read_site(alps::params const& p, int k) const override { return {0., typed(p, "h", k)}; }
  bond_coupling read_bond(alps::params const& p, int k) const override { return {typed(p, "Jzz", k), typed(p, "Jpm", k)}; }

private:
  double Sspin;
};

