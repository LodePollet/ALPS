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

// Couplings of single sites and bonds from a text file (disorder_file):
//
//   # site mu U_on          a header: the columns of the site lines below
//   site 0  0.71 4          site 0 (counted from 0, in the order of
//   site 1  0.64 4          Density_Distribution) gets mu = 0.71, U_on = 4
//   # bond i j t_hop        a header for bond lines ("i j" may be left out)
//   bond 0 1  0.9           the bond between sites 0 and 1 gets t_hop = 0.9
//
// A `#` line whose first word is `site` or `bond` is a header naming the
// couplings, by pimc_worm's names, of the lines of that kind that follow;
// other `#` lines and blank lines are comments. Sites, bonds and couplings
// the file does not give keep the values of the parameters.

#pragma once

#include <cctype>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace pimc_worm_disorder {

struct couplings {
  // values[s][c]: coupling c (an index into the model's site names) of site s
  std::map<std::size_t, std::map<std::size_t, double>> sites;
  // values[{i, j}][c], i < j: coupling c (into the bond names) of bond i-j
  std::map<std::pair<std::size_t, std::size_t>, std::map<std::size_t, double>> bonds;
};

inline std::string read_file(std::string const& name) {
  std::ifstream in(name);
  if (!in) throw std::runtime_error("disorder_file " + name + " cannot be read");
  std::stringstream text;
  text << in.rdbuf();
  return text.str();
}

namespace detail {

inline double number(std::string const& word, std::string const& where) {
  std::size_t end = 0;
  double x = 0;
  try {
    x = std::stod(word, &end);
  }
  catch (std::exception const&) {
    end = 0;
  }
  if (end == 0 || end != word.size() || !std::isfinite(x))
    throw std::runtime_error(where + ": " + word + " is not a number");
  return x;
}

inline std::size_t index(std::string const& word, std::size_t nsites, std::string const& where) {
  if (word.empty() || word.size() > 9
      || word.find_first_not_of("0123456789") != std::string::npos)
    throw std::runtime_error(where + ": " + word + " is not a site number");
  std::size_t const s = std::stoul(word);
  if (s >= nsites)
    throw std::runtime_error(where + ": site " + word + " does not exist; the sites are 0 to "
                             + std::to_string(nsites - 1));
  return s;
}

} // namespace detail

// Reads `text` (the contents of the file `name`, which names it in errors).
// site_names and bond_names are the model's coupling names; an empty name is
// a coupling the model does not have.
inline couplings parse(std::string const& text, std::string const& name, std::size_t nsites,
                       std::vector<std::string> const& site_names, std::vector<std::string> const& bond_names) {
  couplings result;
  std::map<std::string, std::vector<std::size_t>> columns;  // "site", "bond" -> coupling indices
  std::istringstream lines(text);
  std::string line;
  for (std::size_t number = 1; std::getline(lines, line); ++number) {
    std::string const where = name + ", line " + std::to_string(number);
    std::istringstream in(line);
    std::vector<std::string> words;
    for (std::string w; in >> w;) words.push_back(w);
    if (words.empty()) continue;
    if (words[0][0] == '#') {
      if (words[0] != "#") words[0].erase(0, 1);
      else words.erase(words.begin());
      if (words.empty() || (words[0] != "site" && words[0] != "bond")) continue;  // a comment
      std::string const kind = words[0];
      std::vector<std::string> const& names = kind == "site" ? site_names : bond_names;
      std::size_t first = 1;
      if (kind == "bond" && words.size() >= 3 && words[1] == "i" && words[2] == "j") first = 3;
      if (kind == "site" && words.size() >= 2 && words[1] == "i") first = 2;
      std::vector<std::size_t> cols;
      for (std::size_t k = first; k < words.size(); ++k) {
        std::size_t c = 0;
        while (c < names.size() && (names[c].empty() || names[c] != words[k])) ++c;
        if (c == names.size()) {
          std::string known;
          for (auto const& n : names)
            if (!n.empty()) known += (known.empty() ? "" : ", ") + n;
          throw std::runtime_error(where + ": " + words[k] + " is not a " + kind + " coupling of this model ("
                                   + known + ")");
        }
        for (std::size_t c2 : cols)
          if (c2 == c) throw std::runtime_error(where + ": " + words[k] + " is named twice");
        cols.push_back(c);
      }
      if (cols.empty()) throw std::runtime_error(where + ": the " + kind + " header names no coupling");
      columns[kind] = cols;
      continue;
    }
    std::string const& kind = words[0];
    if (kind != "site" && kind != "bond")
      throw std::runtime_error(where + ": a line starts with site, bond or #, not " + kind);
    if (!columns.count(kind))
      throw std::runtime_error(where + ": a " + kind + " line before a header (# " + kind + " ...) naming its columns");
    std::vector<std::size_t> const& cols = columns.at(kind);
    std::size_t const nidx = kind == "site" ? 1 : 2;
    if (words.size() != 1 + nidx + cols.size())
      throw std::runtime_error(where + ": " + std::to_string(words.size() - 1) + " entries, but the header asks for "
                               + std::to_string(nidx) + (nidx == 1 ? " site and " : " sites and ")
                               + std::to_string(cols.size()) + (cols.size() == 1 ? " coupling" : " couplings"));
    std::map<std::size_t, double>* values = nullptr;
    if (kind == "site") {
      std::size_t const s = detail::index(words[1], nsites, where);
      values = &result.sites[s];
    }
    else {
      std::size_t i = detail::index(words[1], nsites, where);
      std::size_t j = detail::index(words[2], nsites, where);
      if (i == j) throw std::runtime_error(where + ": a bond joins two different sites");
      if (i > j) std::swap(i, j);
      values = &result.bonds[{i, j}];
    }
    for (std::size_t k = 0; k < cols.size(); ++k) {
      if (values->count(cols[k]))
        throw std::runtime_error(where + ": this " + kind + "'s "
                                 + (kind == "site" ? site_names : bond_names)[cols[k]] + " is given twice");
      (*values)[cols[k]] = detail::number(words[1 + nidx + k], where);
    }
  }
  if (result.sites.empty() && result.bonds.empty())
    throw std::runtime_error(name + " has no site or bond line, so it sets no coupling");
  return result;
}

} // namespace pimc_worm_disorder
