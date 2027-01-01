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

#pragma once

// The lattice of pimc_worm, from the ALPS lattice library (alps::graph_helper).
// It keeps the interface of worm's former hand-written lattices, now
// test/lattice.hpp, so that worm uses it unchanged. See
// docs/alps_lattice_design.md.

#include <algorithm>
#include <array>
#include <cstddef>
#include <iostream>
#include <map>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <alps/lattice/graph_helper.h>
#include <alps/ngs/make_deprecated_parameters.hpp>
#include <alps/parameter.h>
#include <alps/params.hpp>

// A winding vector: the displacement of a hop, or of all worldlines, in units
// of the primitive vectors of the lattice, an integer in each of up to three
// directions (0 beyond the lattice's dimension).
struct winding {
    std::array<int, 3> w{};

    int& operator[](std::size_t d) {return w[d];}
    int operator[](std::size_t d) const {return w[d];}
    static constexpr std::size_t size() {return 3;}
    auto begin() const {return w.begin();}
    auto end() const {return w.end();}
    bool is_zero() const {return *this == winding{};}

    winding& operator+=(winding const& o) {
        for (std::size_t d = 0; d < 3; ++d) w[d] += o.w[d];
        return *this;
    }
    friend winding operator*(winding v, int k) {
        for (int& x : v.w) x *= k;
        return v;
    }
    friend winding operator-(winding v) {return v * -1;}
    friend bool operator==(winding const& a, winding const& b) {return a.w == b.w;}
    friend bool operator!=(winding const& a, winding const& b) {return !(a == b);}
    friend std::ostream& operator<<(std::ostream& os, winding const& v) {
        return os << "(" << v.w[0] << ", " << v.w[1] << ", " << v.w[2] << ")";
    }
};

struct alps_lattice {
    // Capacity of a winding vector; the lattice's own dimension is get_dim().
    static constexpr size_t dim = 3;
    // The largest number of neighbors of a site that pimc_worm is built for;
    // it runs the smallest ZC that holds max_degree() (worm.dispatch.hpp).
    static constexpr size_t zcmax = 12;

    using SiteType = int;
    using SiteIndex = int;
    using BondIndex = size_t;
    using BondType = std::pair<size_t, size_t>;
    using DirectionIndex = size_t;
    using Direction = winding;
    static_assert(Direction::size() == dim, "a winding vector holds every direction");

    // Refuses worm's own names of its lattices, in an input and in the
    // parameters of a checkpoint of the former per-lattice programs
    // (pimc_worm_chain, ...), which define them. Call it on restored
    // parameters too.
    static void refuse_worm_names(alps::params const& params) {
        for (char const* name : {"Lx", "Ly", "Lz", "pbcx", "pbcy", "pbcz"})
            if (params.supplied(name) || params.defined(name))
                throw std::runtime_error(std::string(name) + " is no longer a parameter: pimc_worm names the lattice "
                                         "as ALPS does, with LATTICE and L, W, H, and open boundaries with an open "
                                         "lattice such as \"open chain lattice\" (see the README). A checkpoint "
                                         "of pimc_worm_chain, pimc_worm_square, ... cannot be resumed.");
    }

    static void define_parameters(alps::params& params) {
        // No defaults: an input that names no lattice, or no L for a lattice,
        // is refused (to_parameters); a GRAPH needs no L. A checkpoint of a
        // run that took the former default L = 4 holds it and resumes.
        params.define<std::string>("LATTICE", "", "name of the lattice in the ALPS lattice library")
              .define<int>("L", 0, "linear size of the lattice, required with LATTICE (W, H and LATTICE_LIBRARY "
                                   "are passed on when supplied)");
    }

    static bool parameters_supplied(alps::params const& params) {
        return params.supplied("LATTICE") && params.supplied("L");
    }

    explicit alps_lattice(alps::params const& params)
        : alps_lattice(to_parameters(params)) {}

    explicit alps_lattice(alps::Parameters const& p) {
        alps::graph_helper<> g(p);
        name_ = static_cast<std::string>(p.defined("GRAPH") ? p["GRAPH"] : p["LATTICE"]);
        // A GRAPH, named by GRAPH or by LATTICE when the library has a graph
        // and no lattice of that name (as graph_helper decides), has no cells
        // and no lattice directions, even when it gives a dimension: it is
        // one cell holding all sites, without winding numbers.
        is_graph_ = !(p.defined("LATTICE") && g.has_lattice(name_)) && g.has_graph(name_);
        dim_ = is_graph_ ? 0 : g.dimension();
        if (!is_graph_ && (dim_ < 1 || dim_ > dim))
            throw std::runtime_error("pimc_worm supports lattices of dimension 1 to 3, not " + std::to_string(dim_));
        const size_t Nsites = g.num_sites();

        // Cell offsets of every site. Sites are numbered cell by cell, as in
        // test/lattice.hpp: site = cell index * n_basis + basis index.
        extent_.assign(dim, 1);
        periodic_.assign(dim, false);
        offset_.assign(Nsites, std::array<int, dim>{0, 0, 0});
        if (is_graph_) {
            n_basis_ = Nsites;
        }
        else {
            size_t Ncells = 0;
            for (size_t d = 0; d < dim_; ++d) {
                extent_[d] = g.lattice().extent(d);
                periodic_[d] = g.lattice().boundary(d) == "periodic";
            }
            for (auto c = g.cells(); c.first != c.second; ++c.first) ++Ncells;
            if (Ncells == 0 || Nsites % Ncells != 0)
                throw std::runtime_error("pimc_worm cannot use a depleted lattice");
            n_basis_ = Nsites / Ncells;
            for (auto c = g.cells(); c.first != c.second; ++c.first) {
                auto const off = alps::offset(*c.first, g.lattice());
                size_t const cell = alps::index(*c.first, g.lattice());
                for (size_t b = 0; b < n_basis_; ++b)
                    for (size_t d = 0; d < dim_; ++d)
                        offset_[cell * n_basis_ + b][d] = off[d];
            }
        }

        // Neighbor tables in bond-index order: the direction index is the
        // slot in a site's neighbor list, filled from both ends of each bond.
        std::vector<std::pair<size_t, std::pair<size_t, size_t>>> bonds;
        std::vector<std::array<int, dim>> crossing;
        std::vector<int> bond_types;
        for (auto b = g.bonds(); b.first != b.second; ++b.first) {
            size_t const s = g.source(*b.first), t = g.target(*b.first);
            if (s == t)
                throw std::runtime_error("pimc_worm cannot use a lattice with a bond from a site to itself");
            alps::boundary_crossing const bc = boost::get(alps::boundary_crossing_t(), g.graph(), *b.first);
            std::array<int, dim> cr{0, 0, 0};
            for (size_t d = 0; d < dim_; ++d) cr[d] = bc.crosses(d);
            bonds.push_back({static_cast<size_t>(g.index(*b.first)), {s, t}});
            crossing.push_back(cr);
            bond_types.push_back(static_cast<int>(g.bond_type(*b.first)));
        }
        std::vector<size_t> order(bonds.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::sort(order.begin(), order.end(), [&](size_t i, size_t j) { return bonds[i].first < bonds[j].first; });

        sites_.assign(Nsites, std::vector<neighbor>());
        site_types_.resize(Nsites);
        for (size_t s = 0; s < Nsites; ++s) site_types_[s] = static_cast<int>(g.site_type(g.site(s)));
        for (size_t const i : order) {
            size_t const s = bonds[i].second.first, t = bonds[i].second.second;
            BondType const key = s < t ? BondType(s, t) : BondType(t, s);
            if (!BondIndices_.emplace(key, BondIndices_.size()).second)
                throw std::runtime_error("pimc_worm cannot use a lattice with two bonds between sites "
                                         + std::to_string(s) + " and " + std::to_string(t)
                                         + (is_graph_ ? std::string() : " (is a periodic extent smaller than 3?)"));
            // The winding of a hop s -> t is its displacement in units of the
            // primitive vectors, unwrapped across periodic boundaries: the
            // difference of cell offsets plus the extent for every crossing.
            Direction w;
            for (size_t d = 0; d < dim_; ++d)
                w[d] = offset_[t][d] - offset_[s][d] + crossing[i][d] * static_cast<int>(extent_[d]);
            add_neighbor(s, t, BondIndices_.at(key), bond_types[i], w);
            add_neighbor(t, s, BondIndices_.at(key), bond_types[i], -w);
        }
        for (size_t s = 0; s < Nsites; ++s) {
            // INSERTKINK picks one of the site's bonds; it has none to pick.
            if (sites_[s].empty())
                throw std::runtime_error("site " + std::to_string(s) + " has no bonds; pimc_worm needs every "
                                         "site to have a neighbor");
            if (sites_[s].size() > zcmax)
                throw std::runtime_error("site " + std::to_string(s) + " has " + std::to_string(sites_[s].size())
                                         + " neighbors, more than " + std::to_string(zcmax)
                                         + ", the most pimc_worm is built for");
        }
    }

    size_t get_dim() const {return dim_;}
    size_t get_nbasis() const {return n_basis_;}
    size_t get_zcoord(SiteIndex s) const {return sites_.at(s).size();}
    // The largest number of neighbors of a site.
    size_t max_degree() const {
        size_t d = 0;
        for (auto const& s : sites_) d = std::max(d, s.size());
        return d;
    }
    size_t get_Nsites() const {return sites_.size();}
    size_t get_Nbonds() const {return BondIndices_.size();}
    size_t get_N_nb(SiteIndex s) const {return sites_.at(s).size();}
    size_t get_Ls(int d) const {
      if ((d < 0) || (d > 2)) throw std::runtime_error("call to get_Ls() with invalid argument");
      return extent_[d];
    }
    bool is_periodic(size_t d) const {return periodic_.at(d);}
    // Offset of the cell of site s in units of the primitive vectors.
    std::array<int, dim> const& cell_offset(SiteIndex s) const {return offset_.at(s);}

    SiteType operator[](SiteIndex s) const {return s;}
    SiteType get_site(SiteIndex s) const {return s;}

    bool has_neighbor(SiteIndex s, DirectionIndex dir) const {return dir < sites_.at(s).size();}
    SiteType nb(SiteIndex s, DirectionIndex dir) const {return sites_.at(s).at(dir).site;}

    DirectionIndex get_direction(SiteIndex s1, SiteIndex s2) const {
        auto const& n = sites_.at(s1);
        for (DirectionIndex d = 0; d < n.size(); ++d)
            if (n[d].site == s2) return d;
        throw std::out_of_range("sites " + std::to_string(s1) + " and " + std::to_string(s2) + " are not neighbors");
    }
    DirectionIndex get_opposite_direction(SiteIndex s1, SiteIndex s2) const {return get_direction(s2, s1);}
    BondIndex get_bond_index(SiteIndex s, DirectionIndex dir) const {return sites_.at(s).at(dir).bond;}

    // The ALPS site and bond types, which select the couplings (t0, t1, ...).
    // They are those of the unit cell, the same in every cell.
    int site_type(SiteIndex s) const {return site_types_.at(s);}
    int bond_type(SiteIndex s, DirectionIndex dir) const {return sites_.at(s).at(dir).type;}

    // Winding of a hop from s along direction dir, as directions()[dir] in test/lattice.hpp.
    Direction winding_vector(SiteIndex s, DirectionIndex dir) const {return sites_.at(s).at(dir).winding;}

    // Relative numbering of the cell of s2 w.r.t. the cell of s1, as in test/lattice.hpp.
    // This is NOT symmetric in s1, s2, i.e. relNumbering(s1,s2) != relNumbering(s2,s1)
    size_t relNumbering(SiteType s1, SiteType s2) const {
        size_t r = 0, stride = 1;
        for (size_t d = 0; d < dim_; ++d) {
            int const L = static_cast<int>(extent_[d]);
            r += stride * static_cast<size_t>(((offset_[s2][d] - offset_[s1][d]) % L + L) % L);
            stride *= extent_[d];
        }
        return r;
    }

    void print_name(std::ostream& os) const {
        os << "# lattice: Name                                     : " << name_
           << (is_graph_ ? " (graph" : " (lattice") << " from the ALPS lattice library)\n";
    }

    void print() const {
        std::cout << "# Nsites, dim, zcoord " << sites_.size() << " " << dim_ << " "
                  << sites_.at(0).size() << "\n";
        for (size_t s = 0; s < sites_.size(); ++s) {
            std::cout << "site: " << s << "\t\t" << "has neighbors: ";
            for (size_t d = 0; d < sites_[s].size(); ++d)
                std::cout << sites_[s][d].site << "(dir " << d << ")\t";
            std::cout << std::endl;
        }
        for (auto const& b : BondIndices_){
            std::cout << "bond: " << b.first.first << "," << b.first.second << "\t\t" << "has index: "
                        << b.second << std::endl;
        }
    }

    void print_params(std::ostream& os) const {
        os << "# lattice: dim                                      : " << dim_ << "\n";
        for (size_t d = 0; d < dim_; ++d)
            os << "# lattice: periodic in direction " << d << "                : " << periodic_[d] << "\n";
        os << "# lattice: length                                   : " << "L, W, H  ";
        for (size_t d = 0; d < dim; ++d) os << extent_[d] << "\t";
        os << "num Sites  " << sites_.size() << "\t"
           << "num Bonds  "  << BondIndices_.size() << "\n";
    }

    // alps::params as the ALPS lattice library reads them: the supplied text,
    // with L also when a checkpoint holds it unsupplied, unless a GRAPH is
    // named, which graph_helper refuses together with a LATTICE.
    static alps::Parameters to_parameters(alps::params const& params) {
        alps::Parameters p = alps::make_deprecated_parameters(params);
        if (!params.supplied("GRAPH")) {
            if (params["LATTICE"].as<std::string>().empty())
                throw std::runtime_error("no lattice is given: name one with LATTICE (and L, W, H) or GRAPH, "
                                         "as in ALPS");
            p["LATTICE"] = params["LATTICE"].as<std::string>();
            // Without L the library stops on a lattice ("Cannot evaluate L"),
            // as in ALPS, and takes a graph named by LATTICE.
            if (params.supplied("L") && params["L"].as<int>() < 1)
                throw std::runtime_error("L = " + std::to_string(params["L"].as<int>())
                                         + ": the linear size of the lattice must be positive");
            if (params["L"].as<int>() != 0) p["L"] = std::to_string(params["L"].as<int>());
        }
        return p;
    }

private:
    struct neighbor {
        SiteIndex site;
        BondIndex bond;
        int type;
        Direction winding;
    };

    void add_neighbor(size_t s, size_t t, BondIndex bond, int type, Direction const& w) {
        sites_[s].push_back({static_cast<SiteIndex>(t), bond, type, w});
    }

    std::string name_;
    bool is_graph_;
    size_t dim_;
    size_t n_basis_;
    std::vector<size_t> extent_;
    std::vector<bool> periodic_;
    std::vector<std::array<int, dim>> offset_;
    std::vector<std::vector<neighbor>> sites_;
    std::vector<int> site_types_;
    std::map<BondType, BondIndex> BondIndices_; //without double counting
};
