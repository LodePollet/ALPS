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

// The simulation worm<ZC> for the lattice of the parameters: pimc_worm_alps
// is built for ZC = 2, 3, 4, 6, 8 and 12 (worm.instance.cpp, CMakeLists.txt)
// and runs the smallest that holds the lattice's largest number of neighbors
// of a site; a program with a lattice of its own runs its LATTICE::zcmax. See
// docs/alps_lattice_design.md, section 2.2.

#include "worm.hpp"

#include <cstddef>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace pimc_worm {

template <std::size_t ZC> using zc_constant = std::integral_constant<std::size_t, ZC>;

// The smallest ZC that pimc_worm_alps is built for and that holds a site with
// max_degree neighbors.
inline std::size_t choose_zc(std::size_t max_degree) {
    for (std::size_t zc : {2, 3, 4, 6, 8, 12})
        if (max_degree <= zc) return zc;
    throw std::runtime_error("a site has " + std::to_string(max_degree)
                             + " neighbors, more than 12, the most pimc_worm is built for");
}

// Calls f(zc_constant<ZC>()) with the ZC of the lattice of the parameters,
// which are defined (define_parameters) and returns its result.
template <class F> decltype(auto) with_zc(alps::params const& parameters, F&& f) {
#ifdef PIMC_WORM_ALPS_LATTICE
    switch (choose_zc(alps_lattice(parameters).max_degree())) {
    case 2: return f(zc_constant<2>());
    case 3: return f(zc_constant<3>());
    case 4: return f(zc_constant<4>());
    case 6: return f(zc_constant<6>());
    case 8: return f(zc_constant<8>());
    case 12: return f(zc_constant<12>());
    }
    static_assert(alps_lattice::zcmax == 12, "with_zc: a case for every ZC of choose_zc");
    throw std::logic_error("with_zc: no case for the ZC that choose_zc returned");
#else
    return f(zc_constant<LATTICE::zcmax>());
#endif
}

} // namespace pimc_worm
