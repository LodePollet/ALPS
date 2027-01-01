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

// The simulation for one ZC: worm is a template on ZC, defined in the three
// .ipp files. pimc_worm compiles this file once for each ZC it is built for
// (PIMC_WORM_ZC, worm.dispatch.hpp).

#include "worm.ipp"
#include "worm.update.ipp"
#include "worm.output.ipp"

#ifndef PIMC_WORM_ZC
#error "PIMC_WORM_ZC is the ZC to compile this file for (CMakeLists.txt)"
#endif
template class worm<PIMC_WORM_ZC>;
