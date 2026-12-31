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
// .ipp files. pimc_worm_alps compiles this file once for each ZC it is built
// for (PIMC_WORM_ZC, worm.dispatch.hpp); a program with a lattice of its own
// once, for LATTICE::zcmax.

#include "worm.ipp"
#include "worm.update.ipp"
#include "worm.output.ipp"

#ifdef PIMC_WORM_ZC
template class worm<PIMC_WORM_ZC>;
#else
template class worm<LATTICE::zcmax>;
#endif
