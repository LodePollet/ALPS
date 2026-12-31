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

// The simulation for the ZC of this program's lattice: worm is a template on
// ZC, defined in the three .ipp files.

#include "worm.ipp"
#include "worm.update.ipp"
#include "worm.output.ipp"

template class worm<LATTICE::zcmax>;
