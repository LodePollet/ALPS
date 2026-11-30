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

// The random-number generator of one MPI rank.
//
// The generator used to be seeded with seed + rank, so rank k of a run with
// seed S drew the same numbers as rank 0 (or a serial run) with seed S + k:
// averaging jobs with consecutive seeds averaged identical streams and
// under-reported the error (ALPSim/ALPS#391, case 2). Rank 0 keeps the plain
// seed, so serial runs are unchanged. Rank k > 0 seeds the whole Mersenne
// twister state from a std::seed_seq of (seed, k): no 32-bit seed sits in
// between, so streams of different (seed, rank) do not coincide even for
// many ranks, and the algorithm of std::seed_seq is fixed by the standard, so
// the streams are the same on every platform.

#ifndef PIMC_WORM_RANDOM_STREAMS_HPP
#define PIMC_WORM_RANDOM_STREAMS_HPP

#include <cstdint>
#include <random>

namespace pimc_worm_rng {

inline std::mt19937 generator(std::uint64_t seed, std::uint64_t rank) {
    if (rank == 0)
        return std::mt19937(static_cast<std::mt19937::result_type>(seed));
    std::seed_seq words{static_cast<std::uint32_t>(seed), static_cast<std::uint32_t>(seed >> 32),
                        static_cast<std::uint32_t>(rank), static_cast<std::uint32_t>(rank >> 32)};
    return std::mt19937(words);
}

} // namespace pimc_worm_rng

#endif // PIMC_WORM_RANDOM_STREAMS_HPP
