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

// Checks random_streams.hpp: the generator of each MPI rank.

#include "../random_streams.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cstdint>
#include <random>
#include <set>

namespace {

// The first draws of a stream, as one comparable value
std::array<std::uint32_t, 4> head(std::mt19937 g) {
    return {g(), g(), g(), g()};
}

} // namespace

TEST(RandomStreams, RankZeroIsThePlainSeedSoSerialRunsAreUnchanged) {
    for (std::uint64_t seed : {0ull, 42ull, 91ull, 4294967295ull})
        EXPECT_EQ(head(std::mt19937(static_cast<std::mt19937::result_type>(seed))),
                  head(pimc_worm_rng::generator(seed, 0)));
}

TEST(RandomStreams, RankOneOfOneSeedIsNotRankZeroOfTheNext) {
    // With seed + rank, rank 1 of seed 42 was the serial run with seed 43.
    for (std::uint64_t seed : {0ull, 42ull, 91ull})
        for (std::uint64_t rank = 1; rank < 64; ++rank)
            EXPECT_NE(head(pimc_worm_rng::generator(seed, rank)), head(pimc_worm_rng::generator(seed + rank, 0)))
                << "seed " << seed << " rank " << rank;
}

TEST(RandomStreams, ManyRanksAndNeighbouringSeedsAllDiffer) {
    // 10000 ranks each of seeds 41..43, and their rank 0: with 32-bit seeds
    // two of 10000 ranks would coincide with probability of order 1 %.
    std::set<std::array<std::uint32_t, 4>> heads;
    std::size_t streams = 0;
    for (std::uint64_t seed = 41; seed <= 43; ++seed)
        for (std::uint64_t rank = 0; rank < 10000; ++rank, ++streams)
            heads.insert(head(pimc_worm_rng::generator(seed, rank)));
    EXPECT_EQ(streams, heads.size());
}

TEST(RandomStreams, AreReproducibleAndUseTheHighBitsOfLargeSeeds) {
    EXPECT_EQ(head(pimc_worm_rng::generator(42, 7)), head(pimc_worm_rng::generator(42, 7)));
    const std::uint64_t large = (1ull << 32) + 42;
    EXPECT_NE(head(pimc_worm_rng::generator(large, 7)), head(pimc_worm_rng::generator(42, 7)));
}
