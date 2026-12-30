#pragma once
// Philox4x32-10 counter-based generator [Salmon et al., SC11, doi:10.1145/2063384.2063405].
// The random numbers of an event depend only on (seed, event), so every backend, batch size
// and number of threads gives the same events.

#include <cstddef>
#include <cstdint>

#include "portability.h"

struct Philox {
  std::uint32_t word[4];

  HOST_DEVICE Philox(std::uint32_t c0, std::uint32_t c1, std::uint32_t c2, std::uint32_t c3, std::uint32_t k0,
                     std::uint32_t k1)
      : word{c0, c1, c2, c3} {
    for (int round = 0; round < 10; ++round) {
      const std::uint64_t a = std::uint64_t{0xD2511F53u} * word[0];
      const std::uint64_t b = std::uint64_t{0xCD9E8D57u} * word[2];
      word[0] = static_cast<std::uint32_t>(b >> 32) ^ word[1] ^ k0;
      word[1] = static_cast<std::uint32_t>(b);
      word[2] = static_cast<std::uint32_t>(a >> 32) ^ word[3] ^ k1;
      word[3] = static_cast<std::uint32_t>(a);
      k0 += 0x9E3779B9u;
      k1 += 0xBB67AE85u;
    }
  }

  // i-th (0 or 1) double strictly between 0 and 1, from 52 random bits
  HOST_DEVICE double uniform(int i) const {
    const std::uint64_t bits = (std::uint64_t{word[2 * i]} << 32 | word[2 * i + 1]) >> 12;
    return (static_cast<double>(bits) + 0.5) * (1.0 / 4503599627370496.0);
  }
};
