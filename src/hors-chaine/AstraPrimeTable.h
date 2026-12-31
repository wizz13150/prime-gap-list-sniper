#pragma once
#include <algorithm>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

// Same exact ordered primes as a whole-domain Eratosthenes sieve. Only the
// transient composite representation changes: odd integers in a cache-sized
// segment, with the next odd multiple carried across segments. No PRP tests,
// external file, trust cache, thread pool, or GPU work is used here.
inline std::vector<uint32_t> astra_prime_table(uint32_t count,
                                             uint32_t segment_size = 32768u) {
  if (segment_size == 0u) throw std::invalid_argument("zero prime segment");
  std::vector<uint32_t> result;
  if (count == 0u) return result;
  result.reserve(count);
  result.push_back(2u);
  if (count == 1u) return result;
  // Every composite uint32 has a prime factor <=65535. Small independent
  // sieve supplies exactly those factors; no estimate of the nth prime.
  std::vector<uint8_t> base_composites(65536u, 0u);
  std::vector<uint32_t> factors;
  std::vector<uint64_t> next;
  for (uint32_t p = 3u; p < 65536u; p += 2u) {
    if (base_composites[p]) continue;
    factors.push_back(p);
    next.push_back((static_cast<uint64_t>(p) * p - 3u) / 2u);
    if (p <= 255u) {
      for (uint32_t x = p * p; x < 65536u; x += 2u * p) base_composites[x] = 1u;
    }
  }
  std::vector<uint8_t> composite(segment_size);
  constexpr uint64_t odd_count =
      (static_cast<uint64_t>((std::numeric_limits<uint32_t>::max)()) - 3u) / 2u + 1u;
  for (uint64_t first = 0u; first < odd_count; first += segment_size) {
    const uint32_t size = static_cast<uint32_t>(
        std::min<uint64_t>(segment_size, odd_count - first));
    std::fill(composite.begin(), composite.begin() + size, 0u);
    const uint64_t end = first + size;
    for (size_t i = 0u; i < factors.size(); ++i) {
      const uint64_t square_index =
          (static_cast<uint64_t>(factors[i]) * factors[i] - 3u) / 2u;
      if (square_index >= end) break;
      uint64_t j = next[i] - first;
      for (; j < size; j += factors[i]) composite[static_cast<size_t>(j)] = 1u;
      next[i] = first + j;
    }
    for (uint32_t j = 0u; j < size; ++j) {
      if (composite[j]) continue;
      result.push_back(static_cast<uint32_t>(3u + 2u * (first + j)));
      if (result.size() == count) return result;
    }
  }
  throw std::out_of_range("requested prime table exceeds uint32 domain");
}
