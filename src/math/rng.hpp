#pragma once
// Deterministic xoshiro256** generator (Blackman & Vigna 2018) seeded via splitmix64.
// Every stochastic source (sensor noise, turbulence, dispersions) owns a forked stream so
// that adding a consumer never shifts the sequence seen by another.
#include <cstdint>
#include <cmath>
#include <numbers>

namespace gnc {

constexpr std::uint64_t splitmix64(std::uint64_t& s) {
    std::uint64_t z = (s += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

class Rng {
public:
    constexpr explicit Rng(std::uint64_t seed = 0x5DEECE66Dull) { reseed(seed); }

    constexpr void reseed(std::uint64_t seed) {
        std::uint64_t s = seed;
        for (auto& w : s_) w = splitmix64(s);
        has_spare_ = false;
    }

    constexpr std::uint64_t next() {
        const std::uint64_t result = rotl(s_[1] * 5, 7) * 9;
        const std::uint64_t t = s_[1] << 17;
        s_[2] ^= s_[0];
        s_[3] ^= s_[1];
        s_[1] ^= s_[2];
        s_[0] ^= s_[3];
        s_[2] ^= t;
        s_[3] = rotl(s_[3], 45);
        return result;
    }

    // 53-bit mantissa uniform in [0, 1).
    constexpr double uniform() { return static_cast<double>(next() >> 11) * 0x1.0p-53; }
    constexpr double uniform(double lo, double hi) { return lo + (hi - lo) * uniform(); }

    // Box-Muller (polar-free form) with cached spare deviate.
    double normal() {
        if (has_spare_) { has_spare_ = false; return spare_; }
        double u1 = uniform();
        while (u1 <= 1e-300) u1 = uniform();
        const double u2 = uniform();
        const double r = std::sqrt(-2.0 * std::log(u1));
        const double th = 2.0 * std::numbers::pi * u2;
        spare_ = r * std::sin(th);
        has_spare_ = true;
        return r * std::cos(th);
    }
    double normal(double mean, double sigma) { return mean + sigma * normal(); }

    // Independent child stream; identical (parent state, stream_id) always yields the same child.
    constexpr Rng fork(std::uint64_t stream_id) const {
        std::uint64_t h = s_[0] ^ rotl(s_[1], 13) ^ rotl(s_[2], 29) ^ rotl(s_[3], 47);
        h ^= 0xD1B54A32D192ED03ull * (stream_id + 1);
        return Rng(splitmix64(h));
    }

private:
    static constexpr std::uint64_t rotl(std::uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    std::uint64_t s_[4]{};
    double spare_ = 0.0;
    bool has_spare_ = false;
};

}  // namespace gnc
