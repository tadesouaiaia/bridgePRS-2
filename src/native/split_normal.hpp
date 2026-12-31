#pragma once
#include <cmath>
#include <random>

namespace bridge {
// A seeded summary split must use the same sequence on libstdc++ and libc++.
// Fix both the mapping from engine draws and the return order of the pair.
// The second coordinate comes first to retain the original Linux sequence.
class SplitNormal {
    bool ready_ = false;
    double saved_ = 0.0;

    static double coordinate(std::mt19937_64& rng) {
        const double u = static_cast<double>(rng()) * 0x1p-64;
        // A uint64_t just below the maximum can round up to 2^64.
        return 2.0 * (u < 1.0 ? u : std::nextafter(1.0, 0.0)) - 1.0;
    }
public:
    double operator()(std::mt19937_64& rng) {
        if (ready_) {
            ready_ = false;
            return saved_;
        }
        // Marsaglia polar method.
        for (;;) {
            const double x = coordinate(rng);
            const double y = coordinate(rng);
            const double radius2 = x*x + y*y;
            if (radius2 == 0.0 || radius2 > 1.0) continue;
            const double factor = std::sqrt(-2.0 * std::log(radius2) / radius2);
            saved_ = x * factor;
            ready_ = true;
            return y * factor;
        }
    }
};
}
