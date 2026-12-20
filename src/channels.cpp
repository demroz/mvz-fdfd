#include <mvz/channels.hpp>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace mvz {
std::vector<PupilSample> make_pupil_grid(const PupilGrid& grid)
{
    const auto positive = [](Real x) { return std::isfinite(x) && x > 0; };
    if (!positive(grid.period_x) || !positive(grid.period_y) ||
        !positive(grid.wavelength) || !std::isfinite(grid.numerical_aperture) ||
        grid.numerical_aperture < 0 || grid.max_candidate_points == 0)
        throw std::invalid_argument("Pupil periods/wavelength must be positive; NA must be nonnegative");

    // Calculate bounds in double even for a float build, with explicit limits
    // before converting to integer indices or allocating storage.
    const double na = grid.numerical_aperture;
    const double du = double(grid.wavelength) / grid.period_x;
    const double dv = double(grid.wavelength) / grid.period_y;
    const double k0 = 2 * std::numbers::pi / double(grid.wavelength);
    if (!std::isfinite(du) || !std::isfinite(dv) || du <= 0 || dv <= 0 ||
        !std::isfinite(k0) || k0 <= 0)
        throw std::overflow_error("Pupil coordinate scale is not representable");
    const double mx = std::floor(na / du);
    const double my = std::floor(na / dv);
    const double candidates = (2 * mx + 1) * (2 * my + 1);
    if (!std::isfinite(candidates) || mx >= std::numeric_limits<int>::max() ||
        my >= std::numeric_limits<int>::max() || candidates > grid.max_candidate_points)
        throw std::length_error("Pupil grid exceeds candidate-point limit");

    const int mmax = static_cast<int>(mx), nmax = static_cast<int>(my);
    std::vector<PupilSample> samples;
    for (int n = -nmax; n <= nmax; ++n) {
        for (int m = -mmax; m <= mmax; ++m) {
            const double u = m * du, v = n * dv;
            if (std::hypot(u, v) > na) continue;
            const double kx = k0 * u, ky = k0 * v;
            if (std::abs(kx) > std::numeric_limits<Real>::max() ||
                std::abs(ky) > std::numeric_limits<Real>::max())
                throw std::overflow_error("Pupil wavevector is not representable");
            samples.push_back({m, n, Real(kx), Real(ky), Real(u), Real(v)});
        }
    }
    return samples;
}
}
