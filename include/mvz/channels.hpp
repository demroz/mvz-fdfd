#pragma once
#include <mvz/config.hpp>
#include <cstddef>
#include <vector>

namespace mvz {
// All lengths use one consistent unit. Wavelength is the vacuum wavelength.
// Pupil coordinates are kx/k0 and ky/k0, so radius is NA = n sin(theta).
struct PupilGrid {
    Real period_x;
    Real period_y;
    Real wavelength;
    Real numerical_aperture = 1;
    std::size_t max_candidate_points = 1'000'000;
};

// One reciprocal-lattice direction, NOT an internal eigenmode or a polarized
// channel. Polarization/port normalization will be defined by the scattering API.
struct PupilSample {
    int m, n;
    Real kx, ky;
    Real u, v;
};

// Unshifted rectangular supercell (q = 0). Includes the pupil boundary;
// boundary samples require separate grazing/port classification before solving.
// Deterministic order: n outer, m inner. Throws for invalid or oversized inputs.
std::vector<PupilSample> make_pupil_grid(const PupilGrid& grid);
}
