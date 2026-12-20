#include <mvz/channels.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>

void require(bool condition, const char* message)
{
    if (!condition) throw std::runtime_error(message);
}
template<class Exception, class F> void rejects(F function)
{
    try { function(); }
    catch (const Exception&) { return; }
    throw std::runtime_error("Expected input rejection");
}
int main()
{
    try {
        // The integer lattice inside radius 2 has 13 points including its boundary.
        const auto samples = mvz::make_pupil_grid({2, 2, 1, 1});
        require(samples.size() == 13, "Incorrect circular pupil lattice count");
        for (const auto& p : samples) {
            require(std::hypot(double(p.u), double(p.v)) <= 1, "Outside pupil");
            require(std::abs(double(p.kx) - p.m * std::numbers::pi) < 1e-5,
                    "Incorrect physical reciprocal wavevector");
            require(std::any_of(samples.begin(), samples.end(), [&](const auto& q) {
                return q.m == -p.m && q.n == -p.n;
            }), "Missing reciprocal partner");
        }
        // Halving wavelength increases directions but doesn't change reciprocal spacing.
        const auto finer = mvz::make_pupil_grid({2, 2, mvz::Real(0.5), 1});
        require(finer.size() == 49, "Incorrect wavelength-dependent count");
        const auto rectangle = mvz::make_pupil_grid({1, 2, 1, 1});
        require(rectangle.size() == 7, "Incorrect rectangular pupil count");
        const auto zero = mvz::make_pupil_grid({1, 1, 1, 0});
        require(zero.size() == 1 && zero[0].m == 0 && zero[0].n == 0,
                "NA zero must retain only normal incidence");
        rejects<std::invalid_argument>([] { mvz::make_pupil_grid({0, 1, 1, 1}); });
        rejects<std::invalid_argument>([] { mvz::make_pupil_grid({1, 1, -1, 1}); });
        rejects<std::invalid_argument>([] { mvz::make_pupil_grid({1, 1, 1, -1}); });
        rejects<std::invalid_argument>([] {
            mvz::make_pupil_grid({1, 1, std::numeric_limits<mvz::Real>::quiet_NaN(), 1});
        });
        rejects<std::length_error>([] { mvz::make_pupil_grid({100, 100, 1, 1, 10}); });
        std::cout << "Channel geometry, symmetry, wavelength, and validation checks passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
