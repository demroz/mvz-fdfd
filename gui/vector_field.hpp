#pragma once
#include "project.hpp"
#include <QJsonArray>
#include <array>
#include <complex>
#include <vector>
namespace mvz::studio
{
using Point3 = std::array<double, 3>;
using ComplexVector = std::array<std::complex<double>, 3>;
struct FieldVector
{
    ComplexVector e{}, h{};
};
// Visualization interpolation only; never changes solver arrays or residuals.
class VectorField
{
  public:
    bool load(const QJsonArray &, const Project &);
    void clear()
    {
        ready = false;
        for (auto &c : components)
            c = {};
    }
    bool valid() const
    {
        return ready;
    }
    FieldVector sample(const Point3 &, bool scattered) const;

  private:
    struct Component
    {
        std::array<std::vector<double>, 3> coordinates;
        std::array<int, 3> size{};
        std::vector<std::complex<double>> total, scattered;
    };
    std::array<Component, 6> components;
    Point3 lengths{};
    std::array<std::complex<double>, 2> phase{};
    bool ready = false;
    std::complex<double> interpolate(const Component &, const Point3 &, bool) const;
};
struct VectorGlyph
{
    Point3 position{}, value{};
    double magnitude = 0;
};
VectorGlyph makeGlyph(Point3, const FieldVector &, int family, double phaseDegrees);
} // namespace mvz::studio
