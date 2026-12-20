#include "vector_field.hpp"
#include <QStringList>
#include <algorithm>
#include <cmath>
#include <numbers>
namespace mvz::studio
{
bool VectorField::load(const QJsonArray &fields, const Project &p)
{
    clear();
    std::array<bool, 6> found{};
    QStringList names{"Ex", "Ey", "Ez", "Hx", "Hy", "Hz"};
    for (int a = 0; a < 3; ++a)
        lengths[a] = p.axes[a].length;
    phase = {std::exp(std::complex<double>(0, 2 * std::numbers::pi * p.kx * lengths[0] / p.wavelength)),
             std::exp(std::complex<double>(0, 2 * std::numbers::pi * p.ky * lengths[1] / p.wavelength))};
    for (const auto &field : fields)
    {
        auto f = field.toObject();
        int c = names.indexOf(f["component"].toString());
        if (c < 0 || found[c])
        {
            clear();
            return false;
        }
        found[c] = true;
        auto &out = components[c];
        auto coords = f["coordinates_um"].toArray();
        auto shape = f["shape"].toArray();
        if (coords.size() != 3 || shape.size() != 3)
        {
            clear();
            return false;
        }
        qint64 count = 1;
        for (int a = 0; a < 3; ++a)
        {
            out.size[a] = shape[a].toInt();
            if (out.size[a] < 1 || out.size[a] > 100000)
            {
                clear();
                return false;
            }
            count *= out.size[a];
            auto ar = coords[a].toArray();
            if (ar.size() != out.size[a])
            {
                clear();
                return false;
            }
            for (auto v : ar)
            {
                double x = v.toDouble(NAN);
                if (!std::isfinite(x) || (!out.coordinates[a].empty() && x <= out.coordinates[a].back()))
                {
                    clear();
                    return false;
                }
                out.coordinates[a].push_back(x);
            }
        }
        if (count > 2000000)
        {
            clear();
            return false;
        }
        for (bool scattered : {false, true})
        {
            auto data = f[scattered ? "scattered" : "total"].toArray();
            if (data.size() != count)
            {
                clear();
                return false;
            }
            auto &values = scattered ? out.scattered : out.total;
            values.reserve(count);
            for (auto v : data)
            {
                auto z = v.toArray();
                if (z.size() != 2 || !std::isfinite(z[0].toDouble(NAN)) || !std::isfinite(z[1].toDouble(NAN)))
                {
                    clear();
                    return false;
                }
                values.emplace_back(z[0].toDouble(), z[1].toDouble());
            }
        }
    }
    ready = std::all_of(found.begin(), found.end(), [](bool b) { return b; });
    if (!ready)
        clear();
    return ready;
}
std::complex<double> VectorField::interpolate(const Component &c, const Point3 &point, bool scattered) const
{
    struct Bracket
    {
        int low, high;
        double t;
        std::complex<double> phaseLow{1}, phaseHigh{1};
    };
    std::array<Bracket, 3> brackets;
    for (int a = 0; a < 3; ++a)
    {
        auto &coords = c.coordinates[a];
        double x = point[a];
        auto upper = std::upper_bound(coords.begin(), coords.end(), x);
        auto &b = brackets[a];
        if (a < 2 && (x < coords.front() || x >= coords.back()))
        {
            b.low = int(coords.size()) - 1;
            b.high = 0;
            double lo = coords.back(), hi = coords.front() + lengths[a];
            if (x < coords.front())
            {
                lo -= lengths[a];
                hi -= lengths[a];
                b.phaseLow = 1.0 / phase[a];
            }
            else
                b.phaseHigh = phase[a];
            b.t = std::clamp((x - lo) / (hi - lo), 0., 1.);
        }
        else if (upper == coords.begin())
        {
            b.low = b.high = 0;
            b.t = 0;
        }
        else if (upper == coords.end())
        {
            b.low = b.high = int(coords.size()) - 1;
            b.t = 0;
        }
        else
        {
            b.high = int(upper - coords.begin());
            b.low = b.high - 1;
            b.t = (x - coords[b.low]) / (coords[b.high] - coords[b.low]);
        }
    }
    const auto &data = scattered ? c.scattered : c.total;
    std::complex<double> result = 0;
    for (int mask = 0; mask < 8; ++mask)
    {
        std::array<int, 3> i;
        std::complex<double> weight = 1;
        for (int a = 0; a < 3; ++a)
        {
            bool upper = mask & (1 << a);
            auto &b = brackets[a];
            i[a] = upper ? b.high : b.low;
            weight *= upper ? b.t * b.phaseHigh : (1 - b.t) * b.phaseLow;
        }
        result += weight * data[i[0] + c.size[0] * (i[1] + c.size[1] * i[2])];
    }
    return result;
}
FieldVector VectorField::sample(const Point3 &p, bool scattered) const
{
    FieldVector v;
    if (!ready)
        return v;
    for (int c = 0; c < 3; ++c)
    {
        v.e[c] = interpolate(components[c], p, scattered);
        v.h[c] = interpolate(components[c + 3], p, scattered);
    }
    return v;
}
VectorGlyph makeGlyph(Point3 p, const FieldVector &v, int family, double phaseDegrees)
{
    VectorGlyph out;
    out.position = p;
    if (family == 2)
    {
        for (int c = 0; c < 3; ++c)
        {
            int a = (c + 1) % 3, b = (c + 2) % 3;
            out.value[c] = .5 * std::real(v.e[a] * std::conj(v.h[b]) - v.e[b] * std::conj(v.h[a]));
            out.magnitude += out.value[c] * out.value[c];
        }
    }
    else
    {
        auto phase = std::exp(std::complex<double>(0, -phaseDegrees * std::numbers::pi / 180));
        auto &field = family == 0 ? v.e : v.h;
        for (int c = 0; c < 3; ++c)
        {
            out.value[c] = std::real(field[c] * phase);
            out.magnitude += std::norm(field[c]);
        }
    }
    out.magnitude = std::sqrt(out.magnitude);
    return out;
}
} // namespace mvz::studio
