#pragma once
#include "project.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <map>
#include <numbers>
#include <stdexcept>
#include <vector>
namespace mvz::studio
{
using C = std::complex<double>;
struct YeeOperator
{
    const Project &p;
    const Mesh &mesh;
    std::array<int, 3> count;
    int N;
    double k0;
    std::array<std::vector<C>, 3> forward, backward;
    std::array<C, 3> phase;
    std::array<double, 3> wave, polarization;
    YeeOperator(const Project &project, const Mesh &grid)
        : p(project), mesh(grid), k0(2 * std::numbers::pi / p.wavelength)
    {
        for (int a = 0; a < 3; ++a)
            count[a] = mesh.nodes[a].size() - 1;
        N = count[0] * count[1] * count[2];
        wave = {k0 * p.kx, k0 * p.ky,
                k0 * std::sqrt(p.backgroundN * p.backgroundN - p.kx * p.kx - p.ky * p.ky)};
        polarization = {0, 0, 0};
        polarization[p.polarization == "x" ? 0 : 1] = 1;
        double dot = 0, norm = 0;
        for (int a = 0; a < 3; ++a)
            dot += polarization[a] * wave[a];
        for (int a = 0; a < 3; ++a)
        {
            polarization[a] -= dot * wave[a] / (k0 * k0 * p.backgroundN * p.backgroundN);
            norm += polarization[a] * polarization[a];
        }
        for (auto &v : polarization)
            v /= std::sqrt(norm);
        for (int a = 0; a < 3; ++a)
        {
            phase[a] = std::exp(C(0, wave[a] * p.axes[a].length));
            auto &nodes = mesh.nodes[a];
            forward[a].resize(count[a]);
            backward[a].resize(count[a]);
            for (int i = 0; i < count[a]; ++i)
            {
                double dx = nodes[i + 1] - nodes[i];
                double previous =
                    i ? nodes[i] - nodes[i - 1] : (a < 2 ? nodes.back() - nodes[nodes.size() - 2] : dx);
                auto stretch = [&](double coordinate)
                {
                    double depth = std::max(0.0, std::abs(coordinate) - p.axes[a].length / 2);
                    double strength = p.pmlReflection > 0 ? -(p.pmlOrder + 1) * std::log(p.pmlReflection) /
                                                                (2 * wave[2] * p.axes[a].pml)
                                                          : 4;
                    return a == 2 ? C(1, strength * std::pow(depth / p.axes[a].pml, p.pmlOrder)) : C(1, 0);
                };
                forward[a][i] = C(1) / (dx * stretch((nodes[i] + nodes[i + 1]) / 2));
                backward[a][i] = C(1) / (0.5 * (dx + previous) * stretch(nodes[i]));
            }
        }
    }
    C epsilon(int c, int n) const
    {
        auto ijk = indices(n);
        auto r = position(c, ijk, false);
        C value = 0;
        for (int mask = 0; mask < 8; ++mask)
        {
            auto sample = r;
            for (int a = 0; a < 3; ++a)
                if (a != c)
                    sample[a] += ((mask >> a) & 1 ? 1 : -1) *
                                 (mesh.nodes[a][ijk[a] + 1] - mesh.nodes[a][ijk[a]]) * 1e-7;
            value += material(sample);
        }
        return value / C(8);
    }
    C nodeEpsilon(int n) const
    {
        auto i = indices(n);
        std::array<double, 3> r;
        for (int a = 0; a < 3; ++a)
            r[a] = mesh.nodes[a][i[a]];
        // Point material avoids a zero arithmetic average at a metal/dielectric interface.
        // It is only an invertible scalar weight in the algebraic continuity transform.
        C value = material(r);
        if (std::abs(value) < 1e-12)
            throw std::runtime_error("Continuity formulation requires nonzero nodal permittivity; use "
                                     "curl-curl for ENZ materials.");
        return value;
    }
    C incidentAt(int c, int n) const
    {
        auto r = position(c, indices(n), false);
        double theta = 0;
        for (int a = 0; a < 3; ++a)
            theta += wave[a] * r[a];
        return polarization[c] * std::exp(C(0, theta));
    }
    std::array<int, 3> indices(int n) const
    {
        return {n % count[0], (n / count[0]) % count[1], n / (count[0] * count[1])};
    }
    int index(const std::array<int, 3> &i) const
    {
        return i[0] + count[0] * (i[1] + count[1] * i[2]);
    }
    std::array<double, 3> position(int c, const std::array<int, 3> &i, bool magnetic) const
    {
        std::array<double, 3> r;
        for (int a = 0; a < 3; ++a)
        {
            auto &x = mesh.nodes[a];
            r[a] = ((a == c) != magnetic) ? (x[i[a]] + x[i[a] + 1]) / 2 : x[i[a]];
        }
        return r;
    }
    C material(const std::array<double, 3> &point) const
    {
        auto r = point;
        for (int a = 0; a < 2; ++a)
        {
            double length = p.axes[a].length;
            r[a] -= length * std::floor((r[a] + length / 2) / length);
        }
        C index(p.backgroundN, p.backgroundK);
        for (const auto &s : p.shapes)
        {
            std::array<double, 3> u;
            for (int a = 0; a < 3; ++a)
                u[a] = 2 * (r[a] - s.center[a]) / s.size[a];
            bool in;
            if (s.kind == "box")
                in = std::abs(u[0]) <= 1 && std::abs(u[1]) <= 1 && std::abs(u[2]) <= 1;
            else if (s.kind == "cylinder-z")
                in = u[0] * u[0] + u[1] * u[1] <= 1 && std::abs(u[2]) <= 1;
            else
                in = u[0] * u[0] + u[1] * u[1] + u[2] * u[2] <= 1;
            if (in)
                index = C(s.n, s.k);
        }
        return index * index;
    }
    using Row = std::map<int, C>;
    void derivative(Row &row, int component, int n, int axis, bool plus, C multiplier) const
    {
        auto i = indices(n);
        C coefficient = (plus ? forward[axis][i[axis]] : backward[axis][i[axis]]) * multiplier;
        row[3 * n + component] += (plus ? -coefficient : coefficient);
        i[axis] += plus ? 1 : -1;
        C wrap = 1;
        if (i[axis] < 0 || i[axis] >= count[axis])
        {
            if (axis == 2)
                return;
            wrap = plus ? phase[axis] : C(1) / phase[axis];
            i[axis] = (i[axis] + count[axis]) % count[axis];
        }
        row[3 * index(i) + component] += (plus ? coefficient : -coefficient) * wrap;
    }
    Row curl(int component, int n, bool plus) const
    {
        Row r;
        int a = (component + 1) % 3, b = (component + 2) % 3;
        derivative(r, b, n, a, plus, 1);
        derivative(r, a, n, b, plus, -1);
        return r;
    }
    bool constrained(int c, int n) const
    {
        return c < 2 && indices(n)[2] == 0;
    }
    Row row(int c, int n, bool continuity = false) const
    {
        if (constrained(c, n))
            return {{3 * n + c, 1}};
        Row result;
        for (auto [h, v] : curl(c, n, false))
            for (auto [e, w] : curl(h % 3, h / 3, true))
                result[e] += v * w;
        result[3 * n + c] -= k0 * k0 * epsilon(c, n);
        if (continuity)
        {
            Row gradient;
            derivative(gradient, 0, n, c, true, 1);
            for (auto [node, g] : gradient)
            {
                int m = node / 3;
                if (indices(m)[2] == 0)
                    continue;
                Row divergence;
                for (int d = 0; d < 3; ++d)
                    derivative(divergence, d, m, d, false, 1);
                C scale = -g / nodeEpsilon(m);
                for (auto [e, d] : divergence)
                    result[e] += scale * d * epsilon(e % 3, e / 3);
            }
        }
        return result;
    }
};
} // namespace mvz::studio
