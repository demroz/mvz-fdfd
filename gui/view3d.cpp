#include "view.hpp"
#include <QMouseEvent>
#include <QPainter>
#include <QWheelEvent>
#include <algorithm>
#include <cmath>
#include <numbers>

namespace mvz::studio
{
void View::resetCamera()
{
    yaw = -.65;
    pitch = .5;
    zoom = 1;
    pan = {};
    update();
}
void View::paint3D(QPainter &p)
{
    using V = std::array<double, 3>;
    struct Face
    {
        QPolygonF polygon;
        double depth;
        QColor fill, edge;
        int shape;
        bool arrow = false;
    };
    QVector<Face> faces;
    vectorHits.clear();
    double vectorPeak = 0;
    auto rotate = [&](V v)
    {
        double r = std::sin(yaw) * v[0] + std::cos(yaw) * v[1];
        return V{std::cos(yaw) * v[0] - std::sin(yaw) * v[1], std::cos(pitch) * v[2] - std::sin(pitch) * r,
                 std::cos(pitch) * r + std::sin(pitch) * v[2]};
    };
    V half;
    for (int a = 0; a < 3; ++a)
        half[a] = project.axes[a].length / 2;
    double mx = 0, my = 0;
    for (int i = 0; i < 8; ++i)
    {
        auto v = rotate({(i & 1 ? 1 : -1) * half[0], (i & 2 ? 1 : -1) * half[1], (i & 4 ? 1 : -1) * half[2]});
        mx = std::max(mx, std::abs(v[0]));
        my = std::max(my, std::abs(v[1]));
    }
    double scale = std::min((width() - 120) / (2 * mx), (height() - 150) / (2 * my)) * zoom;
    QPointF origin(width() / 2.0, height() / 2.0 - 5);
    origin += pan;
    auto projectPoint = [&](V v)
    {
        auto r = rotate(v);
        return QPointF(origin.x() + r[0] * scale, origin.y() - r[1] * scale);
    };
    auto add = [&](const QVector<V> &vertices, QColor fill, QColor edge, int shape = -1)
    {
        Face f{{}, 0, fill, edge, shape};
        for (auto v : vertices)
        {
            f.polygon << projectPoint(v);
            f.depth += rotate(v)[2];
        }
        f.depth /= vertices.size();
        faces << f;
    };
    auto rectangle = [&](int a, double pos, double u0, double u1, double v0, double v1)
    {
        int b = (a + 1) % 3, c = (a + 2) % 3;
        QVector<V> vs;
        for (auto uv : {QPointF(u0, v0), QPointF(u1, v0), QPointF(u1, v1), QPointF(u0, v1)})
        {
            V v{};
            v[a] = pos;
            v[b] = uv.x();
            v[c] = uv.y();
            vs << v;
        }
        return vs;
    };
    for (int i = 0; i < project.shapes.size(); ++i)
    {
        auto &s = project.shapes[i];
        QColor color = QColor::fromHsv((i * 67 + 155) % 360, 120, 210);
        color.setAlphaF(opacity);
        QColor edge = i == selected ? QColor(255, 255, 255, 210) : QColor(150, 210, 220, 65);
        auto vertex = [&](double u, double v, double w)
        {
            return V{s.center[0] + s.size[0] * u / 2, s.center[1] + s.size[1] * v / 2,
                     s.center[2] + s.size[2] * w / 2};
        };
        if (s.kind == "box")
        {
            for (int a = 0; a < 3; ++a)
                for (int sign : {-1, 1})
                {
                    int b = (a + 1) % 3, c = (a + 2) % 3;
                    add(rectangle(a, s.center[a] + sign * s.size[a] / 2, s.center[b] - s.size[b] / 2,
                                  s.center[b] + s.size[b] / 2, s.center[c] - s.size[c] / 2,
                                  s.center[c] + s.size[c] / 2),
                        color, edge, i);
                }
        }
        else
        {
            constexpr int n = 24, m = 12;
            for (int j = 0; j < (s.kind == "ellipsoid" ? m : 1); ++j)
                for (int k = 0; k < n; ++k)
                {
                    double t = 2 * std::numbers::pi * k / n, t1 = 2 * std::numbers::pi * (k + 1) / n;
                    if (s.kind == "ellipsoid")
                    {
                        auto pt = [&](double t, int j)
                        {
                            double f = -std::numbers::pi / 2 + std::numbers::pi * j / m;
                            return vertex(std::cos(t) * std::cos(f), std::sin(t) * std::cos(f), std::sin(f));
                        };
                        add({pt(t, j), pt(t1, j), pt(t1, j + 1), pt(t, j + 1)}, color, edge, i);
                    }
                    else
                    {
                        auto pt = [&](double t, double z) { return vertex(std::cos(t), std::sin(t), z); };
                        add({pt(t, -1), pt(t1, -1), pt(t1, 1), pt(t, 1)}, color, edge, i);
                        for (int sign : {-1, 1})
                            add({vertex(0, 0, sign), pt(t, sign), pt(t1, sign)}, color, edge, i);
                    }
                }
        }
    }
    auto a = axes();
    QString footer = "Physical domain · primitive surfaces (overlaps are not Boolean-clipped)";
    if (!field.isEmpty() && vectorFamily < 0)
    {
        auto cs = field["coordinates_um"].toArray();
        std::array<QJsonArray, 3> coords{cs[0].toArray(), cs[1].toArray(), cs[2].toArray()};
        int fixed = 0;
        for (int i = 1; i < coords[a[2]].size(); ++i)
            if (std::abs(coords[a[2]][i].toDouble() - position) <
                std::abs(coords[a[2]][fixed].toDouble() - position))
                fixed = i;
        int nu = coords[a[0]].size(), nv = coords[a[1]].size();
        int stride = std::max(1, (std::max(nu, nv) + 127) / 128);
        double low = 1e300, high = -1e300;
        QVector<double> values;
        for (int j = 0; j < nv; j += stride)
            for (int i = 0; i < nu; i += stride)
            {
                std::array<int, 3> idx;
                idx[a[0]] = i;
                idx[a[1]] = j;
                idx[a[2]] = fixed;
                double val = sample(idx[0], idx[1], idx[2]);
                values << val;
                low = std::min(low, val);
                high = std::max(high, val);
            }
        if (representation == "Phase")
        {
            low = -std::numbers::pi;
            high = std::numbers::pi;
        }
        auto boundary = [&](int axis, int index)
        {
            auto &c = coords[axis];
            if (index == 0)
                return -half[axis];
            if (index >= c.size())
                return half[axis];
            return std::clamp((c[index - 1].toDouble() + c[index].toDouble()) / 2, -half[axis], half[axis]);
        };
        int index = 0;
        for (int j = 0; j < nv; j += stride)
            for (int i = 0; i < nu; i += stride)
            {
                double value = values[index++];
                double t = high > low ? (value - low) / (high - low) : .5;
                QColor color = QColor::fromHsvF((1 - t) * .68, .8, .9);
                QVector<V> vs;
                for (auto uv : {QPointF(boundary(a[0], i), boundary(a[1], j)),
                                QPointF(boundary(a[0], i + stride), boundary(a[1], j)),
                                QPointF(boundary(a[0], i + stride), boundary(a[1], j + stride)),
                                QPointF(boundary(a[0], i), boundary(a[1], j + stride))})
                {
                    V v{};
                    v[a[0]] = uv.x();
                    v[a[1]] = uv.y();
                    v[a[2]] = coords[a[2]][fixed].toDouble();
                    vs << v;
                }
                add(vs, color, Qt::transparent);
            }
        footer = QString("%1 · %2 · %3 [%4, %5] %6%7")
                     .arg(field["component"].toString(), quantity, representation)
                     .arg(low, 0, 'g', 4)
                     .arg(high, 0, 'g', 4)
                     .arg(field["units"].toString(), stride > 1 ? " · display subsampled" : "");
    }
    else if (std::abs(position) <= half[a[2]] && !(vectorFamily >= 0 && vectorVolume))
    {
        int b = (a[2] + 1) % 3, c = (a[2] + 2) % 3;
        add(rectangle(a[2], position, -half[b], half[b], -half[c], half[c]), QColor(100, 180, 255, 20),
            QColor(110, 190, 255, 140));
    }
    if (vectorFamily >= 0)
    {
        auto glyphs = vectorGlyphs();
        for (auto &g : glyphs)
            vectorPeak = std::max(vectorPeak, g.magnitude);
        for (auto &g : glyphs)
        {
            double norm = std::hypot(g.value[0], g.value[1], g.value[2]);
            if (norm <= std::max(1e-14, vectorPeak * 1e-6))
                continue;
            double factor = vectorSpacing() * 1.2 / (equalArrows ? norm : std::max(vectorPeak, 1e-30));
            V tail = g.position, tip = g.position;
            for (int d = 0; d < 3; ++d)
            {
                tail[d] -= g.value[d] * factor * .5;
                tip[d] += g.value[d] * factor * .5;
            }
            QColor color = vectorColor(g.magnitude / std::max(vectorPeak, 1e-30));
            Face arrow{
                {projectPoint(tail), projectPoint(tip)}, rotate(g.position)[2], color, color, -1, true};
            faces << arrow;
            vectorHits.push_back({projectPoint(g.position), g});
        }
        footer = glyphs.isEmpty() ? "No vector data in this view" : vectorDescription(vectorPeak);
    }
    if (grid)
        for (int axis = 0; axis < 3; ++axis)
        {
            int b = (axis + 1) % 3, c = (axis + 2) % 3;
            for (double snap : project.axes[axis].snaps)
                if (std::abs(snap) <= half[axis])
                    add(rectangle(axis, snap, -half[b], half[b], -half[c], half[c]), Qt::transparent,
                        QColor(255, 203, 107, 150));
            auto &nodes = mesh.nodes[axis];
            int stride = std::max(1, int((nodes.size() + 79) / 80));
            for (int i = 0; i < nodes.size(); i += stride)
                if (std::abs(nodes[i]) <= half[axis])
                {
                    V v{};
                    v[axis] = nodes[i];
                    v[b] = -half[b];
                    v[c] = -half[c];
                    V w = v;
                    w[b] = half[b];
                    add({v, w}, Qt::transparent, QColor(145, 175, 203, 55));
                    w = v;
                    w[c] = half[c];
                    add({v, w}, Qt::transparent, QColor(145, 175, 203, 55));
                }
        }
    std::stable_sort(faces.begin(), faces.end(),
                     [](const Face &x, const Face &y) { return x.depth < y.depth; });
    hitFaces.clear();
    p.save();
    p.setClipRect(rect().adjusted(0, 48, 0, -65));
    for (auto &f : faces)
    {
        if (f.arrow)
        {
            drawArrow(p, f.polygon[0], f.polygon[1], f.fill);
            continue;
        }
        p.setPen(f.edge.alpha() ? QPen(f.edge, .7) : QPen(Qt::NoPen));
        p.setBrush(f.fill);
        p.drawPolygon(f.polygon);
        if (f.shape >= 0)
            hitFaces.push_back({f.polygon, f.shape});
    }
    p.setPen(QPen(QColor(170, 195, 218, 160), 1));
    for (int i = 0; i < 8; ++i)
        for (int axis = 0; axis < 3; ++axis)
            if (!(i & (1 << axis)))
            {
                V v{(i & 1 ? 1 : -1) * half[0], (i & 2 ? 1 : -1) * half[1], (i & 4 ? 1 : -1) * half[2]},
                    w = v;
                w[axis] = half[axis];
                p.drawLine(projectPoint(v), projectPoint(w));
            }
    p.restore();
    if (!field.isEmpty() || vectorFamily >= 0)
    {
        const QRect legend(width() - 45, height() / 2 - 65, 12, 130);
        for (int row = 0; row < legend.height(); ++row)
            p.fillRect(legend.x(), legend.y() + row, legend.width(), 1,
                       vectorFamily >= 0
                           ? vectorColor(1. - double(row) / (legend.height() - 1))
                           : QColor::fromHsvF(double(row) / (legend.height() - 1) * .68, .8, .9));
        p.setPen(QColor("#d4e6f5"));
        p.drawText(legend.x() - 5, legend.y() - 8, "max");
        p.drawText(legend.x() - 5, legend.bottom() + 18, "min");
    }
    p.setPen(QColor("#d4e6f5"));
    p.drawText(20, 25,
               vectorFamily >= 0 && vectorVolume ? QString("3D · vector volume")
                                                 : QString("3D · %1 slice at %2 µm")
                                                       .arg(QStringList{"XY", "XZ", "YZ"}[plane])
                                                       .arg(position, 0, 'g', 5));
    p.drawText(20, height() - 40, "Drag: orbit · right-drag: pan · wheel: zoom · click: select object");
    p.drawText(20, height() - 18, footer);
    for (int axis = 0; axis < 3; ++axis)
    {
        V v{};
        v[axis] = 1;
        auto r = rotate(v);
        QPointF o(width() - 60, 80), end = o + QPointF(r[0] * 30, -r[1] * 30);
        p.setPen(QPen(QColor(QStringList{"#ff8585", "#87dca0", "#8dbdff"}[axis]), 2));
        p.drawLine(o, end);
        p.drawText(end, QStringList{"X", "Y", "Z"}[axis]);
    }
}
void View::mouseReleaseEvent(QMouseEvent *e)
{
    if (!threeDimensional)
        return;
    if (e->button() == Qt::LeftButton && !dragged)
        for (auto i = hitFaces.crbegin(); i != hitFaces.crend(); ++i)
            if (i->first.containsPoint(e->position(), Qt::OddEvenFill))
            {
                emit shapeSelected(i->second);
                break;
            }
}
void View::wheelEvent(QWheelEvent *e)
{
    if (!threeDimensional)
        return;
    zoom = std::clamp(zoom * std::exp(e->angleDelta().y() * .001), .15, 12.0);
    update();
    e->accept();
}
} // namespace mvz::studio
