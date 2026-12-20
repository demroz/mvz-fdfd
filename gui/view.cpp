#include "view.hpp"
#include <QMouseEvent>
#include <QPainter>
#include <algorithm>
#include <cmath>
#include <numbers>
namespace mvz::studio
{
View::View(QWidget *parent) : QWidget(parent)
{
    setMinimumSize(500, 430);
    setMouseTracking(true);
    setObjectName("geometryCanvas");
}
std::array<int, 3> View::axes() const
{
    return plane == 0   ? std::array<int, 3>{0, 1, 2}
           : plane == 1 ? std::array<int, 3>{0, 2, 1}
                        : std::array<int, 3>{1, 2, 0};
}
QRectF View::area() const
{
    auto a = axes();
    double u = project.axes[a[0]].length, v = project.axes[a[1]].length;
    auto r = QRectF(rect()).adjusted(65, 50, -30, -65);
    double scale = std::min(r.width() / u, r.height() / v);
    return {r.center().x() - u * scale / 2, r.center().y() - v * scale / 2, u * scale, v * scale};
}
QPointF View::screen(QPointF p) const
{
    auto a = axes();
    auto r = area();
    return {r.center().x() + p.x() / project.axes[a[0]].length * r.width(),
            r.center().y() - p.y() / project.axes[a[1]].length * r.height()};
}
QPointF View::world(QPointF p) const
{
    auto a = axes();
    auto r = area();
    return {(p.x() - r.center().x()) / r.width() * project.axes[a[0]].length,
            (r.center().y() - p.y()) / r.height() * project.axes[a[1]].length};
}
double View::sample(int i, int j, int k) const
{
    auto size = field["shape"].toArray();
    int n = i + size[0].toInt() * (j + size[1].toInt() * k);
    auto pair = field[quantity].toArray()[n].toArray();
    std::complex<double> z(pair[0].toDouble(), pair[1].toDouble());
    if (representation == "Real")
        return z.real();
    if (representation == "Imaginary")
        return z.imag();
    if (representation == "Phase")
        return std::arg(z);
    return std::abs(z);
}
void View::paintEvent(QPaintEvent *)
{
    QPainter p(this);
    p.fillRect(rect(), QColor("#111c2b"));
    p.setRenderHint(QPainter::Antialiasing);
    if (threeDimensional)
    {
        paint3D(p);
        return;
    }
    auto a = axes();
    auto box = area();
    QStringList names{"X", "Y", "Z"};
    p.setPen(QColor("#d4e6f5"));
    p.drawText(20, 25,
               QString("%1%2 section · %3 = %4 µm")
                   .arg(names[a[0]], names[a[1]], names[a[2]])
                   .arg(position, 0, 'g', 5));
    p.fillRect(box, QColor("#203248"));
    if (!field.isEmpty() && vectorFamily < 0)
    {
        auto cs = field["coordinates_um"].toArray();
        std::array<QJsonArray, 3> coords{cs[0].toArray(), cs[1].toArray(), cs[2].toArray()};
        int slice = 0;
        double distance = 1e300;
        for (int i = 0; i < coords[a[2]].size(); ++i)
            if (std::abs(coords[a[2]][i].toDouble() - position) < distance)
            {
                distance = std::abs(coords[a[2]][i].toDouble() - position);
                slice = i;
            }
        int nu = coords[a[0]].size(), nv = coords[a[1]].size();
        double low = 1e300, high = -1e300;
        QVector<double> values;
        values.reserve(nu * nv);
        for (int j = 0; j < nv; ++j)
            for (int i = 0; i < nu; ++i)
            {
                std::array<int, 3> idx;
                idx[a[0]] = i;
                idx[a[1]] = j;
                idx[a[2]] = slice;
                auto v = sample(idx[0], idx[1], idx[2]);
                values << v;
                low = std::min(low, v);
                high = std::max(high, v);
            }
        if (representation == "Phase")
        {
            low = -std::numbers::pi;
            high = std::numbers::pi;
        }
        p.save();
        p.setClipRect(box);
        p.setPen(Qt::NoPen);
        auto edge = [&](const QJsonArray &x, int i, bool upper)
        {
            if (x.size() == 1)
                return x[0].toDouble() + (upper ? .5 : -.5);
            if (upper)
                return i + 1 < x.size() ? (x[i].toDouble() + x[i + 1].toDouble()) / 2
                                        : x[i].toDouble() + (x[i].toDouble() - x[i - 1].toDouble()) / 2;
            return i ? (x[i].toDouble() + x[i - 1].toDouble()) / 2
                     : x[0].toDouble() - (x[1].toDouble() - x[0].toDouble()) / 2;
        };
        for (int j = 0; j < nv; ++j)
            for (int i = 0; i < nu; ++i)
            {
                double t = high > low ? (values[i + nu * j] - low) / (high - low) : .5;
                QColor color = QColor::fromHsvF((1 - t) * .68, .8, .9);
                p.setBrush(color);
                p.drawRect(QRectF(screen({edge(coords[a[0]], i, false), edge(coords[a[1]], j, true)}),
                                  screen({edge(coords[a[0]], i, true), edge(coords[a[1]], j, false)}))
                               .normalized());
            }
        p.restore();
        p.setPen(QColor("#d4e6f5"));
        p.drawText(20, height() - 16,
                   QString("%1 · %2 · %3  |  slice range [%4, %5]  |  %6")
                       .arg(field["component"].toString(), quantity, representation)
                       .arg(low, 0, 'g', 4)
                       .arg(high, 0, 'g', 4)
                       .arg(field["units"].toString()));
    }
    p.save();
    p.setClipRect(box);
    for (int i = 0; i < project.shapes.size(); ++i)
    {
        auto &s = project.shapes[i];
        double f = 2 * (position - s.center[a[2]]) / s.size[a[2]];
        if (std::abs(f) > 1)
            continue;
        double su = s.size[a[0]], sv = s.size[a[1]];
        bool ellipse = s.kind == "ellipsoid" || (s.kind == "cylinder-z" && plane == 0);
        if (s.kind == "ellipsoid")
        {
            double factor = std::sqrt(std::max(0.0, 1 - f * f));
            su *= factor;
            sv *= factor;
        }
        if (s.kind == "cylinder-z" && plane != 0)
            su *= std::sqrt(std::max(0.0, 1 - f * f));
        QRectF r(screen({s.center[a[0]] - su / 2, s.center[a[1]] + sv / 2}),
                 screen({s.center[a[0]] + su / 2, s.center[a[1]] - sv / 2}));
        QColor c = QColor::fromHsv((i * 67 + 155) % 360, 120, 210);
        c.setAlpha(vectorFamily >= 0 ? 45 : field.isEmpty() ? 150 : 15);
        p.setBrush(c);
        p.setPen(QPen(i == selected ? QColor("#ffffff") : QColor("#99c8cf"), i == selected ? 2 : 1));
        if (ellipse)
            p.drawEllipse(r);
        else
            p.drawRect(r);
        if (field.isEmpty())
            p.drawText(r, Qt::AlignCenter, s.name);
    }
    if (grid)
    {
        p.setPen(QPen(QColor(145, 175, 203, 80), .5));
        for (int axis : a)
        {
            if (axis == a[2])
                continue;
            auto &nodes = mesh.nodes[axis];
            int stride = std::max(1, int(nodes.size() / 300));
            for (int i = 0; i < nodes.size(); i += stride)
            {
                double x = nodes[i];
                if (axis == a[0])
                    p.drawLine(screen({x, -project.axes[a[1]].length / 2}),
                               screen({x, project.axes[a[1]].length / 2}));
                else
                    p.drawLine(screen({-project.axes[a[0]].length / 2, x}),
                               screen({project.axes[a[0]].length / 2, x}));
            }
            p.setPen(QPen(QColor("#ffcb6b"), 1.4));
            for (double x : project.axes[axis].snaps)
            {
                if (axis == a[0])
                    p.drawLine(screen({x, -project.axes[a[1]].length / 2}),
                               screen({x, project.axes[a[1]].length / 2}));
                else
                    p.drawLine(screen({-project.axes[a[0]].length / 2, x}),
                               screen({project.axes[a[0]].length / 2, x}));
            }
            p.setPen(QPen(QColor(145, 175, 203, 80), .5));
        }
    }
    if (vectorFamily >= 0)
    {
        auto glyphs = vectorGlyphs();
        double peak = 0;
        for (auto &g : glyphs)
            peak = std::max(peak, g.magnitude);
        for (auto &g : glyphs)
        {
            double norm = std::hypot(g.value[0], g.value[1], g.value[2]);
            if (norm <= std::max(1e-14, peak * 1e-6))
                continue;
            double factor = vectorSpacing() * 1.2 / (equalArrows ? norm : std::max(peak, 1e-30));
            QPointF center(g.position[a[0]], g.position[a[1]]),
                delta(g.value[a[0]] * factor / 2, g.value[a[1]] * factor / 2);
            drawArrow(p, screen(center - delta), screen(center + delta),
                      vectorColor(g.magnitude / std::max(peak, 1e-30)));
        }
        p.save();
        p.setClipping(false);
        p.setPen(QColor("#d4e6f5"));
        p.drawText(20, height() - 16, vectorDescription(peak));
        p.restore();
    }
    p.restore();
    p.setPen(QColor("#8fa9c1"));
    p.setBrush(Qt::NoBrush);
    p.drawRect(box);
    p.drawText(QRectF(box.left(), box.bottom() + 10, box.width(), 20), Qt::AlignCenter,
               names[a[0]] + " (µm)");
    p.drawText(12, int(box.center().y()), names[a[1]] + " µm");
}
void View::mouseMoveEvent(QMouseEvent *e)
{
    if (threeDimensional)
    {
        QPointF delta = e->position() - lastMouse;
        if ((e->position() - pressMouse).manhattanLength() > 3)
            dragged = true;
        if (e->buttons() & Qt::LeftButton)
        {
            yaw += delta.x() * .01;
            pitch = std::clamp(pitch + delta.y() * .01, -1.5, 1.5);
            update();
        }
        else if (e->buttons() & (Qt::RightButton | Qt::MiddleButton))
        {
            pan += delta;
            update();
        }
        lastMouse = e->position();
        if (e->buttons() == Qt::NoButton && vectorFamily >= 0)
        {
            double best = 16;
            const VectorGlyph *picked = nullptr;
            for (auto &hit : vectorHits)
            {
                auto delta = hit.first - e->position();
                double distance = std::hypot(delta.x(), delta.y());
                if (distance < best)
                {
                    best = distance;
                    picked = &hit.second;
                }
            }
            emit inspected(picked ? describeGlyph(*picked, vectorFamily)
                                  : QString("Hover over an arrow to inspect the interpolated vector"));
        }
        return;
    }
    auto w = world(e->position());
    auto a = axes();
    if (vectorFamily >= 0 && vectors.valid() && area().contains(e->position()))
    {
        Point3 point;
        point[a[0]] = w.x();
        point[a[1]] = w.y();
        point[a[2]] = position;
        emit inspected(describeGlyph(
            makeGlyph(point, vectors.sample(point, quantity == "scattered"), vectorFamily, vectorPhase),
            vectorFamily));
        return;
    }
    QStringList names{"X", "Y", "Z"};
    QString text = QString("%1 %2 µm · %3 %4 µm")
                       .arg(names[a[0]])
                       .arg(w.x(), 0, 'g', 7)
                       .arg(names[a[1]])
                       .arg(w.y(), 0, 'g', 7);
    if (!field.isEmpty())
    {
        auto cs = field["coordinates_um"].toArray();
        std::array<int, 3> indices;
        for (int dim = 0; dim < 3; ++dim)
        {
            double value = dim == a[0] ? w.x() : dim == a[1] ? w.y() : position;
            auto ar = cs[dim].toArray();
            int best = 0;
            for (int i = 1; i < ar.size(); ++i)
                if (std::abs(ar[i].toDouble() - value) < std::abs(ar[best].toDouble() - value))
                    best = i;
            indices[dim] = best;
        }
        text += QString(" · nearest sample: %1").arg(sample(indices[0], indices[1], indices[2]), 0, 'g', 8);
    }
    emit inspected(text);
}
void View::mousePressEvent(QMouseEvent *e)
{
    if (threeDimensional)
    {
        lastMouse = pressMouse = e->position();
        dragged = false;
        return;
    }
    auto w = world(e->position());
    auto a = axes();
    for (int i = project.shapes.size() - 1; i >= 0; --i)
    {
        auto &s = project.shapes[i];
        if (std::abs(position - s.center[a[2]]) <= s.size[a[2]] / 2 &&
            std::abs(w.x() - s.center[a[0]]) <= s.size[a[0]] / 2 &&
            std::abs(w.y() - s.center[a[1]]) <= s.size[a[1]] / 2)
        {
            emit shapeSelected(i);
            return;
        }
    }
}
} // namespace mvz::studio
