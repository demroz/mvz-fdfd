#include "view.hpp"
#include <QPainter>
#include <algorithm>
#include <cmath>
namespace mvz::studio
{
QVector<VectorGlyph> View::vectorGlyphs()
{
    if (vectorFamily < 0 || !vectors.valid())
        return {};
    bool volume = vectorVolume && threeDimensional;
    if (!vectorCacheValid || cachedVolume != volume || cachedDensity != vectorDensity ||
        cachedPlane != plane || cachedPosition != position || cachedQuantity != quantity)
    {
        vectorCache.clear();
        cachedVolume = volume;
        cachedDensity = vectorDensity;
        cachedPlane = plane;
        cachedPosition = position;
        cachedQuantity = quantity;
        vectorCacheValid = true;
        auto a = axes();
        double longest = 0;
        for (auto &axis : project.axes)
            longest = std::max(longest, axis.length);
        std::array<int, 3> count;
        for (int d = 0; d < 3; ++d)
            count[d] = std::max(2, int(std::round(vectorDensity * project.axes[d].length / longest)));
        if (!volume)
            count[a[2]] = 1;
        if (!volume && std::abs(position) > project.axes[a[2]].length / 2)
            return {};
        for (int k = 0; k < count[2]; ++k)
            for (int j = 0; j < count[1]; ++j)
                for (int i = 0; i < count[0]; ++i)
                {
                    std::array<int, 3> idx{i, j, k};
                    Point3 point;
                    for (int d = 0; d < 3; ++d)
                        point[d] = !volume && d == a[2]
                                       ? position
                                       : project.axes[d].length * ((idx[d] + .5) / count[d] - .5);
                    vectorCache.push_back({point, vectors.sample(point, quantity == "scattered")});
                }
    }
    QVector<VectorGlyph> glyphs;
    glyphs.reserve(vectorCache.size());
    for (auto &v : vectorCache)
        glyphs << makeGlyph(v.position, v.field, vectorFamily, vectorPhase);
    return glyphs;
}
double View::vectorSpacing() const
{
    double longest = 0;
    for (auto &a : project.axes)
        longest = std::max(longest, a.length);
    return longest / vectorDensity;
}
QColor View::vectorColor(double t)
{
    return QColor::fromHsvF(.64 * (1 - std::clamp(t, 0., 1.)), .78, 1.);
}
void View::drawArrow(QPainter &p, QPointF tail, QPointF tip, QColor color)
{
    QPointF delta = tip - tail;
    double length = std::hypot(delta.x(), delta.y());
    auto glow = color;
    glow.setAlpha(45);
    p.setPen(QPen(glow, 5, Qt::SolidLine, Qt::RoundCap));
    p.drawLine(tail, tip);
    p.setPen(QPen(color, 1.7, Qt::SolidLine, Qt::RoundCap));
    p.setBrush(color);
    if (length < 2)
    {
        p.drawEllipse((tail + tip) / 2, 1.5, 1.5);
        return;
    }
    p.drawLine(tail, tip);
    auto unit = delta / length;
    QPointF side(-unit.y(), unit.x());
    double head = std::min(6., length * .38);
    p.setPen(Qt::NoPen);
    p.drawPolygon(QPolygonF{tip, tip - unit * head + side * head * .5, tip - unit * head - side * head * .5});
}
QString View::vectorDescription(double peak) const
{
    QString label = vectorFamily == 0   ? "Re(E exp(-iφ))"
                    : vectorFamily == 1 ? "Re(Z₀H exp(-iφ))"
                                        : "½ Re(E × conj(Z₀H))";
    return QString("%1 · %2 · %3 · color %5 [0, %4]%6")
        .arg(label, quantity, vectorVolume && threeDimensional ? "volume" : "slice")
        .arg(peak, 0, 'g', 3)
        .arg(vectorFamily == 2 ? "|Z₀〈S〉|" : "phasor magnitude")
        .arg(equalArrows ? " · equal lengths" : "");
}
QString View::describeGlyph(const VectorGlyph &g, int family)
{
    return QString("(%1, %2, %3) µm · %4 = (%5, %6, %7) · magnitude %8")
        .arg(g.position[0], 0, 'g', 4)
        .arg(g.position[1], 0, 'g', 4)
        .arg(g.position[2], 0, 'g', 4)
        .arg(family == 0   ? "E"
             : family == 1 ? "Z₀H"
                           : "Z₀〈S〉")
        .arg(g.value[0], 0, 'g', 4)
        .arg(g.value[1], 0, 'g', 4)
        .arg(g.value[2], 0, 'g', 4)
        .arg(g.magnitude, 0, 'g', 4);
}
} // namespace mvz::studio
