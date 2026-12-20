#include "canvas.hpp"
#include <QMouseEvent>
#include <QPainter>
#include <QWheelEvent>
#include <algorithm>
#include <cmath>
#include <numbers>

namespace legacy
{
QColor shapeColor(int index)
{
    const QColor palette[]{"#67cfb8", "#f0b76b", "#9399ed", "#6cb8f0", "#e698bd"};
    return palette[index % 5];
}
Canvas::Canvas(QWidget *parent) : QWidget(parent)
{
    setMinimumSize(400, 360);
    setMouseTracking(true);
    setObjectName("fieldCanvas");
}
void Canvas::setProject(const Project &project)
{
    project_ = project;
    update();
}
void Canvas::setSelection(int index)
{
    selected_ = index;
    update();
}
void Canvas::resetView()
{
    zoom_ = 1;
    pan_ = {};
    update();
}
void Canvas::setField(const std::vector<Complex> &values, int component, int representation, bool normalized)
{
    values_ = values;
    component_ = component;
    representation_ = representation;
    normalized_ = normalized;
    rebuildImage();
    update();
}
void Canvas::clearField()
{
    values_.clear();
    image_ = {};
    update();
}
QRectF Canvas::plotRect() const
{
    return QRectF(rect()).adjusted(62, 65, -35, -100);
}
double Canvas::scale() const
{
    return std::min(plotRect().width() / project_.width, plotRect().height() / project_.height) * zoom_ *
           0.88;
}
QPointF Canvas::toScreen(QPointF p) const
{
    return plotRect().center() + pan_ + QPointF(p.x(), -p.y()) * scale();
}
QPointF Canvas::fromScreen(QPointF p) const
{
    const auto q = (p - plotRect().center() - pan_) / scale();
    return {q.x(), -q.y()};
}
QRectF Canvas::shapeRect(const Shape &s) const
{
    return QRectF(toScreen({s.x - s.width / 2, s.y + s.height / 2}),
                  toScreen({s.x + s.width / 2, s.y - s.height / 2}))
        .normalized();
}
Complex Canvas::sample(QPointF p) const
{
    if (values_.empty())
        return {};
    constexpr double ox[]{0.5, 0, 0, 0, 0.5, 0.5}, oy[]{0, 0.5, 0, 0.5, 0, 0.5};
    const auto ix = int(std::floor((p.x() / project_.width + 0.5) * project_.nx - ox[component_] + 0.5));
    const auto iy = int(std::floor((p.y() / project_.height + 0.5) * project_.ny - oy[component_] + 0.5));
    const int x = (ix % project_.nx + project_.nx) % project_.nx;
    const int y = (iy % project_.ny + project_.ny) % project_.ny;
    const auto k0 = 2 * std::numbers::pi / project_.wavelength;
    const auto phase = k0 * (project_.kx * project_.width * ((ix - x) / project_.nx) +
                             project_.ky * project_.height * ((iy - y) / project_.ny));
    return values_[x + project_.nx * y] * std::exp(Complex{0, phase});
}
double Canvas::scalar(Complex z) const
{
    if (representation_ == 3)
        return std::arg(z);
    if (representation_ == 1)
        return z.real() / divisor_;
    if (representation_ == 2)
        return z.imag() / divisor_;
    return std::abs(z) / divisor_;
}
QColor Canvas::color(double value) const
{
    const double t = std::clamp((value - low_) / (high_ - low_), 0.0, 1.0);
    if (representation_ == 3)
        return QColor::fromHsvF(t == 1 ? 0 : t, 0.7, 0.93);
    const QColor sequential[]{"#171e48", "#285889", "#1d9697", "#84cd9d", "#f4e6a0"};
    const QColor diverging[]{"#3973b9", "#93bddb", "#edf1ed", "#e6a387", "#b94351"};
    const auto *stops = representation_ == 0 ? sequential : diverging;
    const double scaled = t * 4;
    const int i = std::min(3, int(scaled));
    const double u = scaled - i;
    return QColor::fromRgbF(stops[i].redF() * (1 - u) + stops[i + 1].redF() * u,
                            stops[i].greenF() * (1 - u) + stops[i + 1].greenF() * u,
                            stops[i].blueF() * (1 - u) + stops[i + 1].blueF() * u);
}
void Canvas::rebuildImage()
{
    if (values_.size() != std::size_t(project_.nx * project_.ny))
    {
        image_ = {};
        return;
    }
    double peak = 0;
    for (auto z : values_)
        peak = std::max(peak, std::abs(z));
    divisor_ = normalized_ && peak > 0 ? peak : 1;
    const double bound = peak > 0 ? peak / divisor_ : 1;
    low_ = representation_ == 0 ? 0 : -bound;
    high_ = bound;
    if (representation_ == 3)
    {
        low_ = -std::numbers::pi;
        high_ = std::numbers::pi;
    }
    image_ = QImage(2 * project_.nx, 2 * project_.ny, QImage::Format_RGB32);
    for (int j = 0; j < image_.height(); ++j)
        for (int i = 0; i < image_.width(); ++i)
        {
            const QPointF p{((i + 0.5) / image_.width() - 0.5) * project_.width,
                            (0.5 - (j + 0.5) / image_.height()) * project_.height};
            image_.setPixelColor(i, j, color(scalar(sample(p))));
        }
}
void Canvas::paintEvent(QPaintEvent *)
{
    QPainter p(this);
    p.fillRect(rect(), QColor("#111e2e"));
    p.setRenderHint(QPainter::Antialiasing);
    p.setPen(QColor("#b6c9dc"));
    p.drawText(QRect(22, 18, width() - 44, 25), Qt::AlignLeft,
               image_.isNull() ? "GEOMETRY  /  XY UNIT CELL" : "MODE PROFILE  /  XY CROSS-SECTION");
    const auto box = QRectF(toScreen({-project_.width / 2, project_.height / 2}),
                            toScreen({project_.width / 2, -project_.height / 2}));
    p.save();
    p.setClipRect(plotRect());
    p.fillRect(box, QColor("#1d3043"));
    if (!image_.isNull())
        p.drawImage(box, image_);
    else
    {
        p.setPen(QPen(QColor("#2b4155"), 1));
        for (int i = 0; i <= 10; ++i)
        {
            const auto x = project_.width * (i / 10.0 - 0.5), y = project_.height * (i / 10.0 - 0.5);
            p.drawLine(toScreen({x, -project_.height / 2}), toScreen({x, project_.height / 2}));
            p.drawLine(toScreen({-project_.width / 2, y}), toScreen({project_.width / 2, y}));
        }
    }
    p.save();
    p.setClipRect(box.intersected(plotRect()));
    for (int i = 0; i < project_.shapes.size(); ++i)
    {
        const auto &s = project_.shapes[i];
        const auto area = shapeRect(s);
        // Opaque fill preserves the solver's last-object-wins overlap rule.
        const auto fill = shapeColor(i).darker(180);
        p.setBrush(image_.isNull() ? QBrush(fill) : Qt::NoBrush);
        p.setPen(QPen(image_.isNull() ? (i == selected_ ? QColor("#ffe1a0") : shapeColor(i))
                                      : QColor(255, 255, 255, 150),
                      i == selected_ && image_.isNull() ? 2.5 : 1.2));
        if (s.kind == ShapeKind::Rectangle)
            p.drawRect(area);
        else
            p.drawEllipse(area);
        if (image_.isNull() && area.width() > 70 && area.height() > 40)
        {
            p.setPen(QColor("#eff7ff"));
            p.drawText(area.adjusted(4, 4, -4, -4), Qt::AlignCenter,
                       s.name + "\nn = " + QString::number(s.index, 'g', 4));
        }
    }
    p.restore();
    p.setBrush(Qt::NoBrush);
    p.setPen(QPen(QColor("#91aec6"), 1.2, Qt::DashLine));
    p.drawRect(box);
    p.restore();
    p.setPen(QColor("#9bb3c9"));
    for (int i = 0; i <= 4; ++i)
    {
        const double x = project_.width * (i / 4.0 - 0.5), y = project_.height * (i / 4.0 - 0.5);
        const auto sx = toScreen({x, -project_.height / 2}), sy = toScreen({-project_.width / 2, y});
        if (plotRect().contains(sx))
            p.drawText(QRectF(sx.x() - 32, sx.y() + 7, 64, 20), Qt::AlignCenter, QString::number(x, 'g', 3));
        if (plotRect().contains(sy))
            p.drawText(QRectF(sy.x() - 54, sy.y() - 10, 45, 20), Qt::AlignRight | Qt::AlignVCenter,
                       QString::number(y, 'g', 3));
    }
    p.drawText(QRectF(0, height() - 74, width(), 20), Qt::AlignCenter,
               "x (µm)     ·     y ↑     ·     periodic boundaries");
    if (!image_.isNull())
    {
        QRectF bar(width() / 2.0 - 100, height() - 42, 200, 10);
        for (int i = 0; i < 200; ++i)
            p.fillRect(QRectF(bar.x() + i, bar.y(), 1, bar.height()), color(low_ + (high_ - low_) * i / 199));
        p.setPen(QColor("#c9d9e6"));
        p.drawText(QRectF(bar.x() - 75, bar.y() - 5, 68, 22), Qt::AlignRight, QString::number(low_, 'g', 3));
        p.drawText(QRectF(bar.right() + 8, bar.y() - 5, 70, 22), Qt::AlignLeft,
                   QString::number(high_, 'g', 3));
        p.drawText(QRectF(0, height() - 22, width(), 18), Qt::AlignCenter,
                   representation_ == 3 ? "Phase (rad)"
                   : normalized_        ? "Component magnitude normalized to peak = 1"
                                        : "Eigenvector amplitude (arbitrary scale)");
    }
    else
    {
        p.setPen(QColor("#94aabd"));
        p.drawText(QRect(15, height() - 44, width() - 30, 28), Qt::AlignCenter,
                   "Click to select · Drag a shape to move · Shift-drag to pan · Scroll to zoom");
    }
}
void Canvas::mousePressEvent(QMouseEvent *event)
{
    press_ = event->position();
    startPan_ = pan_;
    if (event->button() == Qt::RightButton || event->modifiers().testFlag(Qt::ShiftModifier) ||
        !values_.empty())
    {
        panning_ = true;
        return;
    }
    if (event->button() != Qt::LeftButton || !editable_)
        return;
    const auto point = fromScreen(press_);
    int hit = -1;
    if (std::abs(point.x()) <= project_.width / 2 && std::abs(point.y()) <= project_.height / 2)
        for (int i = project_.shapes.size() - 1; i >= 0; --i)
        {
            const auto &s = project_.shapes[i];
            const auto x = 2 * (point.x() - s.x) / s.width, y = 2 * (point.y() - s.y) / s.height;
            if (s.kind == ShapeKind::Rectangle ? std::abs(x) <= 1 && std::abs(y) <= 1 : x * x + y * y <= 1)
            {
                hit = i;
                break;
            }
        }
    emit selected(hit);
    if (hit >= 0)
    {
        selected_ = hit;
        startCenter_ = {project_.shapes[hit].x, project_.shapes[hit].y};
        dragging_ = true;
    }
    else
        panning_ = true;
}
void Canvas::mouseMoveEvent(QMouseEvent *event)
{
    if (panning_)
    {
        pan_ = startPan_ + event->position() - press_;
        update();
    }
    if (dragging_)
    {
        const auto delta = (event->position() - press_) / scale();
        auto &s = project_.shapes[selected_];
        s.x = std::clamp(startCenter_.x() + delta.x(), -1000.0, 1000.0);
        s.y = std::clamp(startCenter_.y() - delta.y(), -1000.0, 1000.0);
        update();
    }
    const auto point = fromScreen(event->position());
    if (std::abs(point.x()) <= project_.width / 2 && std::abs(point.y()) <= project_.height / 2)
    {
        auto text = QString("x %1 µm   ·   y %2 µm").arg(point.x(), 0, 'f', 4).arg(point.y(), 0, 'f', 4);
        if (!values_.empty())
            text += "   ·   nearest sample: " + complexText(sample(point), 5);
        emit inspected(text);
    }
}
void Canvas::mouseReleaseEvent(QMouseEvent *)
{
    if (dragging_)
    {
        dragging_ = false;
        const auto &s = project_.shapes[selected_];
        emit moved(selected_, {s.x, s.y});
    }
    panning_ = false;
}
void Canvas::wheelEvent(QWheelEvent *event)
{
    const auto old = zoom_;
    zoom_ = std::clamp(zoom_ * std::exp(event->angleDelta().y() / 600.0), 0.2, 12.0);
    const auto anchor = event->position() - plotRect().center();
    pan_ = anchor - (anchor - pan_) * (zoom_ / old);
    update();
    event->accept();
}
} // namespace legacy
