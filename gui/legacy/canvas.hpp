#pragma once
#include "model.hpp"
#include <QImage>
#include <QWidget>

namespace legacy
{
class Canvas : public QWidget
{
    Q_OBJECT
  public:
    explicit Canvas(QWidget *parent = nullptr);
    void setProject(const Project &project);
    void setSelection(int index);
    void setEditable(bool value)
    {
        editable_ = value;
    }
    void setField(const std::vector<Complex> &values, int component, int representation, bool normalized);
    void clearField();
    void resetView();
    QPointF toScreen(QPointF world) const;
    QPointF fromScreen(QPointF screen) const;
    const QImage &fieldImage() const
    {
        return image_;
    }
  signals:
    void selected(int index);
    void moved(int index, QPointF position);
    void inspected(const QString &text);

  protected:
    void paintEvent(QPaintEvent *) override;
    void mousePressEvent(QMouseEvent *) override;
    void mouseMoveEvent(QMouseEvent *) override;
    void mouseReleaseEvent(QMouseEvent *) override;
    void wheelEvent(QWheelEvent *) override;

  private:
    Project project_;
    int selected_ = 0, component_ = 0, representation_ = 0;
    bool editable_ = true, normalized_ = true;
    bool panning_ = false, dragging_ = false;
    double zoom_ = 1, low_ = 0, high_ = 1, divisor_ = 1;
    QPointF pan_, press_, startCenter_, startPan_;
    std::vector<Complex> values_;
    QImage image_;
    QRectF plotRect() const;
    double scale() const;
    QRectF shapeRect(const Shape &shape) const;
    Complex sample(QPointF position) const;
    double scalar(Complex value) const;
    QColor color(double value) const;
    void rebuildImage();
};
QColor shapeColor(int index);
} // namespace legacy
