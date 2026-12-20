#pragma once
#include "project.hpp"
#include "vector_field.hpp"
#include <QColor>
#include <QJsonArray>
#include <QPolygonF>
#include <QWidget>
#include <complex>

namespace mvz::studio
{
class View : public QWidget
{
    Q_OBJECT
  public:
    explicit View(QWidget *parent = nullptr);
    bool threeDimensional = true;
    int vectorFamily = -1; // -1 scalar, 0 E, 1 H, 2 average power flow
    bool vectorVolume = false, equalArrows = false;
    int vectorDensity = 12;
    double vectorPhase = 0;
    void setVectorFields(const QJsonArray &fields, const Project &p)
    {
        vectors.load(fields, p);
        vectorCacheValid = false;
        update();
    }
    QVector<VectorGlyph> vectorGlyphs();
    double vectorSpacing() const;
    QString vectorDescription(double peak) const;
    static QColor vectorColor(double fraction);
    static void drawArrow(QPainter &, QPointF, QPointF, QColor);
    static QString describeGlyph(const VectorGlyph &, int);

    double opacity = .45;
    void resetCamera();
    Project project;
    Mesh mesh;
    int plane = 0;
    double position = 0;
    bool grid = true;
    int selected = -1;
    QJsonObject field;
    QString representation = "Magnitude", quantity = "total";
    void clearField()
    {
        field = {};
        vectorFamily = -1;
        vectors.clear();
        vectorCacheValid = false;
        vectorHits.clear();
        update();
    }
  signals:
    void inspected(QString);
    void shapeSelected(int);

  protected:
    void paintEvent(QPaintEvent *) override;
    void mouseMoveEvent(QMouseEvent *) override;
    void mousePressEvent(QMouseEvent *) override;

    void mouseReleaseEvent(QMouseEvent *) override;
    void wheelEvent(QWheelEvent *) override;

  private:
    void paint3D(QPainter &);
    VectorField vectors;
    struct CachedVector
    {
        Point3 position;
        FieldVector field;
    };
    QVector<CachedVector> vectorCache;
    bool vectorCacheValid = false, cachedVolume = false;
    int cachedDensity = 0, cachedPlane = 0;
    double cachedPosition = 0;
    QString cachedQuantity;
    QVector<QPair<QPointF, VectorGlyph>> vectorHits;
    double yaw = -.65, pitch = .5, zoom = 1;
    QPointF pan, lastMouse, pressMouse;
    bool dragged = false;
    QVector<QPair<QPolygonF, int>> hitFaces;
    QRectF area() const;
    std::array<int, 3> axes() const;
    QPointF world(QPointF) const;
    QPointF screen(QPointF) const;
    double sample(int, int, int) const;
};
} // namespace mvz::studio
