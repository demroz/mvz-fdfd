#pragma once
#include <QJsonObject>
#include <QString>
#include <QVector>
#include <array>

namespace mvz::studio
{
struct Axis
{
    double length = 1, maxStep = 0.05;
    QVector<double> snaps;
    QString boundary = "periodic";
    double pml = 0.2;
};
struct Shape
{
    QString name = "Box", kind = "box";
    std::array<double, 3> center{0, 0, 0}, size{0.3, 0.3, 0.4};
    double n = 1.5, k = 0;
};
struct Project
{
    QString name = "Untitled experiment";
    std::array<Axis, 3> axes{
        {{0.6, 0.05, {}, "periodic", 0.2}, {0.6, 0.05, {}, "periodic", 0.2}, {0.8, 0.05, {}, "pml", 0.5}}};
    QVector<Shape> shapes{Shape{}};
    bool snapGeometry = true;
    double wavelength = 1.0, backgroundN = 1, backgroundK = 0;
    double kx = 0, ky = 0, na = 0.9, tolerance = 1e-5;
    QString polarization = "x", method = "direct", preconditioner = "backend-default";
    QString operatorType = "auto", formulation = "continuity";
    int restart = 40, pmlOrder = 3;
    double pmlReflection = 0; // Zero preserves the original fixed-strength SC-PML.
    double shiftStrength = 0.5; // Artificial absorption used only by shifted preconditioners.
    int iterations = 2000, threads = 4, ranks = 1;
    double memoryGiB = 8;
    bool saveFields = true;
    int previewNx = 24, previewNy = 24, modes = 4;
    double previewZ = 0, targetReal = 1, targetImag = 0;
    QJsonObject json() const;
    static Project parse(const QJsonObject &);
    void validate() const;
};
struct Mesh
{
    std::array<QVector<double>, 3> nodes;
    qint64 cells = 0;
    QJsonObject json() const;
};
Mesh makeMesh(const Project &);
QVector<double> parseSnaps(const QString &);
QString snapText(const QVector<double> &);
QJsonObject readObject(const QString &path);
void writeObject(const QString &path, const QJsonObject &object);
QJsonObject legacyPreview(const Project &);
void exportHpcBundle(const Project &, const QString &directory);
} // namespace mvz::studio
