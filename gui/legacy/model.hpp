#pragma once
#include <QJsonObject>
#include <QString>
#include <QVector>
#include <array>
#include <complex>
#include <optional>
#include <vector>

namespace legacy
{
using Complex = std::complex<double>;
enum class ShapeKind
{
    Rectangle,
    Ellipse,
    Circle
};
struct Shape
{
    QString name = "Core";
    ShapeKind kind = ShapeKind::Rectangle;
    double x = 0, y = 0, width = 0.6, height = 0.4;
    double index = 1.5, extinction = 0;
};
struct Project
{
    static constexpr int maxGridPoints = 4096;
    static constexpr qint64 maxModeSamples = 1048576;
    double width = 2, height = 2, wavelength = 1.5;
    int nx = 24, ny = 24, modeCount = 4;
    double backgroundIndex = 1, backgroundExtinction = 0;
    double kx = 0, ky = 0;                 // Normalized by k0.
    double targetReal = 1, targetImag = 0; // kz/k0 search target.
    double tolerance = 1e-4;
    int maxIterations = 1000, innerIterations = 2000;
    QString preconditioner = "fft";
    QString innerSolver = "gmres";
    int innerRestart = 100;
    int fftThreads = 4;
    bool subpixel = false;
    QVector<Shape> shapes{Shape{}};
    QString validate() const;
    QString validateRun() const;
    QJsonObject json() const;
    static Project fromJson(const QJsonObject &object);
};
struct Branch
{
    Complex kz{};
    QString status;
    std::optional<double> residual;
    std::array<std::vector<Complex>, 6> fields;
    bool valid() const
    {
        return status == "valid";
    }
};
struct Mode
{
    Complex lambda{};
    double residual = 0;
    QString propagation;
    std::vector<Complex> ex, ey;
    std::array<Branch, 2> branches;
};
struct Results
{
    Project project;
    QString status, message;
    int iterations = 0;
    QVector<Mode> modes;
    static Results fromJson(const QJsonObject &object);
};
QString shapeName(ShapeKind kind);
QString complexText(Complex value, int digits = 6);
QJsonObject readJson(const QString &path);
void writeJson(const QString &path, const QJsonObject &object);
// Used only by the isolated --solve child process.
int solveProject(const QString &input, const QString &output, std::size_t applicationBudget = 0, bool exportFields = true);
} // namespace legacy
