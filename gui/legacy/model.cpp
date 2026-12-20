#include "model.hpp"
#include <QFile>
#include <QJsonArray>
#include <QJsonDocument>
#include <QSaveFile>
#include <cmath>
#include <stdexcept>

namespace legacy
{
namespace
{
[[noreturn]] void invalid(const QString &message)
{
    throw std::runtime_error(message.toStdString());
}
double number(const QJsonObject &o, const char *key)
{
    const auto v = o.value(QLatin1String(key));
    if (!v.isDouble() || !std::isfinite(v.toDouble()))
        invalid(QString("Missing or invalid number: %1").arg(key));
    return v.toDouble();
}
int integer(const QJsonObject &o, const char *key)
{
    const double v = number(o, key);
    if (v != std::floor(v) || v < -1000000 || v > 1000000)
        invalid(QString("Invalid integer: %1").arg(key));
    return int(v);
}
QString string(const QJsonObject &o, const char *key)
{
    if (!o.value(QLatin1String(key)).isString())
        invalid(QString("Missing text: %1").arg(key));
    return o.value(QLatin1String(key)).toString();
}
Complex complexValue(const QJsonValue &value)
{
    const auto a = value.toArray();
    if (a.size() != 2 || !a[0].isDouble() || !a[1].isDouble() || !std::isfinite(a[0].toDouble()) ||
        !std::isfinite(a[1].toDouble()))
        invalid("Invalid complex value");
    return {a[0].toDouble(), a[1].toDouble()};
}
std::vector<Complex> field(const QJsonValue &value, int n)
{
    if (!value.isArray() || value.toArray().size() != n)
        invalid("Field dimensions do not match the grid");
    std::vector<Complex> result;
    result.reserve(n);
    for (const auto &sample : value.toArray())
        result.push_back(complexValue(sample));
    return result;
}
} // namespace
QString shapeName(ShapeKind kind)
{
    switch (kind)
    {
    case ShapeKind::Rectangle:
        return "Rectangle";
    case ShapeKind::Ellipse:
        return "Ellipse";
    case ShapeKind::Circle:
        return "Circle";
    }
    return {};
}
QString complexText(Complex value, int digits)
{
    return QString("%1 %2 %3i")
        .arg(value.real(), 0, 'g', digits)
        .arg(value.imag() < 0 ? "−" : "+")
        .arg(std::abs(value.imag()), 0, 'g', digits);
}
QString Project::validate() const
{
    const auto finite = [](double v) { return std::isfinite(v); };
    for (double v : {width, height, wavelength, backgroundIndex, backgroundExtinction, kx, ky, targetReal,
                     targetImag, tolerance})
        if (!finite(v))
            return "All simulation values must be finite.";
    if (width < 0.01 || height < 0.01 || width > 1000 || height > 1000 || wavelength < 0.01 ||
        wavelength > 1000)
        return "Cell dimensions and wavelength must be between 0.01 and 1000 µm.";
    if (nx < 3 || ny < 3 || nx > maxGridPoints || ny > maxGridPoints)
        return QString("Use 3–%1 grid points per axis.").arg(maxGridPoints);
    if (preconditioner != "fft" && preconditioner != "multigrid" && preconditioner != "none")
        return "Invalid mode preconditioner.";
    if ((innerSolver != "gmres" && innerSolver != "lgmres" && innerSolver != "bcgs") || innerRestart < 5 ||
        innerRestart > 500 || fftThreads < 1 || fftThreads > 64)
        return "Invalid inner solver or restart size.";
    if (modeCount < 1 || modeCount > 24 || modeCount > 2 * nx * ny - 2)
        return "Invalid number of requested modes.";
    if (backgroundIndex < 0.01 || backgroundIndex > 20 || backgroundExtinction < 0 ||
        backgroundExtinction > 20)
        return "Background n must be 0.01–20 and κ must be 0–20.";
    if (std::abs(kx) > 20 || std::abs(ky) > 20 || std::abs(targetReal) > 20 || std::abs(targetImag) > 20)
        return "Normalized wavevectors must be between −20 and 20.";
    if (tolerance < 1e-7 || tolerance > 0.01 || maxIterations < 1 || maxIterations > 10000 ||
        innerIterations < 1 || innerIterations > 20000)
        return "Invalid solver tolerance or iteration limit.";
    if (shapes.size() > 256)
        return "This editor supports up to 256 shapes.";
    for (const auto &s : shapes)
    {
        for (double v : {s.x, s.y, s.width, s.height, s.index, s.extinction})
            if (!finite(v))
                return "Shape properties must be finite.";
        if (s.name.trimmed().isEmpty() || s.name.size() > 100)
            return "Give each shape a name of 1–100 characters.";
        if (s.kind != ShapeKind::Rectangle && s.kind != ShapeKind::Ellipse && s.kind != ShapeKind::Circle)
            return "Unsupported shape type.";
        if (std::abs(s.x) > 1000 || std::abs(s.y) > 1000 || s.width < 0.001 || s.height < 0.001 ||
            s.width > 1000 || s.height > 1000)
            return "Invalid shape position or dimensions.";
        if (s.kind == ShapeKind::Circle && s.width != s.height)
            return "Circle width and height must match.";
        if (s.index < 0.01 || s.index > 20 || s.extinction < 0 || s.extinction > 20)
            return "Material n must be 0.01–20 and κ must be 0–20.";
    }
    return {};
}
QJsonObject Project::json() const
{
    QJsonArray objects;
    for (const auto &s : shapes)
        objects.append(QJsonObject{{"name", s.name},
                                   {"kind", shapeName(s.kind)},
                                   {"x", s.x},
                                   {"y", s.y},
                                   {"width", s.width},
                                   {"height", s.height},
                                   {"n", s.index},
                                   {"kappa", s.extinction}});
    return {{"format", "c2em-mode-project"},
            {"version", 1},
            {"length_unit", "um"},
            {"width", width},
            {"height", height},
            {"wavelength", wavelength},
            {"nx", nx},
            {"ny", ny},
            {"background_n", backgroundIndex},
            {"background_kappa", backgroundExtinction},
            {"kx_over_k0", kx},
            {"ky_over_k0", ky},
            {"target_real", targetReal},
            {"target_imag", targetImag},
            {"mode_count", modeCount},
            {"tolerance", tolerance},
            {"max_iterations", maxIterations},
            {"inner_iterations", innerIterations},
            {"preconditioner", preconditioner},
            {"inner_solver", innerSolver},
            {"inner_restart", innerRestart},
            {"fft_threads", fftThreads},
            {"subpixel", subpixel},
            {"shapes", objects}};
}
QString Project::validateRun() const
{
    const auto error = validate();
    if (!error.isEmpty())
        return error;
    // The GUI keeps full complex fields for both branches plus JSON for export.
    // Bound that storage independently of the solver's own matrix-free memory.
    if (qint64(nx) * ny * modeCount > maxModeSamples)
        return "Reduce grid size or mode count: the interactive viewer supports up to 1,048,576 samples × "
               "modes per run.";
    return {};
}
Project Project::fromJson(const QJsonObject &o)
{
    if (o["format"] != "c2em-mode-project" || o["version"] != 1 || o["length_unit"] != "um")
        invalid("This is not a supported Eigenmode Studio project.");
    Project p;
    p.width = number(o, "width");
    p.height = number(o, "height");
    p.wavelength = number(o, "wavelength");
    p.nx = integer(o, "nx");
    p.ny = integer(o, "ny");
    p.modeCount = integer(o, "mode_count");
    p.backgroundIndex = number(o, "background_n");
    p.backgroundExtinction = number(o, "background_kappa");
    p.kx = number(o, "kx_over_k0");
    p.ky = number(o, "ky_over_k0");
    p.targetReal = number(o, "target_real");
    p.targetImag = number(o, "target_imag");
    p.tolerance = number(o, "tolerance");
    p.maxIterations = integer(o, "max_iterations");
    p.innerIterations = integer(o, "inner_iterations");
    if (o.contains("fft_threads"))
        p.fftThreads = integer(o, "fft_threads");
    if (o.contains("inner_solver"))
        p.innerSolver = string(o, "inner_solver");
    if (o.contains("inner_restart"))
        p.innerRestart = integer(o, "inner_restart");
    if (o.contains("preconditioner"))
    {
        if (!o["preconditioner"].isString())
            invalid("Invalid mode preconditioner.");
        p.preconditioner = o["preconditioner"].toString();
    }
    if (!o["subpixel"].isBool() || !o["shapes"].isArray())
        invalid("Invalid sampling or geometry description.");
    p.subpixel = o["subpixel"].toBool();
    p.shapes.clear();
    const auto shapes = o["shapes"].toArray();
    if (shapes.size() > 256)
        invalid("Too many shapes.");
    for (const auto &v : shapes)
    {
        const auto obj = v.toObject();
        Shape s;
        s.name = string(obj, "name");
        const auto kind = string(obj, "kind");
        if (kind == "Rectangle")
            s.kind = ShapeKind::Rectangle;
        else if (kind == "Ellipse")
            s.kind = ShapeKind::Ellipse;
        else if (kind == "Circle")
            s.kind = ShapeKind::Circle;
        else
            invalid("Unknown shape type: " + kind);
        s.x = number(obj, "x");
        s.y = number(obj, "y");
        s.width = number(obj, "width");
        s.height = number(obj, "height");
        s.index = number(obj, "n");
        s.extinction = number(obj, "kappa");
        p.shapes.push_back(s);
    }
    const auto error = p.validate();
    if (!error.isEmpty())
        invalid(error);
    return p;
}
Results Results::fromJson(const QJsonObject &o)
{
    if (o["format"] != "c2em-mode-results" || o["version"] != 1)
        invalid("Unsupported eigenmode results file.");
    Results r;
    r.project = Project::fromJson(o["project"].toObject());
    const auto limit = r.project.validateRun();
    if (!limit.isEmpty())
        invalid(limit);
    r.status = string(o, "status");
    r.message = string(o, "message");
    r.iterations = integer(o, "iterations");
    if (r.status != "converged" && r.status != "partial" && r.status != "not_converged")
        invalid("Invalid solve status.");
    if (!o["modes"].isArray() || o["modes"].toArray().size() > r.project.modeCount)
        invalid("Invalid mode list.");
    const int n = r.project.nx * r.project.ny;
    for (const auto &value : o["modes"].toArray())
    {
        const auto m = value.toObject();
        Mode mode;
        mode.lambda = complexValue(m["kz_squared"]);
        mode.residual = number(m, "eigen_residual");
        mode.propagation = string(m, "propagation");
        if (mode.propagation != "regular" && mode.propagation != "zero" && mode.propagation != "near_cutoff")
            invalid("Invalid cutoff classification.");
        if (mode.residual < 0)
            invalid("Residuals cannot be negative.");
        mode.ex = field(m["ex"], n);
        mode.ey = field(m["ey"], n);
        const auto branches = m["branches"].toArray();
        if (branches.size() != 2)
            invalid("Each mode must have two kz branches.");
        for (int b = 0; b < 2; ++b)
        {
            const auto obj = branches[b].toObject();
            auto &branch = mode.branches[b];
            branch.kz = complexValue(obj["kz"]);
            branch.status = string(obj, "status");
            if (branch.status != "valid" && branch.status != "residual_too_large" &&
                branch.status != "cutoff" && branch.status != "not_reconstructed")
                invalid("Invalid branch classification.");
            if (obj["maxwell_residual"].isDouble())
                branch.residual = number(obj, "maxwell_residual");
            if (obj["fields"].isArray())
            {
                const auto fields = obj["fields"].toArray();
                if (fields.size() != 6)
                    invalid("Expected six electromagnetic components.");
                for (int c = 0; c < 6; ++c)
                    branch.fields[c] = field(fields[c], n);
            }
            if (branch.valid() && (branch.fields[0].empty() || !branch.residual))
                invalid("Incomplete reconstructed mode.");
        }
        r.modes.push_back(std::move(mode));
    }
    return r;
}
QJsonObject readJson(const QString &path)
{
    QFile file(path);
    if (!file.open(QIODevice::ReadOnly))
        invalid(file.errorString());
    if (file.size() > qint64{1024} * 1024 * 1024)
        invalid("File exceeds the 1 GiB import limit.");
    QJsonParseError error;
    const auto document = QJsonDocument::fromJson(file.readAll(), &error);
    if (error.error != QJsonParseError::NoError || !document.isObject())
        invalid("Invalid JSON: " + error.errorString());
    return document.object();
}
void writeJson(const QString &path, const QJsonObject &object)
{
    QSaveFile file(path);
    if (!file.open(QIODevice::WriteOnly))
        invalid(file.errorString());
    const auto bytes = QJsonDocument(object).toJson(QJsonDocument::Compact);
    if (file.write(bytes) != bytes.size() || !file.commit())
        invalid(file.errorString());
}
} // namespace legacy
