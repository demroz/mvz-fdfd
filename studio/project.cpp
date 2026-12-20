#include "project.hpp"
#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QJsonArray>
#include <QJsonDocument>
#include <QRegularExpression>
#include <QSaveFile>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace mvz::studio
{
namespace
{
void fail(const QString &s)
{
    throw std::runtime_error(s.toStdString());
}
double number(const QJsonObject &o, const char *key)
{
    if (!o[key].isDouble() || !std::isfinite(o[key].toDouble()))
        fail(QString("Missing/invalid number: %1").arg(key));
    return o[key].toDouble();
}
int integer(const QJsonObject &o, const char *key)
{
    double v = number(o, key);
    if (v != std::floor(v) || v < 0 || v > 100000000)
        fail(QString("Invalid integer: %1").arg(key));
    return int(v);
}
QString string(const QJsonObject &o, const char *key)
{
    if (!o[key].isString())
        fail(QString("Missing string: %1").arg(key));
    return o[key].toString();
}
QJsonArray array3(const std::array<double, 3> &a)
{
    return {a[0], a[1], a[2]};
}
std::array<double, 3> vector3(const QJsonValue &v)
{
    if (!v.isArray() || v.toArray().size() != 3)
        fail("Expected three coordinates");
    std::array<double, 3> a;
    for (int i = 0; i < 3; ++i)
    {
        auto x = v.toArray()[i];
        if (!x.isDouble() || !std::isfinite(x.toDouble()))
            fail("Invalid coordinate");
        a[i] = x.toDouble();
    }
    return a;
}
bool boolean(const QJsonObject &o, const char *key)
{
    if (!o[key].isBool())
        fail(QString("Missing boolean: %1").arg(key));
    return o[key].toBool();
}
} // namespace
QVector<double> parseSnaps(const QString &s)
{
    QVector<double> out;
    for (const auto &token : s.split(QRegularExpression("[,;\\s]+"), Qt::SkipEmptyParts))
    {
        bool ok = false;
        auto x = token.toDouble(&ok);
        if (!ok || !std::isfinite(x))
            fail("Snap points must be finite numbers separated by commas or spaces.");
        out.push_back(x);
    }
    if (out.size() > 10000)
        fail("Too many snap points (maximum 10000 per axis).");
    return out;
}
QString snapText(const QVector<double> &xs)
{
    QStringList s;
    for (auto x : xs)
        s << QString::number(x, 'g', 17);
    return s.join(", ");
}
void Project::validate() const
{
    auto positive = [](double x) { return std::isfinite(x) && x > 0; };
    if (!positive(wavelength) || !positive(backgroundN) || !std::isfinite(backgroundK) || backgroundK < 0)
        fail("Invalid wavelength or background index.");
    if (!std::isfinite(kx) || !std::isfinite(ky) || !positive(na) || na > 5)
        fail("Invalid transverse wavevector or NA.");
    if (!positive(tolerance) || tolerance >= 1 || iterations < 1 || threads < 1 || threads > 256 ||
        ranks < 1 || !positive(memoryGiB))
        fail("Invalid solver or resource settings.");
    if (!QStringList{"x", "y"}.contains(polarization) ||
        !QStringList{"direct", "gmres", "bcgs", "tfqmr"}.contains(method) ||
        !QStringList{"backend-default", "none", "jacobi", "ilu", "shifted-amg", "sweeping"}.contains(preconditioner))
        fail("Unsupported solver selection.");
    if (!std::isfinite(shiftStrength) || shiftStrength < 0.01 || shiftStrength > 5)
        fail("Shift strength must be between 0.01 and 5.");
    if (!QStringList{"auto", "assembled", "matrix-free"}.contains(operatorType) ||
        !QStringList{"curl-curl", "continuity"}.contains(formulation) || restart < 5 || restart > 500 ||
        pmlOrder < 2 || pmlOrder > 6 || !std::isfinite(pmlReflection) || pmlReflection < 0 ||
        pmlReflection >= 1)
        fail("Invalid operator, formulation, restart or PML settings.");
    if (method == "direct" && (operatorType == "matrix-free" || preconditioner != "backend-default"))
        fail("Direct LU requires auto/assembled operator and backend-default preconditioner.");
    if (previewNx < 3 || previewNx > 4096 || previewNy < 3 || previewNy > 4096 || modes < 1 || modes > 500 ||
        !std::isfinite(previewZ) || !std::isfinite(targetReal) || !std::isfinite(targetImag))
        fail("Invalid mode-preview parameters.");
    for (const auto &a : axes)
    {
        if (!positive(a.length) || !positive(a.maxStep) || !positive(a.pml))
            fail("Lengths, maximum cell sizes and PML thickness must be positive.");
        if (!QStringList{"periodic", "pml", "pec"}.contains(a.boundary))
            fail("Unknown boundary condition.");
        if (a.snaps.size() > 10000)
            fail("Too many snap points.");
        for (auto x : a.snaps)
            if (!std::isfinite(x) || x < -a.length / 2 || x > a.length / 2)
                fail("Snap point is outside the physical domain.");
    }
    if (shapes.size() > 1000)
        fail("Too many shapes (maximum 1000).");
    for (const auto &s : shapes)
    {
        if (!QStringList{"box", "ellipsoid", "cylinder-z"}.contains(s.kind) || !positive(s.n) ||
            !std::isfinite(s.k) || s.k < 0)
            fail("Invalid geometry or material.");
        for (int a = 0; a < 3; ++a)
        {
            if (!positive(s.size[a]) || !std::isfinite(s.center[a]))
                fail("Shape dimensions must be positive.");
            if (s.center[a] - s.size[a] / 2 < -axes[a].length / 2 - 1e-12 ||
                s.center[a] + s.size[a] / 2 > axes[a].length / 2 + 1e-12)
                fail("Shape extends outside the physical domain; resize or reposition it.");
        }
    }
}
QJsonObject Project::json() const
{
    QJsonArray ax, objects;
    for (const auto &a : axes)
    {
        QJsonArray snaps;
        for (auto x : a.snaps)
            snaps.append(x);
        ax.append(QJsonObject{{"length", a.length},
                              {"max_step", a.maxStep},
                              {"snap_points", snaps},
                              {"boundary", a.boundary},
                              {"pml_thickness", a.pml}});
    }
    for (const auto &s : shapes)
        objects.append(QJsonObject{{"name", s.name},
                                   {"kind", s.kind},
                                   {"center", array3(s.center)},
                                   {"size", array3(s.size)},
                                   {"n", s.n},
                                   {"k", s.k}});
    return {{"format", "mvz-project"},
            {"version", 1},
            {"length_unit", "um"},
            {"name", name},
            {"axes", ax},
            {"snap_geometry", snapGeometry},
            {"shapes", objects},
            {"physics", QJsonObject{{"wavelength", wavelength},
                                    {"background_n", backgroundN},
                                    {"background_k", backgroundK},
                                    {"kx_over_k0", kx},
                                    {"ky_over_k0", ky},
                                    {"na", na},
                                    {"polarization", polarization}}},
            {"solver", QJsonObject{{"method", method},
                                   {"preconditioner", preconditioner},
                                   {"operator", operatorType},
                                   {"formulation", formulation},
                                   {"shift_strength", shiftStrength},
                                   {"gmres_restart", restart},
                                   {"pml_order", pmlOrder},
                                   {"pml_reflection", pmlReflection},
                                   {"tolerance", tolerance},
                                   {"max_iterations", iterations},
                                   {"save_fields", saveFields}}},
            {"resources", QJsonObject{{"threads", threads}, {"mpi_ranks", ranks}, {"memory_gib", memoryGiB}}},
            {"mode_preview", QJsonObject{{"nx", previewNx},
                                         {"ny", previewNy},
                                         {"modes", modes},
                                         {"z", previewZ},
                                         {"target_real", targetReal},
                                         {"target_imag", targetImag}}}};
}
Project Project::parse(const QJsonObject &o)
{
    if (o["format"] != "mvz-project" || o["version"] != 1 || o["length_unit"] != "um")
        fail("Expected mvz-project version 1 in micrometres.");
    Project p;
    p.name = string(o, "name");
    p.snapGeometry = boolean(o, "snap_geometry");
    auto ax = o["axes"].toArray();
    if (ax.size() != 3)
        fail("Expected X, Y and Z axes.");
    for (int i = 0; i < 3; ++i)
    {
        auto a = ax[i].toObject();
        auto &v = p.axes[i];
        v.length = number(a, "length");
        v.maxStep = number(a, "max_step");
        v.boundary = string(a, "boundary");
        v.pml = number(a, "pml_thickness");
        if (!a["snap_points"].isArray())
            fail("Missing snap points");
        for (auto x : a["snap_points"].toArray())
        {
            if (!x.isDouble() || !std::isfinite(x.toDouble()))
                fail("Invalid snap coordinate");
            v.snaps.push_back(x.toDouble());
        }
    }
    if (!o["shapes"].isArray())
        fail("Missing geometry list");
    p.shapes.clear();
    for (auto v : o["shapes"].toArray())
    {
        auto s = v.toObject();
        Shape x;
        x.name = string(s, "name");
        x.kind = string(s, "kind");
        x.center = vector3(s["center"]);
        x.size = vector3(s["size"]);
        x.n = number(s, "n");
        x.k = number(s, "k");
        p.shapes.push_back(x);
    }
    auto f = o["physics"].toObject();
    p.wavelength = number(f, "wavelength");
    p.backgroundN = number(f, "background_n");
    p.backgroundK = number(f, "background_k");
    p.kx = number(f, "kx_over_k0");
    p.ky = number(f, "ky_over_k0");
    p.na = number(f, "na");
    p.polarization = string(f, "polarization");
    auto s = o["solver"].toObject();
    p.method = string(s, "method");
    p.preconditioner = string(s, "preconditioner");
    p.operatorType = s.contains("operator") ? string(s, "operator") : "auto";
    p.formulation = s.contains("formulation") ? string(s, "formulation") : "curl-curl";
    p.shiftStrength = s.contains("shift_strength") ? number(s, "shift_strength") : 0.5;
    p.restart = s.contains("gmres_restart") ? integer(s, "gmres_restart") : 40;
    p.pmlOrder = s.contains("pml_order") ? integer(s, "pml_order") : 3;
    p.pmlReflection = s.contains("pml_reflection") ? number(s, "pml_reflection") : 0;
    p.tolerance = number(s, "tolerance");
    p.iterations = integer(s, "max_iterations");
    p.saveFields = boolean(s, "save_fields");
    auto r = o["resources"].toObject();
    p.threads = integer(r, "threads");
    p.ranks = integer(r, "mpi_ranks");
    p.memoryGiB = number(r, "memory_gib");
    auto m = o["mode_preview"].toObject();
    p.previewNx = integer(m, "nx");
    p.previewNy = integer(m, "ny");
    p.modes = integer(m, "modes");
    p.previewZ = number(m, "z");
    p.targetReal = number(m, "target_real");
    p.targetImag = number(m, "target_imag");
    p.validate();
    return p;
}
Mesh makeMesh(const Project &p)
{
    p.validate();
    Mesh mesh;
    mesh.cells = 1;
    for (int a = 0; a < 3; ++a)
    {
        const auto &axis = p.axes[a];
        QVector<double> anchors = axis.snaps;
        double lo = -axis.length / 2, hi = axis.length / 2;
        anchors << lo << hi;
        if (axis.boundary == "pml")
            anchors << lo - axis.pml << hi + axis.pml;
        if (p.snapGeometry)
            for (const auto &s : p.shapes)
                anchors << s.center[a] - s.size[a] / 2 << s.center[a] + s.size[a] / 2;
        std::sort(anchors.begin(), anchors.end());
        anchors.erase(std::unique(anchors.begin(), anchors.end()), anchors.end());
        auto &nodes = mesh.nodes[a];
        nodes.push_back(anchors[0]);
        for (int j = 1; j < anchors.size(); ++j)
        {
            const double width = anchors[j] - anchors[j - 1], count = std::ceil(width / axis.maxStep);
            if (!std::isfinite(width) || !std::isfinite(count) || count > 100000 ||
                nodes.size() + count > 100001)
                fail("Mesh exceeds 100000 cells on one axis; increase maximum step.");
            if (width <= std::numeric_limits<double>::epsilon() *
                             std::max({1.0, std::abs(anchors[j]), std::abs(anchors[j - 1])}) * 8)
                fail("Distinct snap points are too close to represent safely; merge them explicitly.");
            const int n = std::max(1, int(count));
            for (int k = 1; k < n; ++k)
                nodes.push_back(anchors[j - 1] + width * (double(k) / n));
            nodes.push_back(anchors[j]); // Preserve exact requested anchors, never round them.
        }
        const qint64 n = nodes.size() - 1;
        if (mesh.cells > std::numeric_limits<qint64>::max() / n)
            fail("Mesh cell count overflows.");
        mesh.cells *= n;
    }
    return mesh;
}
QJsonObject Mesh::json() const
{
    QJsonArray axes;
    for (const auto &nodes : this->nodes)
    {
        QJsonArray values;
        for (auto x : nodes)
            values.append(x);
        axes.append(values);
    }
    return {{"node_coordinates_um", axes},
            {"cell_count", QString::number(cells)},
            {"layout", "rectilinear-primal-nodes"}};
}
QJsonObject readObject(const QString &path)
{
    QFile file(path);
    if (!file.open(QIODevice::ReadOnly))
        fail(file.errorString());
    if (file.size() > 1024ll * 1024 * 1024)
        fail("JSON exceeds 1 GiB viewer limit; use sliced field exports.");
    QJsonParseError e;
    auto d = QJsonDocument::fromJson(file.readAll(), &e);
    if (e.error != QJsonParseError::NoError || !d.isObject())
        fail("Invalid JSON object: " + e.errorString());
    return d.object();
}
void writeObject(const QString &path, const QJsonObject &object)
{
    QSaveFile f(path);
    if (!f.open(QIODevice::WriteOnly))
        fail(f.errorString());
    auto bytes = QJsonDocument(object).toJson(QJsonDocument::Indented);
    if (f.write(bytes) != bytes.size() || !f.commit())
        fail("Could not atomically save file: " + path);
}
QJsonObject legacyPreview(const Project &p)
{
    p.validate();
    if (p.axes[0].boundary != "periodic" || p.axes[1].boundary != "periodic")
        fail("2D mode preview requires periodic X and Y boundaries.");
    if (std::abs(p.previewZ) > p.axes[2].length / 2)
        fail("Preview plane is outside the physical Z domain.");
    if (qint64(p.previewNx) * p.previewNy * p.modes > 1048576)
        fail("Mode preview exceeds the laptop sample budget; reduce grid or modes.");
    QJsonArray shapes;
    for (const auto &s : p.shapes)
    {
        const double dz = 2 * (p.previewZ - s.center[2]) / s.size[2];
        if (std::abs(dz) >= 1)
            continue;
        double factor = s.kind == "ellipsoid" ? std::sqrt(1 - dz * dz) : 1;
        shapes.append(QJsonObject{{"name", s.name},
                                  {"kind", s.kind == "box" ? "Rectangle" : "Ellipse"},
                                  {"x", s.center[0]},
                                  {"y", s.center[1]},
                                  {"width", s.size[0] * factor},
                                  {"height", s.size[1] * factor},
                                  {"n", s.n},
                                  {"kappa", s.k}});
    }
    return {{"format", "c2em-mode-project"},
            {"version", 1},
            {"length_unit", "um"},
            {"width", p.axes[0].length},
            {"height", p.axes[1].length},
            {"wavelength", p.wavelength},
            {"nx", p.previewNx},
            {"ny", p.previewNy},
            {"mode_count", p.modes},
            {"background_n", p.backgroundN},
            {"background_kappa", p.backgroundK},
            {"kx_over_k0", p.kx},
            {"ky_over_k0", p.ky},
            {"target_real", p.targetReal},
            {"target_imag", p.targetImag},
            {"tolerance", p.tolerance},
            {"max_iterations", 1000},
            {"inner_iterations", p.iterations},
            {"inner_solver", p.method == "bcgs" ? "bcgs" : "gmres"},
            {"inner_restart", 40},
            {"fft_threads", std::min(64, p.threads)},
            {"preconditioner", "fft"},
            {"subpixel", false},
            {"shapes", shapes}};
}
void exportHpcBundle(const Project &p, const QString &directory)
{
    makeMesh(p);
    if (QFileInfo::exists(directory) || !QDir().mkpath(directory))
        fail("Job directory already exists or cannot be created.");
    writeObject(directory + "/project.json", p.json());
    QString script = "#!/bin/sh\nset -eu\nJOB_DIR=$(CDPATH= cd -- \"$(dirname -- \"$0\")\" && pwd)\nexport "
                     "OMP_NUM_THREADS=" +
                     QString::number(p.threads) +
                     "\nexport OPENBLAS_NUM_THREADS=" + QString::number(p.threads) + "\n";
    script += p.ranks > 1 ? "exec mpiexec -n " + QString::number(p.ranks) + " " : "exec ";
    script += "\"${MVZ_SOLVER:-mvz-fdfd3d}\" --solve \"$JOB_DIR/project.json\" \"$JOB_DIR/results.json\"\n";
    QSaveFile f(directory + "/run.sh");
    auto data = script.toUtf8();
    if (!f.open(QIODevice::WriteOnly) || f.write(data) != data.size() || !f.commit())
        fail("Could not save job launcher.");
    QFile::setPermissions(directory + "/run.sh", QFileDevice::ReadOwner | QFileDevice::WriteOwner |
                                                     QFileDevice::ExeOwner | QFileDevice::ReadGroup |
                                                     QFileDevice::ExeGroup);
}
} // namespace mvz::studio
