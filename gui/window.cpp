#include "window.hpp"
#include <QJsonArray>
#include <QProcessEnvironment>
#include <QSlider>
#include <QtWidgets>
#include <algorithm>
#include <cmath>
namespace mvz::studio
{
namespace
{
QDoubleSpinBox *real(QFormLayout *f, const QString &label, const QString &id, double lo = -1e6,
                     double hi = 1e6, int decimals = 8)
{
    auto *s = new QDoubleSpinBox;
    s->setObjectName(id);
    s->setDecimals(decimals);
    s->setRange(lo, hi);
    s->setSingleStep(.01);
    s->setKeyboardTracking(false);
    f->addRow(label, s);
    return s;
}
QSpinBox *integer(QFormLayout *f, const QString &label, const QString &id, int lo, int hi)
{
    auto *s = new QSpinBox;
    s->setObjectName(id);
    s->setRange(lo, hi);
    s->setKeyboardTracking(false);
    f->addRow(label, s);
    return s;
}
QComboBox *combo(QFormLayout *f, const QString &label, const QString &id, const QStringList &items)
{
    auto *c = new QComboBox;
    c->setObjectName(id);
    c->addItems(items);
    f->addRow(label, c);
    return c;
}
QFormLayout *form(QTabWidget *tabs, const QString &title)
{
    auto *scroll = new QScrollArea;
    scroll->setWidgetResizable(true);
    auto *w = new QWidget;
    auto *f = new QFormLayout(w);
    f->setFieldGrowthPolicy(QFormLayout::AllNonFixedFieldsGrow);
    scroll->setWidget(w);
    tabs->addTab(scroll, title);
    return f;
}
void validateFields(const QJsonObject &r)
{
    if (r["format"] != "mvz-results" || r["version"] != 1)
        throw std::runtime_error("Unsupported results format.");
    const auto snapshot = Project::parse(r["project"].toObject());
    if (r["status"] != "converged" && r["status"] != "not_converged")
        throw std::runtime_error("Invalid solve status.");
    if (!r["relative_residual"].isDouble() || !std::isfinite(r["relative_residual"].toDouble()) ||
        r["relative_residual"].toDouble() < 0)
        throw std::runtime_error("Invalid residual metadata.");
    if (r["status"] == "converged" && snapshot.saveFields && r["fields"].toArray().size() != 6)
        throw std::runtime_error("Converged result is missing field components.");
    QStringList seen;

    if (!r["fields"].isArray())
        throw std::runtime_error("Missing fields list.");
    for (auto value : r["fields"].toArray())
    {
        auto f = value.toObject();
        auto component = f["component"].toString();
        if (!QStringList{"Ex", "Ey", "Ez", "Hx", "Hy", "Hz"}.contains(component) || seen.contains(component))
            throw std::runtime_error("Invalid or duplicate field component.");
        seen << component;
        auto dims = f["shape"].toArray(), coords = f["coordinates_um"].toArray();
        if (dims.size() != 3 || coords.size() != 3 || f["order"] != "x-fastest")
            throw std::runtime_error("Invalid field layout.");
        qint64 n = 1;
        for (int a = 0; a < 3; ++a)
        {
            double d = dims[a].toDouble();
            if (d < 1 || d > 100000 || d != std::floor(d) || coords[a].toArray().size() != d)
                throw std::runtime_error("Invalid field dimensions.");
            n *= qint64(d);
            if (n > 2000000)
                throw std::runtime_error("Field exceeds viewer limit.");
            double prev = -1e300;
            for (auto x : coords[a].toArray())
            {
                if (!x.isDouble() || !std::isfinite(x.toDouble()) || x.toDouble() <= prev)
                    throw std::runtime_error("Invalid field coordinates.");
                prev = x.toDouble();
            }
        }
        for (auto key : {"total", "scattered"})
        {
            auto data = f[key].toArray();
            if (data.size() != n)
                throw std::runtime_error("Field length mismatch.");
            for (auto x : data)
            {
                auto z = x.toArray();
                if (z.size() != 2 || !z[0].isDouble() || !z[1].isDouble() ||
                    !std::isfinite(z[0].toDouble()) || !std::isfinite(z[1].toDouble()))
                    throw std::runtime_error("Invalid field sample.");
            }
        }
    }
}
} // namespace
Window::Window(QWidget *parent) : QMainWindow(parent)
{
    build();
    sync();
    timeout.setSingleShot(true);
    connect(&timeout, &QTimer::timeout, this,
            [this]
            {
                log->appendPlainText("Wall-time limit reached. Cancelling.");
                cancel();
            });
    elapsedTick.setInterval(1000);
    connect(&elapsedTick, &QTimer::timeout, this, [this]
            { statusBar()->showMessage(QString("Running · %1 seconds").arg(clock.elapsed() / 1000)); });
    connect(&process, &QProcess::readyReadStandardOutput, this,
            [this] { log->appendPlainText(QString::fromUtf8(process.readAllStandardOutput())); });
    connect(&process, &QProcess::readyReadStandardError, this,
            [this] { log->appendPlainText(QString::fromUtf8(process.readAllStandardError())); });
    connect(&process, qOverload<int, QProcess::ExitStatus>(&QProcess::finished), this, &Window::finish);
    connect(&process, &QProcess::errorOccurred, this,
            [this](QProcess::ProcessError e)
            {
                if (e == QProcess::FailedToStart)
                {
                    timeout.stop();
                    elapsedTick.stop();
                    setBusy(false);
                    error(process.errorString());
                    emit jobFinished(false);
                }
            });
}
void Window::build()
{
    setWindowTitle("mvz · 3D FDFD Studio");
    resize(1380, 900);
    auto *file = menuBar()->addMenu("&File");
    file->addAction("New", this, &Window::newProject, QKeySequence::New);
    file->addAction(
        "Open project…", this,
        [this]
        {
            if (busy() || !maybeSave())
                return;
            auto p = QFileDialog::getOpenFileName(this, "Open project", {}, "JSON (*.json)");
            if (!p.isEmpty())
                loadPath(p);
        },
        QKeySequence::Open);
    file->addAction("Save", this, [this] { save(false); }, QKeySequence::Save);
    file->addAction("Save as…", this, [this] { save(true); }, QKeySequence::SaveAs);
    file->addSeparator();
    file->addAction("Export HPC job…", this, &Window::exportHpc);
    file->addAction("Open results…", this,
                    [this]
                    {
                        if (busy())
                            return;
                        auto p = QFileDialog::getOpenFileName(this, "Open results", {}, "JSON (*.json)");
                        if (!p.isEmpty())
                            try
                            {
                                openResults(p);
                            }
                            catch (const std::exception &e)
                            {
                                error(e.what());
                            }
                    });
    file->addAction("Save results…", this,
                    [this]
                    {
                        if (result.isEmpty())
                        {
                            error("No results to save.");
                            return;
                        }
                        auto path = QFileDialog::getSaveFileName(this, "Save results", {}, "JSON (*.json)");
                        if (!path.isEmpty())
                            try
                            {
                                writeObject(path, result);
                            }
                            catch (const std::exception &e)
                            {
                                error(e.what());
                            }
                    });
    auto *root = new QWidget;
    auto *layout = new QVBoxLayout(root);
    layout->setContentsMargins(12, 10, 12, 8);
    setCentralWidget(root);
    auto *header = new QHBoxLayout;
    auto *title = new QLabel("<b style='font-size:20px'>mvz</b>  /  3D FDFD Studio");
    header->addWidget(title);
    header->addStretch();
    runButton = new QPushButton("Run 3D test");
    runButton->setObjectName("run3d");
    cancelButton = new QPushButton("Cancel");
    cancelButton->setObjectName("cancelRun");
    cancelButton->setEnabled(false);
    header->addWidget(runButton);
    header->addWidget(cancelButton);
    layout->addLayout(header);
    connect(runButton, &QPushButton::clicked, this, [this] { run(false); });
    connect(cancelButton, &QPushButton::clicked, this, &Window::cancel);
    auto *split = new QSplitter;
    layout->addWidget(split, 1);
    settings = new QTabWidget;
    settings->setMinimumWidth(370);
    settings->setMaximumWidth(510);
    split->addWidget(settings);
    auto *f = form(settings, "Setup");
    name = new QLineEdit;
    name->setObjectName("projectName");
    f->addRow("Experiment", name);
    wavelength = real(f, "Wavelength (µm)", "wavelength", 1e-8, 1000);
    bgN = real(f, "Background n", "backgroundN", 1e-8, 100);
    bgK = real(f, "Background k", "backgroundK", 0, 100);
    kx = real(f, "kx / k0", "kx", -5, 5);
    ky = real(f, "ky / k0", "ky", -5, 5);
    na = real(f, "Imaging NA", "na", .00001, 5);
    pol = combo(f, "Incident polarization", "polarization", {"x", "y"});
    f->addRow(new QLabel("<small>Plane wave travels toward +Z. n,k are constant at this wavelength.<br>NA is "
                         "retained for future imaging; this run solves one incident wave.</small>"));
    QStringList labels{"X", "Y", "Z"};
    for (int a = 0; a < 3; ++a)
    {
        auto *group = new QGroupBox(labels[a] + " domain");
        auto *af = new QFormLayout(group);
        length[a] = real(af, "Physical length (µm)", "length" + labels[a], 1e-8, 1e5);
        boundary[a] = combo(af, "Both faces", "boundary" + labels[a], {"periodic", "pml", "pec"});
        pml[a] = real(af, "PML padding / face (µm)", "pml" + labels[a], 1e-8, 1e4);
        f->addRow(group);
    }
    f->addRow(new QLabel("<small>Domain is centered at the origin. PML lies outside physical "
                         "bounds.<br>Prototype solver: periodic X/Y, PML Z, lossless background.</small>"));
    f = form(settings, "Geometry");
    shapes = new QListWidget;
    shapes->setObjectName("shapes");
    f->addRow(shapes);
    auto *buttons = new QHBoxLayout;
    auto *add = new QPushButton("Add");
    auto *duplicate = new QPushButton("Duplicate");
    auto *remove = new QPushButton("Remove");
    auto *up = new QPushButton("↑");
    auto *down = new QPushButton("↓");
    for (auto *b : {add, duplicate, remove, up, down})
        buttons->addWidget(b);
    f->addRow(buttons);
    connect(add, &QPushButton::clicked, this, &Window::addShape);
    connect(duplicate, &QPushButton::clicked, this,
            [this]
            {
                int i = shapes->currentRow();
                if (i < 0)
                    return;
                auto s = project.shapes[i];
                s.name += " copy";
                project.shapes.insert(i + 1, s);
                dirty = true;
                sync();
                shapes->setCurrentRow(i + 1);
            });
    connect(remove, &QPushButton::clicked, this,
            [this]
            {
                int i = shapes->currentRow();
                if (i >= 0)
                {
                    project.shapes.removeAt(i);
                    dirty = true;
                    sync();
                }
            });
    auto reorder = [this](int d)
    {
        int i = shapes->currentRow(), j = i + d;
        if (i < 0 || j < 0 || j >= project.shapes.size())
            return;
        project.shapes.swapItemsAt(i, j);
        dirty = true;
        sync();
        shapes->setCurrentRow(j);
    };
    connect(up, &QPushButton::clicked, this, [reorder] { reorder(-1); });
    connect(down, &QPushButton::clicked, this, [reorder] { reorder(1); });
    shapeName = new QLineEdit;
    f->addRow("Name", shapeName);
    shapeKind = combo(f, "Primitive", "shapeKind", {"box", "ellipsoid", "cylinder-z"});
    for (int a = 0; a < 3; ++a)
    {
        center[a] = real(f, labels[a] + " center (µm)", "center" + labels[a]);
        extent[a] = real(f, labels[a] + " size (µm)", "size" + labels[a], 1e-8, 1e5);
    }
    shapeN = real(f, "Material n", "shapeN", 1e-8, 100);
    shapeK = real(f, "Material k", "shapeK", 0, 100);
    f->addRow(new QLabel("<small>Later objects override earlier ones where they overlap.<br>Cylinder axis is "
                         "Z; X/Y sizes are full ellipse diameters.</small>"));
    connect(shapes, &QListWidget::currentRowChanged, this, [this] { selectShape(); });
    f = form(settings, "Grid");
    autoSnap = new QCheckBox("Snap to geometry bounding faces");
    autoSnap->setObjectName("snapGeometry");
    f->addRow(autoSnap);
    f->addRow(new QLabel("<small>Coordinates are exact anchors, not a rounding tolerance.<br>Intervals are "
                         "subdivided uniformly to meet each maximum step.<br>This is a tensor grid, not "
                         "local AMR or conformal meshing.</small>"));
    for (int a = 0; a < 3; ++a)
    {
        step[a] = real(f, labels[a] + " max cell size (µm)", "step" + labels[a], 1e-8, 1e5);
        snaps[a] = new QPlainTextEdit;
        snaps[a]->setObjectName("snaps" + labels[a]);
        snaps[a]->setPlaceholderText("e.g. -0.15, 0, 0.15");
        snaps[a]->setMaximumHeight(85);
        f->addRow(labels[a] + " exact snap points", snaps[a]);
    }
    auto *inspect = new QPushButton("Inspect / export exact mesh…");
    f->addRow(inspect);
    connect(inspect, &QPushButton::clicked, this, &Window::meshDialog);
    f = form(settings, "Run");
    method = combo(f, "Linear solver", "method", {"direct", "gmres", "bcgs", "tfqmr"});
    operatorType = combo(f, "Operator storage", "operatorType", {"auto", "matrix-free", "assembled"});
    formulation = combo(f, "Equation", "formulation", {"continuity", "curl-curl"});
    preconditioner = combo(f, "Preconditioner", "preconditioner",
                           {"backend-default", "jacobi", "none", "ilu", "shifted-amg", "sweeping"});
    shiftStrength = real(f, "Artificial loss shift", "shiftStrength", .01, 5, 3);
    shiftStrength->setValue(.5);
    shiftStrength->setToolTip("Dimensionless added absorption used only by shifted AMG or the two-plane sweeping "
                              "approximation. The physical Maxwell operator and reported residual are unchanged.");
    shiftStrength->setEnabled(false);
    connect(preconditioner, &QComboBox::currentTextChanged, shiftStrength,
            [this](const QString &value) { shiftStrength->setEnabled(value == "shifted-amg" || value == "sweeping"); });
    restart = integer(f, "GMRES restart", "restart", 5, 500);
    pmlOrder = integer(f, "PML polynomial order", "pmlOrder", 2, 6);
    pmlReflection = real(f, "PML target reflection (0 = legacy)", "pmlReflection", 0, .5, 12);
    f->addRow(new QLabel(
        "<small>Auto: LU uses a sparse matrix; iterative solves use matrix-free stencils.<br>Continuity uses "
        "Shin’s source-corrected equation. ILU assembles a sparse preconditioner. Shifted AMG adds "
        "artificial loss only to its AMG hierarchy and uses FGMRES. Sweeping uses serial two-plane "
        "absorbing-layer Schur approximations and currently requires one MPI rank.<br>TFQMR/BiCGStab use fixed vector "
        "storage; GMRES storage grows with restart.</small>"));
    tol = real(f, "Relative tolerance", "tolerance", 1e-12, .1, 12);
    iterations = integer(f, "Iteration limit", "iterations", 1, 1000000);
    threads = integer(f, "CPU threads", "threads", 1, 256);
    ranks = integer(f, "MPI ranks (HPC)", "ranks", 1, 4096);
    memory = real(f, "Memory budget (GiB)", "memory", .05, 100000);
    walltime = integer(f, "Local time limit (s)", "walltime", 1, 86400);
    walltime->setValue(180);
    saveFields = new QCheckBox("Save all six complex field components in standalone/HPC results");
    saveFields->setToolTip("Local GUI runs always collect fields so you can inspect them. This option controls "
                           "whether standalone solver runs write fields into their result JSON.");
    f->addRow(saveFields);
    worker = new QLineEdit(QCoreApplication::applicationDirPath() + "/../mvz-fdfd3d");
    if (!QFileInfo::exists(worker->text()))
        worker->setText(QCoreApplication::applicationDirPath() + "/mvz-fdfd3d");
    worker->setObjectName("solverWorker");
    f->addRow("3D worker executable", worker);
    auto *browse = new QPushButton("Locate worker…");
    f->addRow(browse);
    connect(browse, &QPushButton::clicked, this,
            [this]
            {
                auto p = QFileDialog::getOpenFileName(this, "Solver executable");
                if (!p.isEmpty())
                    worker->setText(p);
            });
    f->addRow(
        new QLabel("<small>Worker paths stay local; exported configs are portable.<br>Local runs require one "
                   "MPI rank. Direct LU for small tests; matrix-free iterative solves for larger "
                   "grids.<br>Memory figure is a "
                   "conservative estimate, not an OS memory limit.</small>"));
    auto *pg = new QGroupBox("Optional legacy 2D cross-section test");
    auto *pf = new QFormLayout(pg);
    previewZ = real(pf, "Slice Z (µm)", "previewZ");
    previewNx = integer(pf, "Uniform Nx", "previewNx", 3, 4096);
    previewNy = integer(pf, "Uniform Ny", "previewNy", 3, 4096);
    modeCount = integer(pf, "Modes", "modeCount", 1, 500);
    targetReal = real(pf, "Target kz/k0 real", "targetReal");
    targetImag = real(pf, "Target kz/k0 imaginary", "targetImag");
    modeWorker = new QLineEdit;
    modeWorker->setPlaceholderText("Optional c2em-mode-studio executable");
    pf->addRow("Legacy worker", modeWorker);
    auto *locateMode = new QPushButton("Locate legacy worker…");
    pf->addRow(locateMode);
    connect(locateMode, &QPushButton::clicked, this,
            [this]
            {
                auto path = QFileDialog::getOpenFileName(this, "c2em mode worker");
                if (!path.isEmpty())
                    modeWorker->setText(path);
            });
    previewButton = new QPushButton("Run uniform 2D mode test");
    pf->addRow(previewButton);
    pf->addRow(new QLabel("<small>This test uses its own uniform grid and ignores the 3D snap grid.<br>It is "
                          "an extruded cross-section eigenproblem, not 3D scattering.</small>"));
    f->addRow(pg);
    connect(previewButton, &QPushButton::clicked, this, [this] { run(true); });
    auto *right = new QWidget;
    auto *rv = new QVBoxLayout(right);
    split->addWidget(right);
    split->setStretchFactor(1, 1);
    auto *views = new QHBoxLayout;
    plane = new QComboBox;
    plane->addItems({"XY", "XZ", "YZ"});
    slice = new QDoubleSpinBox;
    slice->setDecimals(8);
    slice->setRange(-1e6, 1e6);
    slice->setSingleStep(.01);
    showGrid = new QCheckBox("Show grid");
    showGrid->setObjectName("showGrid");
    showGrid->setChecked(true);
    auto *geometry = new QPushButton("Geometry");
    views->addWidget(plane);
    views->addWidget(new QLabel("Slice (µm)"));
    views->addWidget(slice);
    views->addWidget(showGrid);
    views->addStretch();
    views->addWidget(geometry);
    rv->addLayout(views);
    resultBar = new QWidget;
    auto *bar = new QHBoxLayout(resultBar);
    bar->setContentsMargins(0, 0, 0, 0);
    fieldDisplay = new QComboBox;
    fieldDisplay->setObjectName("fieldDisplay");
    fieldDisplay->addItems({"Scalar slice", "E vectors", "H vectors", "Power flow"});
    bar->addWidget(fieldDisplay);
    component = new QComboBox;
    component->addItems({"Ex", "Ey", "Ez", "Hx", "Hy", "Hz"});
    representation = new QComboBox;
    representation->addItems({"Magnitude", "Real", "Imaginary", "Phase"});
    quantity = new QComboBox;
    quantity->addItems({"total", "scattered"});
    mode = new QComboBox;
    branch = new QComboBox;
    branch->addItems({"+kz", "-kz"});
    for (auto *w : {component, representation, quantity, mode, branch})
        bar->addWidget(w);
    bar->addStretch();
    rv->addWidget(resultBar);
    resultBar->hide();
    canvases = new QStackedWidget;
    view = new View;
    modalCanvas = new legacy::Canvas;
    modalCanvas->setEditable(false);
    canvases->addWidget(view);
    canvases->addWidget(modalCanvas);
    auto *cameraBar = new QWidget;
    auto *cameraLayout = new QHBoxLayout(cameraBar);
    cameraLayout->setContentsMargins(0, 0, 0, 0);
    auto *viewMode = new QComboBox;
    viewMode->setObjectName("viewMode");
    viewMode->addItems({"3D view", "2D sections"});
    auto *opacity = new QSlider(Qt::Horizontal);
    opacity->setObjectName("geometryOpacity");
    opacity->setRange(0, 100);
    opacity->setValue(45);
    opacity->setMaximumWidth(130);
    auto *resetCamera = new QPushButton("Reset camera");
    cameraLayout->addWidget(viewMode);
    cameraLayout->addWidget(new QLabel("Geometry opacity"));
    cameraLayout->addWidget(opacity);
    cameraLayout->addStretch();
    cameraLayout->addWidget(resetCamera);
    rv->addWidget(cameraBar);
    connect(viewMode, &QComboBox::currentIndexChanged, this,
            [this, opacity, resetCamera](int index)
            {
                view->threeDimensional = index == 0;
                opacity->setEnabled(index == 0);
                resetCamera->setEnabled(index == 0);
                view->update();
            });
    connect(opacity, &QSlider::valueChanged, this,
            [this](int value)
            {
                view->opacity = value / 100.0;
                view->update();
            });
    connect(resetCamera, &QPushButton::clicked, view, &View::resetCamera);
    connect(canvases, &QStackedWidget::currentChanged, cameraBar,
            [cameraBar](int index) { cameraBar->setVisible(index == 0); });
    vectorBar = new QWidget;
    auto *vl = new QHBoxLayout(vectorBar);
    vl->setContentsMargins(0, 0, 0, 0);
    vectorRegion = new QComboBox;
    vectorRegion->setObjectName("vectorRegion");
    vectorRegion->addItems({"Slice arrows", "Volume arrows"});
    vectorDensity = new QSlider(Qt::Horizontal);
    vectorDensity->setObjectName("vectorDensity");
    vectorDensity->setRange(6, 16);
    vectorDensity->setValue(12);
    vectorDensity->setMaximumWidth(90);
    equalArrows = new QCheckBox("Equal lengths");
    equalArrows->setObjectName("equalArrows");
    phaseAngle = new QSlider(Qt::Horizontal);
    phaseAngle->setObjectName("vectorPhase");
    phaseAngle->setRange(0, 359);
    phaseAngle->setMaximumWidth(130);
    phaseLabel = new QLabel("0°");
    phaseLabel->setMinimumWidth(35);
    animatePhase = new QPushButton("▶ Phase");
    animatePhase->setCheckable(true);
    animatePhase->setObjectName("animatePhase");
    vl->addWidget(vectorRegion);
    vl->addWidget(new QLabel("Density"));
    vl->addWidget(vectorDensity);
    vl->addWidget(equalArrows);
    vl->addWidget(animatePhase);
    vl->addWidget(phaseAngle);
    vl->addWidget(phaseLabel);
    vl->addStretch();
    rv->addWidget(vectorBar);
    vectorBar->hide();
    vectorRegion->setToolTip(
        "3D volume arrows, or a section at the selected coordinate. 2D view always uses a section.");
    fieldDisplay->setToolTip("E/H arrows show Re(F exp(-iφ)); color is phasor magnitude. Power flow is ½ "
                             "Re(E × conj(H)). Components are interpolated to common positions.");
    connect(fieldDisplay, &QComboBox::currentIndexChanged, this, [this] { updateField(); });
    connect(vectorRegion, &QComboBox::currentIndexChanged, this, [this] { updateField(); });
    connect(equalArrows, &QCheckBox::toggled, this, [this] { updateField(); });
    connect(vectorDensity, &QSlider::valueChanged, this, [this] { updateField(); });
    connect(phaseAngle, &QSlider::valueChanged, this,
            [this](int value)
            {
                view->vectorPhase = value;
                phaseLabel->setText(QString::number(value) + "°");
                view->update();
            });
    phaseTimer.setInterval(50);
    connect(&phaseTimer, &QTimer::timeout, this,
            [this]
            {
                if (isVisible() && !busy())
                    phaseAngle->setValue((phaseAngle->value() + 6) % 360);
            });
    connect(animatePhase, &QPushButton::toggled, this,
            [this](bool enabled)
            {
                if (enabled)
                    phaseTimer.start();
                else
                    phaseTimer.stop();
                animatePhase->setText(enabled ? "Ⅱ Phase" : "▶ Phase");
            });
    rv->addWidget(canvases, 1);
    fieldInfo = new QLabel("Geometry preview · exact snap planes shown in orange");
    fieldInfo->setWordWrap(true);
    rv->addWidget(fieldInfo);
    summary = new QLabel;
    summary->setWordWrap(true);
    rv->addWidget(summary);
    notice = new QLabel;
    notice->setWordWrap(true);
    rv->addWidget(notice);
    hover = new QLabel;
    hover->setWordWrap(true);
    rv->addWidget(hover);
    log = new QPlainTextEdit;
    log->setReadOnly(true);
    log->setMaximumBlockCount(3000);
    log->setMaximumHeight(150);
    log->setPlaceholderText("Solver progress and diagnostics will appear here.");
    rv->addWidget(log);
    connect(view, &View::inspected, hover, &QLabel::setText);
    connect(modalCanvas, &legacy::Canvas::inspected, hover, &QLabel::setText);
    connect(view, &View::shapeSelected, shapes, qOverload<int>(&QListWidget::setCurrentRow));
    connect(geometry, &QPushButton::clicked, this,
            [this]
            {
                view->clearField();
                view->project = project;
                view->mesh = makeMesh(project);
                resultBar->hide();
                vectorBar->hide();
                animatePhase->setChecked(false);
                view->vectorFamily = -1;
                canvases->setCurrentIndex(0);
                fieldInfo->setText("Editable geometry preview");
                view->update();
            });
    for (auto *c : {plane, component, representation, quantity, mode, branch})
        connect(c, &QComboBox::currentIndexChanged, this, [this] { updateField(); });
    connect(slice, qOverload<double>(&QDoubleSpinBox::valueChanged), this, [this] { updateField(); });
    connect(showGrid, &QCheckBox::toggled, this, [this] { updateField(); });
    for (auto *s : settings->findChildren<QDoubleSpinBox *>())
        connect(s, qOverload<double>(&QDoubleSpinBox::valueChanged), this,
                [this, s]
                {
                    if (std::find(center.begin(), center.end(), s) != center.end() ||
                        std::find(extent.begin(), extent.end(), s) != extent.end() || s == shapeN ||
                        s == shapeK)
                        shapeChanged();
                    else
                        changed();
                });
    for (auto *s : settings->findChildren<QSpinBox *>())
        connect(s, qOverload<int>(&QSpinBox::valueChanged), this, [this] { changed(); });
    for (auto *c : settings->findChildren<QComboBox *>())
        connect(c, &QComboBox::currentIndexChanged, this,
                [this, c]
                {
                    if (c == shapeKind)
                        shapeChanged();
                    else
                        changed();
                });
    for (auto *c : settings->findChildren<QCheckBox *>())
        connect(c, &QCheckBox::toggled, this, [this] { changed(); });
    for (auto *s : snaps)
        connect(s, &QPlainTextEdit::textChanged, this, [this] { changed(); });
    connect(name, &QLineEdit::editingFinished, this, [this] { changed(); });
    connect(shapeName, &QLineEdit::editingFinished, this, [this] { shapeChanged(); });
    setStyleSheet(
        "QMainWindow{background:#eef2f6;} QTabWidget::pane{border:1px solid #ccd7e0;} "
        "QGroupBox{font-weight:600;margin-top:12px;padding-top:10px;} QPushButton{padding:6px 10px;} "
        "QPushButton#run3d{background:#167d70;color:white;border-radius:5px;font-weight:600;} "
        "QPlainTextEdit,QLineEdit,QDoubleSpinBox,QSpinBox,QComboBox{padding:3px;} QLabel{color:#263b4a;}");
}
Project Window::collect() const
{
    Project p = project;
    p.name = name->text();
    p.wavelength = wavelength->value();
    p.backgroundN = bgN->value();
    p.backgroundK = bgK->value();
    p.kx = kx->value();
    p.ky = ky->value();
    p.na = na->value();
    p.polarization = pol->currentText();
    p.snapGeometry = autoSnap->isChecked();
    for (int a = 0; a < 3; ++a)
    {
        p.axes[a].length = length[a]->value();
        p.axes[a].maxStep = step[a]->value();
        p.axes[a].boundary = boundary[a]->currentText();
        p.axes[a].pml = pml[a]->value();
        p.axes[a].snaps = parseSnaps(snaps[a]->toPlainText());
    }
    p.method = method->currentText();
    p.operatorType = operatorType->currentText();
    p.formulation = formulation->currentText();
    p.preconditioner = preconditioner->currentText();
    p.restart = restart->value();
    p.pmlOrder = pmlOrder->value();
    p.pmlReflection = pmlReflection->value();
    p.shiftStrength = shiftStrength->value();
    p.tolerance = tol->value();
    p.iterations = iterations->value();
    p.threads = threads->value();
    p.ranks = ranks->value();
    p.memoryGiB = memory->value();
    p.saveFields = saveFields->isChecked();
    p.previewZ = previewZ->value();
    p.previewNx = previewNx->value();
    p.previewNy = previewNy->value();
    p.modes = modeCount->value();
    p.targetReal = targetReal->value();
    p.targetImag = targetImag->value();
    p.validate();
    return p;
}
void Window::sync()
{
    syncing = true;
    name->setText(project.name);
    wavelength->setValue(project.wavelength);
    bgN->setValue(project.backgroundN);
    bgK->setValue(project.backgroundK);
    kx->setValue(project.kx);
    ky->setValue(project.ky);
    na->setValue(project.na);
    pol->setCurrentText(project.polarization);
    autoSnap->setChecked(project.snapGeometry);
    for (int a = 0; a < 3; ++a)
    {
        length[a]->setValue(project.axes[a].length);
        step[a]->setValue(project.axes[a].maxStep);
        pml[a]->setValue(project.axes[a].pml);
        boundary[a]->setCurrentText(project.axes[a].boundary);
        snaps[a]->setPlainText(snapText(project.axes[a].snaps));
    }
    method->setCurrentText(project.method);
    operatorType->setCurrentText(project.operatorType);
    formulation->setCurrentText(project.formulation);
    preconditioner->setCurrentText(project.preconditioner);
    restart->setValue(project.restart);
    pmlOrder->setValue(project.pmlOrder);
    pmlReflection->setValue(project.pmlReflection);
    shiftStrength->setValue(project.shiftStrength);
    shiftStrength->setEnabled(project.preconditioner == "shifted-amg" || project.preconditioner == "sweeping");
    tol->setValue(project.tolerance);
    iterations->setValue(project.iterations);
    threads->setValue(project.threads);
    ranks->setValue(project.ranks);
    memory->setValue(project.memoryGiB);
    saveFields->setChecked(project.saveFields);
    previewZ->setValue(project.previewZ);
    previewNx->setValue(project.previewNx);
    previewNy->setValue(project.previewNy);
    modeCount->setValue(project.modes);
    targetReal->setValue(project.targetReal);
    targetImag->setValue(project.targetImag);
    shapes->clear();
    for (const auto &s : project.shapes)
        shapes->addItem(s.name);
    shapes->setCurrentRow(project.shapes.isEmpty() ? -1 : 0);
    syncing = false;
    selectShape();
    result = {};
    modalResults.reset();
    view->clearField();
    resultBar->hide();
    vectorBar->hide();
    animatePhase->setChecked(false);
    refresh();
}
void Window::changed()
{
    if (syncing)
        return;
    dirty = true;
    try
    {
        project = collect();
        result = {};
        modalResults.reset();
        view->clearField();
        resultBar->hide();
        vectorBar->hide();
        animatePhase->setChecked(false);
        refresh();
    }
    catch (const std::exception &e)
    {
        error(e.what());
        runButton->setEnabled(false);
        previewButton->setEnabled(false);
    }
}
void Window::shapeChanged()
{
    if (syncing)
        return;
    int i = shapes->currentRow();
    if (i < 0)
        return;
    auto &s = project.shapes[i];
    s.name = shapeName->text();
    s.kind = shapeKind->currentText();
    s.n = shapeN->value();
    s.k = shapeK->value();
    for (int a = 0; a < 3; ++a)
    {
        s.center[a] = center[a]->value();
        s.size[a] = extent[a]->value();
    }
    shapes->item(i)->setText(s.name);
    changed();
}
void Window::selectShape()
{
    syncing = true;
    int i = shapes->currentRow();
    bool enabled = i >= 0;
    shapeName->setEnabled(enabled);
    shapeKind->setEnabled(enabled);
    shapeN->setEnabled(enabled);
    shapeK->setEnabled(enabled);
    for (int a = 0; a < 3; ++a)
    {
        center[a]->setEnabled(enabled);
        extent[a]->setEnabled(enabled);
    }
    if (enabled)
    {
        auto &s = project.shapes[i];
        shapeName->setText(s.name);
        shapeKind->setCurrentText(s.kind);
        shapeN->setValue(s.n);
        shapeK->setValue(s.k);
        for (int a = 0; a < 3; ++a)
        {
            center[a]->setValue(s.center[a]);
            extent[a]->setValue(s.size[a]);
        }
    }
    syncing = false;
    view->selected = i;
    view->update();
}
void Window::refresh()
{
    try
    {
        auto mesh = makeMesh(project);
        view->project = project;
        view->mesh = mesh;
        view->plane = plane->currentIndex();
        view->position = slice->value();
        view->grid = showGrid->isChecked();
        view->update();
        canvases->setCurrentIndex(0);
        double gib = double(mesh.cells) * 3 * 16 / 1073741824.;
        bool mf = project.operatorType == "matrix-free" ||
                  (project.operatorType == "auto" && project.method != "direct");
        int workspace = (project.method == "gmres" ? project.restart + 8 : 16) + 12 +
                        ((!mf || project.preconditioner == "ilu" || project.preconditioner == "shifted-amg") ? 100 : 0);
        summary->setText(QString("%1 × %2 × %3 cells · %4 total\nOne complex-double E vector: %5 GiB · rough "
                                 "solver estimate: %6 GiB")
                             .arg(mesh.nodes[0].size() - 1)
                             .arg(mesh.nodes[1].size() - 1)
                             .arg(mesh.nodes[2].size() - 1)
                             .arg(mesh.cells)
                             .arg(gib, 0, 'g', 3)
                             .arg(gib * workspace, 0, 'g', 3));
        notice->setText("Mesh valid. Coordinates include PML padding. Large grid overlays are decimated for "
                        "display only.");
        notice->setStyleSheet("color:#267061");
        runButton->setEnabled(!busy());
        previewButton->setEnabled(!busy());
        setWindowTitle("mvz · " + project.name + (dirty ? " *" : ""));
    }
    catch (const std::exception &e)
    {
        error(e.what());
        runButton->setEnabled(false);
        previewButton->setEnabled(false);
    }
}
void Window::addShape()
{
    Shape s;
    s.name = QString("Object %1").arg(project.shapes.size() + 1);
    for (int a = 0; a < 3; ++a)
        s.size[a] = std::min(.2, project.axes[a].length / 2);
    project.shapes << s;
    dirty = true;
    sync();
    shapes->setCurrentRow(project.shapes.size() - 1);
}
void Window::error(const QString &text)
{
    notice->setText(text);
    notice->setStyleSheet("color:#a83f38");
    statusBar()->showMessage(text);
}
bool Window::savePath(const QString &path)
{
    try
    {
        project = collect();
        makeMesh(project);
        writeObject(path, project.json());
        filename = path;
        dirty = false;
        refresh();
        return true;
    }
    catch (const std::exception &e)
    {
        error(e.what());
        return false;
    }
}
bool Window::loadPath(const QString &path)
{
    if (busy())
        return false;
    try
    {
        auto p = Project::parse(readObject(path));
        makeMesh(p);
        project = p;
        filename = path;
        dirty = false;
        sync();
        return true;
    }
    catch (const std::exception &e)
    {
        error(e.what());
        return false;
    }
}
void Window::save(bool choose)
{
    if (busy())
        return;
    auto path = filename;
    if (choose || path.isEmpty())
        path = QFileDialog::getSaveFileName(this, "Save experiment", filename, "JSON (*.json)");
    if (!path.isEmpty())
        savePath(path);
}
bool Window::maybeSave()
{
    if (!dirty)
        return true;
    auto a = QMessageBox::question(this, "Unsaved experiment", "Save changes before continuing?",
                                   QMessageBox::Save | QMessageBox::Discard | QMessageBox::Cancel);
    if (a == QMessageBox::Cancel)
        return false;
    if (a == QMessageBox::Save)
    {
        save(false);
        return !dirty;
    }
    return true;
}
void Window::newProject()
{
    if (busy() || !maybeSave())
        return;
    project = Project{};
    dirty = false;
    filename.clear();
    sync();
}
void Window::closeEvent(QCloseEvent *e)
{
    if (busy())
    {
        if (QMessageBox::question(this, "Running job", "Cancel the running job and close?") ==
            QMessageBox::Yes)
        {
            cancel();
            process.waitForFinished(3000);
        }
        else
        {
            e->ignore();
            return;
        }
    }
    if (maybeSave())
        e->accept();
    else
        e->ignore();
}
void Window::setBusy(bool value)
{
    settings->setEnabled(!value);
    runButton->setEnabled(!value);
    previewButton->setEnabled(!value);
    cancelButton->setEnabled(value);
}
void Window::run(bool preview)
{
    if (busy())
        return;
    try
    {
        project = collect();
        auto mesh = makeMesh(project);
        if (!preview && project.ranks != 1)
            throw std::runtime_error(
                "Use one MPI rank for laptop runs; export an HPC job for multiple ranks.");
        QString exe = preview ? modeWorker->text() : worker->text();
        if (!QFileInfo(exe).isExecutable())
            throw std::runtime_error("Select an executable solver worker on the Run tab.");
        job = std::make_unique<QTemporaryDir>();
        if (!job->isValid())
            throw std::runtime_error("Could not create job directory.");
        // Interactive runs keep fields available for the viewer even when the
        // standalone/HPC result export option is disabled in the project.
        Project runProject = project;
        if (!preview)
            runProject.saveFields = true;
        writeObject(job->filePath("project.json"), preview ? legacyPreview(project) : runProject.json());
        previewRun = preview;
        cancelled = false;
        result = {};
        modalResults.reset();
        view->clearField();
        resultBar->hide();
        log->clear();
        log->appendPlainText(preview ? "Uniform 2D eigenmode test. 3D snap grid is not used."
                                     : "3D driven Maxwell test on the exact generated mesh.");
        process.setProgram(exe);
        process.setArguments({"--solve", job->filePath("project.json"), job->filePath("results.json")});
        auto env = QProcessEnvironment::systemEnvironment();
        env.insert("OMP_NUM_THREADS", QString::number(project.threads));
        env.insert("OPENBLAS_NUM_THREADS", QString::number(project.threads));
        process.setProcessEnvironment(env);
        setBusy(true);
        clock.start();
        elapsedTick.start();
        timeout.start(walltime->value() * 1000);
        process.start();
    }
    catch (const std::exception &e)
    {
        error(e.what());
    }
}
void Window::cancel()
{
    cancelled = true;
    timeout.stop();
    if (busy())
        process.kill();
}
void Window::finish(int code, QProcess::ExitStatus status)
{
    timeout.stop();
    elapsedTick.stop();
    setBusy(false);
    if (cancelled)
    {
        error("Run cancelled. No result accepted.");
        emit jobFinished(false);
        return;
    }
    if (status != QProcess::NormalExit)
    {
        error("Solver crashed. Inspect the log.");
        emit jobFinished(false);
        return;
    }
    auto path = job->filePath("results.json");
    if (!QFileInfo::exists(path))
    {
        error(QString("Worker exited %1 without results. Inspect the log.").arg(code));
        emit jobFinished(false);
        return;
    }
    try
    {
        openResults(path);
        bool ok = result["status"] == "converged" && code == 0;
        if (!ok)
            error("Solve did not converge; diagnostic results retained. No converged-field claim.");
        emit jobFinished(ok);
    }
    catch (const std::exception &e)
    {
        error(e.what());
        emit jobFinished(false);
    }
}
void Window::openResults(const QString &path)
{
    auto r = readObject(path);
    if (r["format"] == "c2em-mode-results")
    {
        modalResults = std::make_unique<legacy::Results>(legacy::Results::fromJson(r));
        result = r;
        mode->clear();
        for (int i = 0; i < modalResults->modes.size(); ++i)
            mode->addItem(QString("Mode %1").arg(i + 1));
        mode->show();
        branch->show();
        quantity->hide();
        modalCanvas->setProject(modalResults->project);
        canvases->setCurrentIndex(1);
        fieldInfo->setText("Legacy 2D result snapshot · uniform grid · Z0 H units · " +
                           modalResults->message);
    }
    else
    {
        validateFields(r);
        result = r;
        modalResults.reset();
        mode->hide();
        branch->hide();
        quantity->show();
        view->project = Project::parse(r["project"].toObject());
        view->mesh = makeMesh(view->project);
        view->setVectorFields(r["status"] == "converged" ? r["fields"].toArray() : QJsonArray{},
                              view->project);
        summary->setText(
            QString(
                "Saved result mesh: %1 × %2 × %3 · %4 cells. Setup panel may contain a different experiment.")
                .arg(view->mesh.nodes[0].size() - 1)
                .arg(view->mesh.nodes[1].size() - 1)
                .arg(view->mesh.nodes[2].size() - 1)
                .arg(view->mesh.cells));
        canvases->setCurrentIndex(0);
        fieldInfo->setText(QString("Result snapshot · %1 · residual %2 · %3 iterations · %4 s")
                               .arg(r["status"].toString())
                               .arg(r["relative_residual"].toDouble(), 0, 'g', 4)
                               .arg(r["iterations"].toInt())
                               .arg(r["solve_seconds"].toDouble()));
    }
    resultBar->show();
    updateField();
}
void Window::updateField()
{
    view->plane = plane->currentIndex();
    view->position = slice->value();
    view->grid = showGrid->isChecked();
    bool accepted = !resultBar->isHidden() && !modalResults && result["status"] == "converged" &&
                    !result["fields"].toArray().isEmpty();
    fieldDisplay->setEnabled(accepted);
    view->vectorFamily = accepted ? fieldDisplay->currentIndex() - 1 : -1;
    bool vectors = view->vectorFamily >= 0;
    vectorBar->setVisible(vectors);
    component->setEnabled(!vectors);
    representation->setEnabled(!vectors);
    view->vectorVolume = vectorRegion->currentIndex() == 1;
    view->vectorDensity = vectorDensity->value();
    view->equalArrows = equalArrows->isChecked();
    bool phaseEnabled = vectors && view->vectorFamily != 2;
    phaseAngle->setEnabled(phaseEnabled);
    animatePhase->setEnabled(phaseEnabled);
    if (!phaseEnabled)
        animatePhase->setChecked(false);
    if (modalResults)
    {
        int i = mode->currentIndex(), b = branch->currentIndex(), c = component->currentIndex();
        if (i >= 0 && i < modalResults->modes.size())
        {
            auto &m = modalResults->modes[i];
            auto &br = m.branches[b];
            if (br.valid())
            {
                modalCanvas->setField(br.fields[c], c, representation->currentIndex(), true);
            }
            else
            {
                modalCanvas->clearField();
                fieldInfo->setText("This mode branch has no validated reconstructed fields: " + br.status);
            }
        }
    }
    else if (!resultBar->isHidden() && !result.isEmpty() && result["format"] == "mvz-results")
    {
        auto fields = result["fields"].toArray();
        view->field = {};
        if (result["status"] == "converged")
            for (auto v : fields)
                if (v.toObject()["component"] == component->currentText())
                    view->field = v.toObject();
        view->representation = representation->currentText();
        view->quantity = quantity->currentText();
        if (!view->field.isEmpty() && view->vectorFamily < 0)
        {
            int axis = plane->currentIndex() == 0 ? 2 : plane->currentIndex() == 1 ? 1 : 0;
            auto coords = view->field["coordinates_um"].toArray()[axis].toArray();
            double nearest = coords[0].toDouble();
            for (auto x : coords)
                if (std::abs(x.toDouble() - slice->value()) < std::abs(nearest - slice->value()))
                    nearest = x.toDouble();
            view->position = nearest;
        }
    }
    view->update();
}
void Window::meshDialog()
{
    try
    {
        auto p = collect();
        auto mesh = makeMesh(p);
        QDialog d(this);
        d.setWindowTitle("Exact mesh coordinates · µm");
        d.resize(720, 550);
        auto *l = new QVBoxLayout(&d);
        auto *t = new QTabWidget;
        l->addWidget(t);
        for (int a = 0; a < 3; ++a)
        {
            auto *text = new QPlainTextEdit;
            text->setReadOnly(true);
            QStringList lines;
            for (int i = 0; i < std::min(qsizetype(3000), mesh.nodes[a].size()); ++i)
                lines << QString::number(i) + "\t" + QString::number(mesh.nodes[a][i], 'g', 17);
            if (mesh.nodes[a].size() > 3000)
                lines << "Display truncated; export contains all coordinates.";
            text->setPlainText(lines.join('\n'));
            t->addTab(text,
                      QString("%1 · %2 nodes").arg(QStringList{"X", "Y", "Z"}[a]).arg(mesh.nodes[a].size()));
        }
        auto *exportButton = new QPushButton("Export full mesh JSON…");
        l->addWidget(exportButton);
        connect(exportButton, &QPushButton::clicked, &d,
                [&, mesh, p]
                {
                    auto path = QFileDialog::getSaveFileName(&d, "Export mesh", {}, "JSON (*.json)");
                    if (!path.isEmpty())
                        try
                        {
                            writeObject(path, {{"format", "mvz-mesh"},
                                               {"version", 1},
                                               {"project", p.json()},
                                               {"mesh", mesh.json()}});
                        }
                        catch (const std::exception &e)
                        {
                            QMessageBox::warning(&d, "Export failed", e.what());
                        }
                });
        d.exec();
    }
    catch (const std::exception &e)
    {
        error(e.what());
    }
}
void Window::exportHpc()
{
    if (busy())
        return;
    try
    {
        auto p = collect();
        makeMesh(p);
        auto parent = QFileDialog::getExistingDirectory(this, "Choose parent folder for portable HPC job");
        if (parent.isEmpty())
            return;
        QString dir = parent + "/mvz-job-" + QDateTime::currentDateTime().toString("yyyyMMdd-HHmmss-zzz");
        exportHpcBundle(p, dir);
        notice->setText("Exported " + dir + ". Run sh run.sh inside your allocation; no job was submitted.");
        notice->setStyleSheet("color:#267061");
    }
    catch (const std::exception &e)
    {
        error(e.what());
    }
}
} // namespace mvz::studio
