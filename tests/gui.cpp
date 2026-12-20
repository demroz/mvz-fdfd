#include "window.hpp"
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QJsonArray>
#include <QLineEdit>
#include <QMouseEvent>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QSlider>
#include <QSpinBox>
#include <QTemporaryDir>
#include <QWheelEvent>
#include <QtTest>
#include <numbers>
using namespace mvz::studio;
// Analytic affine fields on independently staggered component grids.
QJsonArray vectorFixture(bool bloch = false)
{
    QJsonArray fields;
    QStringList names{"Ex", "Ey", "Ez", "Hx", "Hy", "Hz"};
    for (int c = 0; c < 6; ++c)
    {
        std::array<std::array<double, 2>, 3> coords;
        QJsonArray axes, data, scattered;
        for (int a = 0; a < 3; ++a)
        {
            bool half = (a == c % 3) != (c >= 3);
            coords[a] = {-.4 + (half ? .1 : 0), .2 + (half ? .1 : 0)};
            axes.append(QJsonArray{coords[a][0], coords[a][1]});
        }
        for (int k = 0; k < 2; ++k)
            for (int j = 0; j < 2; ++j)
                for (int i = 0; i < 2; ++i)
                {
                    double x = coords[0][i], y = coords[1][j], z = coords[2][k];
                    std::array<std::complex<double>, 6> values{{{1 + 2 * x + 3 * y + 4 * z, .3 + x - z},
                                                                {.2 - y, 2 * z},
                                                                {-.1 + z, x + y},
                                                                {0, 0},
                                                                {0, 0},
                                                                {1, 0}}};
                    auto v =
                        bloch ? std::exp(std::complex<double>(0, 2 * std::numbers::pi * .2 * x)) : values[c];
                    data.append(QJsonArray{v.real(), v.imag()});
                    scattered.append(QJsonArray{v.real() * .25, v.imag() * .25});
                }
        fields.append(QJsonObject{{"component", names[c]},
                                  {"shape", QJsonArray{2, 2, 2}},
                                  {"coordinates_um", axes},
                                  {"total", data},
                                  {"scattered", scattered}});
    }
    return fields;
}

class Tests : public QObject
{
    Q_OBJECT
  private slots:
    void vectorInterpolationAndPhysics()
    {
        Project p;
        for (auto &a : p.axes)
            a.length = 1;
        VectorField field;
        QVERIFY(field.load(vectorFixture(), p));
        Point3 point{.03, .04, -.01};
        auto v = field.sample(point, false);
        QVERIFY(std::abs(v.e[0] - std::complex<double>(1.14, .34)) < 1e-12);
        QVERIFY(std::abs(v.e[1] - std::complex<double>(.16, -.02)) < 1e-12);
        QVERIFY(std::abs(v.e[2] - std::complex<double>(-.11, .07)) < 1e-12);
        auto zero = makeGlyph(point, v, 0, 0), quarter = makeGlyph(point, v, 0, 90),
             half = makeGlyph(point, v, 0, 180);
        QVERIFY(std::abs(zero.value[0] - 1.14) < 1e-12);
        QVERIFY(std::abs(quarter.value[0] - .34) < 1e-12);
        QVERIFY(std::abs(half.value[0] + 1.14) < 1e-12);
        QCOMPARE(zero.magnitude, quarter.magnitude);
        auto power = makeGlyph(point, v, 2, 0);
        QVERIFY(std::abs(power.value[0] - .08) < 1e-12);
        QVERIFY(std::abs(power.value[1] + .57) < 1e-12);
        auto scattered = makeGlyph(point, field.sample(point, true), 2, 0);
        QVERIFY(std::abs(scattered.magnitude - power.magnitude / 16) < 1e-12);
        p.kx = .2;
        QVERIFY(field.load(vectorFixture(true), p));
        auto edge = field.sample({.49, 0, 0}, false).e[0];
        auto expected = .525 * std::exp(std::complex<double>(0, 2 * std::numbers::pi * .2 * .3)) +
                        .475 * std::exp(std::complex<double>(0, 2 * std::numbers::pi * .2 * .7));
        QVERIFY(std::abs(edge - expected) < 1e-12);
        auto bad = vectorFixture();
        bad.removeAt(0);
        QVERIFY(!field.load(bad, p));
        QVERIFY(!field.valid());
    }
    void vectorViewControlsAndCache()
    {
        Project p;
        for (auto &a : p.axes)
            a.length = 1;
        View view;
        view.project = p;
        view.mesh = makeMesh(p);
        view.setVectorFields(vectorFixture(), p);
        view.vectorFamily = 0;
        view.resize(800, 600);
        view.show();
        auto glyphs = view.vectorGlyphs();
        QVERIFY(!glyphs.isEmpty());
        auto initial = view.grab().toImage();
        view.vectorPhase = 90;
        QVERIFY(view.grab().toImage() != initial);
        auto phased = view.vectorGlyphs();
        QCOMPARE(phased[0].magnitude, glyphs[0].magnitude);
        view.quantity = "scattered";
        QVERIFY(std::abs(view.vectorGlyphs()[0].magnitude - glyphs[0].magnitude * .25) < 1e-12);
        view.vectorVolume = true;
        QVERIFY(view.vectorGlyphs().size() > glyphs.size());
        view.threeDimensional = false;
        QCOMPARE(view.vectorGlyphs().size(), glyphs.size());
        QVERIFY(!view.grab().isNull());
        view.clearField();
        QVERIFY(view.vectorGlyphs().isEmpty());
    }
    void threeDimensionalView()
    {
        View v;
        v.resize(800, 600);
        v.mesh = makeMesh(v.project);
        v.project.axes[0].snaps = {.07};
        for (const auto &kind : {"ellipsoid", "cylinder-z"})
        {
            Shape shape;
            shape.kind = kind;
            shape.center[0] = kind == QString("ellipsoid") ? .2 : -.2;
            shape.size = {.1, .15, .2};
            v.project.shapes.push_back(shape);
        }
        v.show();
        QTest::qWait(20);
        QVERIFY(v.threeDimensional);
        auto original = v.grab().toImage();
        QTest::mousePress(&v, Qt::LeftButton, Qt::NoModifier, {350, 260});
        QMouseEvent move(QEvent::MouseMove, QPointF(440, 300), QPointF(440, 300), Qt::NoButton,
                         Qt::LeftButton, Qt::NoModifier);
        QApplication::sendEvent(&v, &move);
        QTest::mouseRelease(&v, Qt::LeftButton, Qt::NoModifier, {440, 300});
        QVERIFY(v.grab().toImage() != original);
        v.resetCamera();
        QCOMPARE(v.grab().toImage(), original);
        QWheelEvent wheel(QPointF(400, 300), QPointF(400, 300), QPoint(), QPoint(0, 120), Qt::NoButton,
                          Qt::NoModifier, Qt::NoScrollPhase, false);
        QApplication::sendEvent(&v, &wheel);
        QVERIFY(v.grab().toImage() != original);
        v.resetCamera();
        QSignalSpy picked(&v, &View::shapeSelected);
        QTest::mouseClick(&v, Qt::LeftButton, Qt::NoModifier, {400, 295});
        QVERIFY(!picked.isEmpty());
        QJsonArray coord{-.1, .1}, vals;
        for (int i = 0; i < 8; ++i)
            vals.append(QJsonArray{double(i), 0});
        v.field = {{"shape", QJsonArray{2, 2, 2}},
                   {"coordinates_um", QJsonArray{coord, coord, coord}},
                   {"total", vals},
                   {"component", "Ex"}};
        for (int plane = 0; plane < 3; ++plane)
        {
            v.plane = plane;
            QVERIFY(v.grab().toImage() != original);
        }
        Window w;
        auto *selector = w.findChild<QComboBox *>("viewMode");
        QVERIFY(selector);
        selector->setCurrentIndex(1);
        QVERIFY(!w.findChild<View *>()->threeDimensional);
        selector->setCurrentIndex(0);
        QVERIFY(w.findChild<View *>()->threeDimensional);
    }
    void solverOptionsRoundtrip()
    {
        QTemporaryDir dir;
        Window w;
        for (auto setting : {qMakePair("method", "gmres"), qMakePair("operatorType", "matrix-free"),
                             qMakePair("formulation", "continuity"), qMakePair("preconditioner", "jacobi")})
        {
            auto *combo = w.findChild<QComboBox *>(setting.first);
            QVERIFY(combo);
            combo->setCurrentText(setting.second);
        }
        w.findChild<QSpinBox *>("restart")->setValue(64);
        w.findChild<QSpinBox *>("pmlOrder")->setValue(4);
        w.findChild<QDoubleSpinBox *>("pmlReflection")->setValue(1e-6);
        QVERIFY(w.savePath(dir.filePath("solver.json")));
        auto p = Project::parse(readObject(dir.filePath("solver.json")));
        QCOMPARE(p.operatorType, QString("matrix-free"));
        QCOMPARE(p.formulation, QString("continuity"));
        QCOMPARE(p.preconditioner, QString("jacobi"));
        QCOMPARE(p.restart, 64);
        QCOMPARE(p.pmlOrder, 4);
        QCOMPARE(p.pmlReflection, 1e-6);
        QVERIFY(w.loadPath(dir.filePath("solver.json")));
        QCOMPARE(w.findChild<QSpinBox *>("restart")->value(), 64);
    }
    void setupRoundtrip()
    {
        QTemporaryDir dir;
        Window w;
        w.show();
        QTest::qWait(30);
        auto *s = w.findChild<QPlainTextEdit *>("snapsX");
        QVERIFY(s);
        s->setPlainText("-0.123456789123, 0.07");
        QVERIFY(w.savePath(dir.filePath("project.json")));
        auto p = Project::parse(readObject(dir.filePath("project.json")));
        QCOMPARE(p.axes[0].snaps[0], -.123456789123);
        QVERIFY(makeMesh(p).nodes[0].contains(.07));
        s->setPlainText("not a number");
        QVERIFY(!w.savePath(dir.filePath("bad.json")));
        QVERIFY(w.loadPath(dir.filePath("project.json")));
    }

#ifdef MVZ_TEST_BACKEND
    void localSolveAndResultReload()
    {
        QTemporaryDir dir;
        Project p;
        p.wavelength = 1;
        p.shapes.clear();
        p.axes[0].length = .3;
        p.axes[1].length = .3;
        p.axes[0].maxStep = .1;
        p.axes[1].maxStep = .1;
        p.axes[2].maxStep = .1;
        writeObject(dir.filePath("project.json"), p.json());
        Window w;
        QVERIFY(w.loadPath(dir.filePath("project.json")));
        w.findChild<QLineEdit *>("solverWorker")->setText(MVZ_WORKER);
        QSignalSpy done(&w, &Window::jobFinished);
        w.run();
        QTRY_VERIFY_WITH_TIMEOUT(!done.isEmpty(), 30000);
        QVERIFY(done[0][0].toBool());
        QVERIFY(!w.busy());
        w.show();
        auto *display = w.findChild<QComboBox *>("fieldDisplay");
        auto *play = w.findChild<QPushButton *>("animatePhase");
        auto *phase = w.findChild<QSlider *>("vectorPhase");
        display->setCurrentIndex(1);
        QCOMPARE(w.findChild<View *>()->vectorFamily, 0);
        QVERIFY(!w.findChild<View *>()->vectorGlyphs().isEmpty());
        int initial = phase->value();
        play->click();
        QTRY_VERIFY_WITH_TIMEOUT(phase->value() != initial, 1000);
        display->setCurrentIndex(3);
        QCOMPARE(w.findChild<View *>()->vectorFamily, 2);
        QVERIFY(!play->isChecked());
        QVERIFY(!play->isEnabled());
        QVERIFY(w.loadPath(dir.filePath("project.json")));
        QVERIFY(w.findChild<View *>()->vectorGlyphs().isEmpty());
    }
#endif
    void cancellation()
    {
        QTemporaryDir dir;
        QFile script(dir.filePath("slow-worker"));
        QVERIFY(script.open(QIODevice::WriteOnly));
        script.write("#!/bin/sh\nexec sleep 30\n");
        script.close();
        QVERIFY(
            script.setPermissions(QFileDevice::ReadOwner | QFileDevice::WriteOwner | QFileDevice::ExeOwner));
        Window w;
        w.findChild<QLineEdit *>("solverWorker")->setText(script.fileName());
        QSignalSpy done(&w, &Window::jobFinished);
        w.run();
        QTRY_VERIFY(w.busy());
        QTest::qWait(100);
        w.findChild<QPushButton *>("cancelRun")->click();
        QTRY_VERIFY_WITH_TIMEOUT(!done.isEmpty(), 3000);
        QVERIFY(!done[0][0].toBool());
        QVERIFY(!w.busy());
    }
    void malformedResultRejected()
    {
        QTemporaryDir dir;
        Project p;
        QJsonObject bad{{"format", "mvz-results"},  {"version", 1},
                        {"project", p.json()},      {"status", "converged"},
                        {"relative_residual", 0.0}, {"fields", QJsonArray{}}};
        writeObject(dir.filePath("bad.json"), bad);
        Window w;
        QVERIFY_EXCEPTION_THROWN(w.openResults(dir.filePath("bad.json")), std::runtime_error);
    }
    void headlessMesh()
    {
        QTemporaryDir dir;
        Project p;
        writeObject(dir.filePath("in.json"), p.json());
        QProcess process;
        process.start(MVZ_WORKER, {"--validate", dir.filePath("in.json"), dir.filePath("out.json")});
        QVERIFY(process.waitForFinished(10000));
        QCOMPARE(process.exitCode(), 0);
        QCOMPARE(readObject(dir.filePath("out.json"))["format"].toString(), QString("mvz-mesh"));
    }
};
QTEST_MAIN(Tests)
#include "gui.moc"
