#include "project.hpp"
#include <QCoreApplication>
#include <QJsonArray>
#include <QProcess>
#include <QTemporaryDir>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace mvz::studio;
void require(bool b, const char *s)
{
    if (!b)
        throw std::runtime_error(s);
}
int main(int argc, char **argv)
{
    QCoreApplication app(argc, argv);
    try
    {
        Project p;
        p.axes[0].snaps = {-.123456789123, 0, .073};
        auto m = makeMesh(p);
        for (auto x : p.axes[0].snaps)
            require(m.nodes[0].contains(x), "Lost exact snap coordinate");
        for (int a = 0; a < 3; ++a)
            for (int i = 1; i < m.nodes[a].size(); ++i)
                require(m.nodes[a][i] > m.nodes[a][i - 1] &&
                            m.nodes[a][i] - m.nodes[a][i - 1] <= p.axes[a].maxStep * (1 + 1e-12),
                        "Invalid mesh interval");
        require(m.nodes[2].front() == -.9 && m.nodes[2].back() == .9, "PML padding missing");
        auto restored = Project::parse(p.json());
        require(restored.json() == p.json(), "Project roundtrip mismatch");
        auto checkReject = [](auto f)
        {
            bool rejected = false;
            try
            {
                f();
            }
            catch (const std::exception &)
            {
                rejected = true;
            }
            require(rejected, "Invalid input accepted");
        };
        checkReject(
            [&]
            {
                auto q = p;
                q.axes[0].snaps = {.7};
                makeMesh(q);
            });
        checkReject([&] { parseSnaps("1 garbage"); });
        checkReject(
            [&]
            {
                auto q = p;
                q.axes[0].maxStep = 1e-20;
                makeMesh(q);
            });
        checkReject(
            [&]
            {
                auto q = p.json();
                q["version"] = 99;
                Project::parse(q);
            });
        auto old = p.json();
        auto oldSolver = old["solver"].toObject();
        for (auto key : {"operator", "formulation", "gmres_restart", "pml_order", "pml_reflection"})
            oldSolver.remove(key);
        old["solver"] = oldSolver;
        require(Project::parse(old).formulation == "curl-curl", "Old configs silently changed equations");
        checkReject(
            [&]
            {
                auto q = p;
                q.method = "direct";
                q.operatorType = "matrix-free";
                q.validate();
            });
        checkReject(
            [&]
            {
                auto q = p;
                q.restart = 0;
                q.validate();
            });
        checkReject(
            [&]
            {
                auto q = p;
                q.pmlReflection = 1;
                q.validate();
            });
        auto legacy = legacyPreview(p);
        require(legacy["nx"] == 24 && legacy["shapes"].toArray().size() == 1, "Cross-section export failed");
        QTemporaryDir dir;
        writeObject(dir.filePath("project.json"), p.json());
        require(readObject(dir.filePath("project.json")) == p.json(), "Atomic JSON roundtrip failed");
        QString bundle = dir.filePath("job with spaces");
        exportHpcBundle(p, bundle);
        require(readObject(bundle + "/project.json") == p.json(), "HPC config differs from local config");
        require(QProcess::execute("sh", {"-n", bundle + "/run.sh"}) == 0, "Invalid job script syntax");
        checkReject([&] { exportHpcBundle(p, bundle); });
        std::cout << "Exact anchors, PML, max-step, malformed input and project roundtrip passed\n";
        return 0;
    }
    catch (const std::exception &e)
    {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
