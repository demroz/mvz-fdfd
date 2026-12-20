#include "driven.hpp"
#include <QCoreApplication>
#include <QJsonArray>
#include <QTemporaryDir>
#include <complex>
#include <iostream>
#include <petscsys.h>
#include <stdexcept>
using namespace mvz::studio;
using C = std::complex<double>;
void require(bool b, const char *s)
{
    if (!b)
        throw std::runtime_error(s);
}
C complexValue(const QJsonValue &v)
{
    auto z = v.toArray();
    return {z[0].toDouble(), z[1].toDouble()};
}
double slabError(const QJsonObject &result, int component)
{
    auto f = result["fields"].toArray()[component].toObject();
    auto z = f["coordinates_um"].toArray()[2].toArray();
    auto dims = f["shape"].toArray();
    int nx = dims[0].toInt(), ny = dims[1].toInt();
    const double k = 2 * 3.141592653589793, n = 1.5, d = .2, left = -d / 2;
    double r01 = (1 - n) / (1 + n);
    C ep = std::exp(C(0, 2 * k * n * d));
    C denominator = 1.0 - r01 * r01 * ep;
    C reflection = r01 * (1.0 - ep) / denominator;
    C A = (2 / (1 + n)) * std::exp(C(0, k * left)) / denominator;
    C B = -r01 * A * ep;
    double error = 0;
    for (double target : {-.3, 0., .3})
    {
        int probe = 0;
        for (int i = 0; i < z.size(); ++i)
            if (std::abs(z[i].toDouble() - target) < std::abs(z[probe].toDouble() - target))
                probe = i;
        double coordinate = z[probe].toDouble();
        C expected;
        if (coordinate < left)
            expected =
                std::exp(C(0, k * coordinate)) + reflection * std::exp(C(0, k * (2 * left - coordinate)));
        else if (coordinate > d / 2)
            expected = (A * std::exp(C(0, k * n * d)) + B * std::exp(C(0, -k * n * d))) *
                       std::exp(C(0, k * (coordinate - d / 2)));
        else
            expected = A * std::exp(C(0, k * n * (coordinate - left))) +
                       B * std::exp(C(0, -k * n * (coordinate - left)));
        C measured = complexValue(f["total"].toArray()[nx * ny * probe]);
        error = std::max(error, std::abs(measured - expected));
    }
    return error;
}
int main(int argc, char **argv)
{
    QCoreApplication app(argc, argv);
    PetscInitialize(&argc, &argv, nullptr, nullptr);
    PetscPushErrorHandler(PetscReturnErrorHandler, nullptr);
    int code = 0;
    try
    {
        QTemporaryDir dir;
        Project p;
        p.wavelength = 1;
        p.shapes.clear();
        p.snapGeometry = false;
        p.axes[0].length = .3;
        p.axes[1].length = .3;
        p.axes[0].maxStep = .1;
        p.axes[1].maxStep = .1;
        p.axes[2].length = 1;
        p.axes[2].maxStep = .05;
        p.axes[2].pml = .5;
        p.tolerance = sizeof(PetscReal) == 8 ? 1e-8 : 1e-3;
        require(solveDriven(p, dir.filePath("empty.json")) == 0, "Homogeneous solve failed");
        auto empty = readObject(dir.filePath("empty.json"));
        for (auto v : empty["fields"].toArray())
            for (auto x : v.toObject()["scattered"].toArray())
                require(std::abs(complexValue(x)) < 1e-12, "Homogeneous background scattered");
        Shape slab;
        slab.name = "Slab";
        slab.size = {.3, .3, .2};
        slab.n = 1.5;
        p.shapes = {slab};
        p.snapGeometry = true;
        require(solveDriven(p, dir.filePath("coarse.json")) == 0, "Slab solve failed");
        double coarse = slabError(readObject(dir.filePath("coarse.json")), 0);
        p.axes[2].maxStep = .025;
        require(solveDriven(p, dir.filePath("fine.json")) == 0, "Refined slab solve failed");
        double fine = slabError(readObject(dir.filePath("fine.json")), 0);
        std::cout << "Slab complex near-field error (incident amplitude units), coarse " << coarse
                  << ", fine " << fine << '\n';
        require(fine < .02 && fine < coarse * .7, "Slab fields did not converge toward Fresnel reference");
        p.polarization = "y";
        p.axes[0].snaps = {-.037, .071};
        require(solveDriven(p, dir.filePath("nonuniform.json")) == 0, "Nonuniform Y-polarized solve failed");
        require(slabError(readObject(dir.filePath("nonuniform.json")), 1) < .02,
                "Nonuniform Y-polarized slab fields disagree with reference");
        auto gradedPml = p;
        gradedPml.pmlReflection = 1e-6;
        gradedPml.pmlOrder = 4;
        require(solveDriven(gradedPml, dir.filePath("graded-pml.json")) == 0,
                "Configured SC-PML solve failed");
        require(slabError(readObject(dir.filePath("graded-pml.json")), 1) < .02,
                "Configured SC-PML disagrees with slab reference");
        p.shapes[0].size = {.12, .1, .2};
        p.shapes[0].k = .05;
        p.kx = .1;
        p.ky = .07;
        p.tolerance = sizeof(PetscReal) == 8 ? 1e-7 : 1e-3;
        int boxCode = solveDriven(p, dir.filePath("box.json"));
        auto box = readObject(dir.filePath("box.json"));
        if (sizeof(PetscReal) == 8)
            require(boxCode == 0, "Double-precision oblique lossy 3D box solve failed");
        if (boxCode == 0)
        {
            double ez = 0;
            for (auto value : box["fields"].toArray()[2].toObject()["scattered"].toArray())
                ez = std::max(ez, std::abs(complexValue(value)));
            require(ez > 1e-4, "3D coupling did not produce longitudinal scattered field");
        }
        else
        {
            require(sizeof(PetscReal) == 4 && boxCode == 3, "Unexpected solve failure");
            require(box["fields"].toArray().isEmpty(), "Float precision failure exported fields");
            std::cout << "Single-precision box rejected by true residual check; use double for this case.\n";
        }
        // Compare corrected matrix-free fields to the ORIGINAL Maxwell LU solve.
        if (sizeof(PetscReal) == 4)
            p.tolerance = 5e-3;
        p.formulation = "curl-curl";
        p.method = "direct";
        p.operatorType = "assembled";
        require(solveDriven(p, dir.filePath("reference.json")) == 0, "Reference LU failed");
        auto reference = readObject(dir.filePath("reference.json"));
        p.formulation = "continuity";
        p.operatorType = "matrix-free";
        p.iterations = 6000;
        p.tolerance = sizeof(PetscReal) == 8 ? 1e-6 : 5e-3;
        for (const auto &method : {"gmres", "bcgs", "tfqmr"})
        {
            p.method = method;
            p.preconditioner = QString(method) == "gmres" ? "jacobi" : "ilu";
            int iterativeCode = solveDriven(p, dir.filePath("iterative.json"));
            if (iterativeCode == 3 && sizeof(PetscReal) == 4 && QString(method) == "tfqmr")
            {
                require(readObject(dir.filePath("iterative.json"))["fields"].toArray().isEmpty(),
                        "TFQMR precision failure exported fields");
                std::cout << "Float TFQMR stagnated on the anisotropic case; failure correctly reported.\n";
                continue;
            }
            require(iterativeCode == 0, "Corrected matrix-free solve failed");
            auto actual = readObject(dir.filePath("iterative.json"));
            double error = 0, scale = 0;
            for (int c = 0; c < 6; ++c)
            {
                auto x = actual["fields"].toArray()[c].toObject()["total"].toArray();
                auto y = reference["fields"].toArray()[c].toObject()["total"].toArray();
                for (int i = 0; i < x.size(); ++i)
                {
                    error += std::norm(complexValue(x[i]) - complexValue(y[i]));
                    scale += std::norm(complexValue(y[i]));
                }
            }
            require(std::sqrt(error / scale) < (sizeof(PetscReal) == 8 ? 2e-4 : .02),
                    "Iterative E/H fields disagree with unmodified LU reference");
        }
        p.method = "gmres";
        p.preconditioner = "sweeping";
        p.iterations = 1200;
        int sweepCode = solveDriven(p, dir.filePath("sweeping.json"));
        require(sweepCode == 0, "Moving-PML z-sweeping solve failed");
        auto swept = readObject(dir.filePath("sweeping.json"));
        require(swept["preconditioner"].toString() == "sweeping", "Sweep result metadata missing");
        double sweepError = 0, sweepScale = 0;
        for (int c = 0; c < 6; ++c)
        {
            auto a = swept["fields"].toArray()[c].toObject()["total"].toArray();
            auto b = reference["fields"].toArray()[c].toObject()["total"].toArray();
            for (int i = 0; i < a.size(); ++i)
            {
                sweepError += std::norm(complexValue(a[i]) - complexValue(b[i]));
                sweepScale += std::norm(complexValue(b[i]));
            }
        }
        require(std::sqrt(sweepError / sweepScale) < (sizeof(PetscReal) == 8 ? 2e-4 : .02),
                "Sweeping E/H fields disagree with unmodified LU reference");
        p.preconditioner = "jacobi";
        p.method = "gmres";
        p.iterations = 1;
        p.tolerance = 1e-10;
        require(solveDriven(p, dir.filePath("failed.json")) == 3, "Nonconvergence was accepted");
        require(readObject(dir.filePath("failed.json"))["fields"].toArray().isEmpty(),
                "Unconverged fields exported");
    }
    catch (const std::exception &e)
    {
        std::cerr << e.what() << '\n';
        code = 1;
    }
    PetscPopErrorHandler();
    PetscFinalize();
    return code;
}
