#include "matrix_free.hpp"
#include <QCoreApplication>
#include <iostream>
#include <petscsys.h>
using namespace mvz::studio;
namespace
{
void check(PetscErrorCode e)
{
    if (e)
        throw std::runtime_error("PETSc failure");
}
void require(bool v, const char *s)
{
    if (!v)
        throw std::runtime_error(s);
}
C probe(int i)
{
    return {std::sin(i * .317), std::cos(i * .713)};
}
void exercise(Project p)
{
    auto mesh = makeMesh(p);
    YeeOperator op(p, mesh);
    MatrixFree kernel(op, true);
    Vec x = nullptr, y = nullptr, z = nullptr, t = nullptr;
    check(VecDuplicate(kernel.layout, &x));
    check(VecDuplicate(x, &y));
    check(VecDuplicate(x, &z));
    check(VecDuplicate(x, &t));
    PetscInt lo, hi;
    check(VecGetOwnershipRange(x, &lo, &hi));
    PetscScalar *values;
    check(VecGetArray(x, &values));
    for (PetscInt i = lo; i < hi; ++i)
        values[i - lo] = PetscScalar(probe(i));
    check(VecRestoreArray(x, &values));
    const double tolerance = sizeof(PetscReal) == 8 ? 2e-12 : 3e-6;
    for (bool corrected : {false, true})
    {
        check(kernel.apply(x, y, corrected));
        const PetscScalar *actual;
        check(VecGetArrayRead(y, &actual));
        double error = 0, scale = 0;
        for (PetscInt i = lo; i < hi; ++i)
        {
            C reference = 0;
            for (auto [col, c] : op.row(i % 3, i / 3, corrected))
                reference += c * probe(col);
            error += std::norm(C(actual[i - lo]) - reference);
            scale += std::norm(reference);
        }
        check(VecRestoreArrayRead(y, &actual));
        double global[2], local[2]{error, scale};
        MPI_Allreduce(local, global, 2, MPI_DOUBLE, MPI_SUM, PETSC_COMM_WORLD);
        double relative = std::sqrt(global[0] / global[1]);
        std::cout << "Stencil/assembled difference " << relative << '\n';
        require(relative < tolerance, "Matrix-free operator differs from sparse reference");
    }
    check(kernel.apply(x, y, false));
    check(kernel.apply(y, z, true, true));
    check(kernel.apply(x, t, true));
    check(VecAXPY(z, -1, t));
    PetscReal error, scale;
    check(VecNorm(z, NORM_2, &error));
    check(VecNorm(t, NORM_2, &scale));
    std::cout << "Continuity/source identity " << error / scale << '\n';
    require(error / scale < (sizeof(PetscReal) == 8 ? 3e-10 : 2e-4),
            "T A != A_continuity; boundary/source transformation is inconsistent");

    check(kernel.diagonal(y));
    const PetscScalar *diag;
    check(VecGetArrayRead(y, &diag));
    for (PetscInt i = lo; i < hi; ++i)
    {
        auto row = op.row(i % 3, i / 3, true);
        require(std::abs(C(diag[i - lo]) - row[i]) < tolerance * std::max(1., std::abs(row[i])),
                "Analytic Jacobi diagonal differs from sparse operator");
    }
    check(VecRestoreArrayRead(y, &diag));
    VecDestroy(&t);
    VecDestroy(&z);
    VecDestroy(&y);
    VecDestroy(&x);
}
} // namespace
int main(int argc, char **argv)
{
    QCoreApplication app(argc, argv);
    PetscInitialize(&argc, &argv, nullptr, nullptr);
    PetscPushErrorHandler(PetscReturnErrorHandler, nullptr);
    int code = 0;
    try
    {
        Project p;
        p.axes[0].length = .31;
        p.axes[1].length = .27;
        p.axes[2].length = .4;
        for (auto &a : p.axes)
            a.maxStep = .08;
        p.shapes[0].size = {.17, .13, .19};
        p.shapes[0].n = .4;
        p.shapes[0].k = 2.8;
        p.kx = .31;
        p.ky = -.17;
        p.axes[0].snaps = {-.12, .01, .081};
        p.axes[1].snaps = {-.039, .078};
        p.axes[2].snaps = {-.17, .031};
        p.pmlReflection = 1e-6;
        exercise(p);
        p.threads = 2;
        for (auto &a : p.axes)
            a.maxStep = .035;
        exercise(p);
        p.shapes.clear();
        p.snapGeometry = false;
        p.axes[0].length = .04;
        p.axes[0].snaps.clear();
        p.axes[1].length = .06;
        p.axes[1].snaps.clear();
        exercise(p);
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
