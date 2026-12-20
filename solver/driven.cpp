#include "driven.hpp"
#include "matrix_free.hpp"
#include "sweeping.hpp"
#include "yee.hpp"
#include <QElapsedTimer>
#include <QJsonArray>
#include <algorithm>
#include <array>
#include <complex>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <petscksp.h>
#include <stdexcept>
#include <vector>

#if !defined(PETSC_USE_COMPLEX)
#error "The driven backend requires complex PETSc"
#endif
namespace mvz::studio
{
namespace
{
using C = std::complex<double>;
using Scalar = PetscScalar;
void check(PetscErrorCode e)
{
    if (e)
        throw std::runtime_error("PETSc error " + std::to_string(e));
}
struct MaxwellConvergence
{
    MatrixFree *kernel = nullptr;
    Vec trial = nullptr, residual = nullptr, rhs = nullptr;
    void *defaults = nullptr;
    PetscReal rhsNorm = 0;
    double tolerance = 0;
    int limit = 0;
    ~MaxwellConvergence()
    {
        if (defaults)
        {
#if PETSC_VERSION_GE(3, 25, 0)
            KSPConvergedDefaultDestroy(&defaults);
#else
            KSPConvergedDefaultDestroy(defaults);
#endif
        }
        VecDestroy(&trial);
        VecDestroy(&residual);
    }
    static PetscErrorCode test(KSP ksp, PetscInt iteration, PetscReal norm, KSPConvergedReason *reason,
                               void *context)
    {
        PetscFunctionBeginUser;
        auto &c = *static_cast<MaxwellConvergence *>(context);
        PetscCall(KSPConvergedDefault(ksp, iteration, norm, reason, c.defaults));
        if (*reason > 0)
        {
            const auto candidate = *reason;
            // GMRES has not committed its current Krylov correction yet.
            *reason = KSP_CONVERGED_ITERATING;
            PetscCall(KSPBuildSolution(ksp, c.trial, nullptr));
            *reason = candidate;
            PetscCall(c.kernel->apply(c.trial, c.residual, false));
            PetscCall(VecAXPY(c.residual, -1, c.rhs));
            PetscReal actual;
            PetscCall(VecNorm(c.residual, NORM_2, &actual));
            const double relative = c.rhsNorm > 0 ? actual / c.rhsNorm : actual;
            if (!std::isfinite(relative))
                *reason = KSP_DIVERGED_NANORINF;
            else if (relative > c.tolerance)
                *reason = iteration >= c.limit ? KSP_DIVERGED_ITS : KSP_CONVERGED_ITERATING;
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};
struct Objects
{
    std::unique_ptr<MaxwellConvergence> convergence;
    std::unique_ptr<SweepingPreconditioner> sweeping;
    Mat A = nullptr, P = nullptr;
    Vec b = nullptr, physicalB = nullptr, x = nullptr, r = nullptr, all = nullptr;
    KSP k = nullptr;
    VecScatter scatter = nullptr;
    ~Objects()
    {
        VecScatterDestroy(&scatter);
        VecDestroy(&all);
        KSPDestroy(&k);
        VecDestroy(&r);
        VecDestroy(&x);
        VecDestroy(&b);
        VecDestroy(&physicalB);
        MatDestroy(&P);
        MatDestroy(&A);
    }
};
QJsonArray pair(C z)
{
    return {double(PetscRealPart(z)), double(PetscImaginaryPart(z))};
}
} // namespace
int solveDriven(const Project &p, const QString &output)
{
    p.validate();
    if (p.axes[0].boundary != "periodic" || p.axes[1].boundary != "periodic" || p.axes[2].boundary != "pml")
        throw std::runtime_error("This backend supports periodic/Bloch X,Y and PML Z only.");
    if (p.backgroundK != 0)
        throw std::runtime_error("This backend requires a lossless homogeneous exterior.");
    if (p.kx * p.kx + p.ky * p.ky >= p.backgroundN * p.backgroundN * (1 - 1e-10))
        throw std::runtime_error("Incident wave must propagate away from exact grazing in the background.");
    auto mesh = makeMesh(p);
    if (mesh.cells < 1 ||
        mesh.cells >
            std::min<qint64>(std::numeric_limits<int>::max(), std::numeric_limits<PetscInt>::max()) / 3)
        throw std::runtime_error("Grid exceeds the supported index range.");
    if (p.saveFields && mesh.cells > 1000000)
        throw std::runtime_error("JSON field export limit: 1000000 cells. Disable field export or reduce the "
                                 "grid for interactive tests.");
    if (p.method == "direct" && mesh.cells > 648000)
        throw std::runtime_error("Direct LU limit: 648000 cells. Use a smaller grid or an iterative method.");
    const bool matrixFree =
        p.operatorType == "matrix-free" || (p.operatorType == "auto" && p.method != "direct");
    const bool corrected = p.formulation == "continuity";
    QString preconditioner =
        p.preconditioner == "backend-default" ? (matrixFree ? "jacobi" : "ilu") : p.preconditioner;
    // Aggregate estimate; allocator overhead and LU/ILU fill can exceed it.
    const int krylovVectors = p.method == "gmres" ? p.restart + 8 : 16;
    const bool assembledPreconditioner = preconditioner == "ilu" || preconditioner == "shifted-amg";
    double estimated = double(mesh.cells) * 3 * sizeof(Scalar) *
                       (krylovVectors + 12 + ((!matrixFree || assembledPreconditioner) ? 100 : 0)) /
                       1073741824.;
    if (preconditioner == "sweeping")
    {
        // Conservative 2D sparse-LU fill estimate for one two-plane factor per Z layer.
        const double planeUnknowns = 6.0 * mesh.nodes[0].size() * mesh.nodes[1].size();
        estimated = std::max(estimated, 16.0 * std::pow(planeUnknowns, 1.5) *
                                             (mesh.nodes[2].size() - 1) / 1073741824.0);
    }
    if (p.method == "direct")
    {
        // Sparse factor fill dominates storage for LU. Use a 6 KiB per-cell
        // planning estimate (about 3.7 GiB for a 60x60x180 grid); actual memory
        // depends on mesh shape and PETSc's factor backend.
        estimated = std::max(estimated, double(mesh.cells) * 6144. / 1073741824.);
    }
    if (estimated > p.memoryGiB)
        throw std::runtime_error("Estimated solver storage exceeds the configured memory budget.");
    int rank = 0, size = 1;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    MPI_Comm_size(PETSC_COMM_WORLD, &size);
    if (p.method == "direct" && size != 1)
        throw std::runtime_error(
            "Prototype direct LU requires one MPI rank; use an iterative method for a distributed build.");
    if (preconditioner == "sweeping" && size != 1)
        throw std::runtime_error("The first z-sweeping implementation is serial; set MPI ranks to 1.");
    if (size != p.ranks)
        throw std::runtime_error("MPI size does not match resources.mpi_ranks; launch with the requested "
                                 "rank count or set it to 1.");
    if (!rank)
        std::cout << "Building 3D Yee system: " << mesh.cells << " cells, " << 3 * mesh.cells
                  << " electric unknowns\n"
                  << std::flush;
    QElapsedTimer totalTimer;
    totalTimer.start();
    YeeOperator op(p, mesh);
    MatrixFree kernel(op, corrected);
    Objects o;
    PetscInt dimension = 3 * op.N;
    check(VecCreateMPI(PETSC_COMM_WORLD, 3 * kernel.localCells, dimension, &o.x));
    check(VecDuplicate(o.x, &o.b));
    check(VecDuplicate(o.x, &o.physicalB));
    check(VecDuplicate(o.x, &o.r));
    PetscInt lo, hi;
    check(VecGetOwnershipRange(o.x, &lo, &hi));
    auto assemble = [&](Mat *matrix, bool shifted = false)
    {
        check(MatCreateAIJ(PETSC_COMM_WORLD, hi - lo, hi - lo, dimension, dimension, 32, nullptr, 32, nullptr,
                           matrix));
        check(MatSetOption(*matrix, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
        if (shifted)
            check(MatSetBlockSize(*matrix, 3));
        // Bounded stack buffers: no per-row vector allocations.
        for (PetscInt row = lo; row < hi; ++row)
        {
            auto stencil = op.row(row % 3, row / 3, corrected);
            if (shifted && !op.constrained(row % 3, row / 3))
            {
                const double localEpsilon = std::abs(op.epsilon(row % 3, row / 3));
                stencil[row] += C(0, -p.shiftStrength * op.k0 * op.k0 * localEpsilon);
            }
            PetscInt cols[64];
            Scalar vals[64];
            PetscInt count = 0;
            for (auto [col, v] : stencil)
                if (v != C(0))
                {
                    cols[count] = col;
                    vals[count++] = Scalar(v);
                }
            check(MatSetValues(*matrix, 1, &row, count, cols, vals, INSERT_VALUES));
        }
        check(MatAssemblyBegin(*matrix, MAT_FINAL_ASSEMBLY));
        check(MatAssemblyEnd(*matrix, MAT_FINAL_ASSEMBLY));
    };
    if (matrixFree)
    {
        check(kernel.shell(&o.A));
        if (preconditioner == "ilu")
            assemble(&o.P);
        else if (preconditioner == "shifted-amg")
            assemble(&o.P, true);
    }
    else
    {
        assemble(&o.A);
        if (preconditioner == "shifted-amg")
            assemble(&o.P, true);
    }
    const C bg = p.backgroundN * p.backgroundN;
    Scalar *rhs;
    check(VecGetArray(o.physicalB, &rhs));
    for (PetscInt row = lo; row < hi; ++row)
    {
        int c = row % 3, n = row / 3;
        auto i = op.indices(n);
        rhs[row - lo] = op.constrained(c, n)
                            ? Scalar(0)
                            : Scalar(op.k0 * op.k0) * (kernel.epsilon(c, i[0], i[1], i[2]) - Scalar(bg)) *
                                  Scalar(op.incidentAt(c, n));
    }
    check(VecRestoreArray(o.physicalB, &rhs));
    if (corrected)
        check(kernel.apply(o.physicalB, o.b, true, true));
    else
        check(VecCopy(o.physicalB, o.b));
    check(VecSet(o.x, 0));
    const bool shiftedAmg = preconditioner == "shifted-amg";
    const bool sweeping = preconditioner == "sweeping";
    if (sweeping)
    {
        o.sweeping = std::make_unique<SweepingPreconditioner>(op, corrected, p.shiftStrength);
    }
    if (shiftedAmg)
    {
        // Supply three Bloch-compatible electric-component modes to aggregation
        // AMG so its coarse hierarchy respects the vector block structure.
        Vec modes[3]{};
        for (int component = 0; component < 3; ++component)
        {
            check(VecDuplicate(o.x, &modes[component]));
            PetscScalar *values = nullptr;
            check(VecGetArray(modes[component], &values));
            for (PetscInt row = lo; row < hi; ++row)
            {
                const int c = row % 3;
                const int n = row / 3;
                if (c != component || op.constrained(c, n))
                    continue;
                const auto position = op.position(c, op.indices(n), false);
                const double phase = op.wave[0] * position[0] + op.wave[1] * position[1];
                values[row - lo] = Scalar(std::exp(C(0, phase)));
            }
            check(VecRestoreArray(modes[component], &values));
            check(VecNormalize(modes[component], nullptr));
        }
        MatNullSpace nearNull = nullptr;
        check(MatNullSpaceCreate(PETSC_COMM_WORLD, PETSC_FALSE, 3, modes, &nearNull));
        check(MatSetNearNullSpace(o.P, nearNull));
        check(MatNullSpaceDestroy(&nearNull));
        for (auto &mode : modes)
            check(VecDestroy(&mode));
    }
    check(KSPCreate(PETSC_COMM_WORLD, &o.k));
    check(KSPSetOperators(o.k, o.A, o.P ? o.P : o.A));
    check(KSPSetType(o.k, (p.method == "direct" || shiftedAmg)
                              ? (shiftedAmg ? KSPFGMRES : KSPGMRES)
                              : p.method.toUtf8().constData()));
    if (p.method == "gmres" || shiftedAmg)
        check(KSPGMRESSetRestart(o.k, p.restart));
    PC pc;
    check(KSPGetPC(o.k, &pc));
    const char *pcType = p.method == "direct"           ? PCLU
                         : preconditioner == "none"     ? PCNONE
                         : preconditioner == "jacobi"   ? PCJACOBI
                         : preconditioner == "shifted-amg" ? PCGAMG
                         : size == 1                    ? PCILU
                                                        : PCBJACOBI;
    check(PCSetType(pc, sweeping ? PCSHELL : pcType));
    if (sweeping)
    {
        check(PCShellSetContext(pc, o.sweeping.get()));
        check(PCShellSetApply(pc, SweepingPreconditioner::shellApply));
        check(PCShellSetName(pc, "moving-absorber z-sweep"));
    }
    if (shiftedAmg)
        check(PCGAMGSetType(pc, PCGAMGAGG));
    check(KSPSetTolerances(o.k, p.tolerance, 1e-14, PETSC_DEFAULT, p.iterations));
    check(KSPSetInitialGuessNonzero(o.k, PETSC_FALSE));
    check(KSPSetNormType(o.k, KSP_NORM_UNPRECONDITIONED));
    check(KSPSetPCSide(o.k, PC_RIGHT));
    if (size == 1 && p.method != "direct" && preconditioner == "ilu")
        check(PCFactorSetLevels(pc, 1));
    o.convergence = std::make_unique<MaxwellConvergence>();
    auto &convergence = *o.convergence;
    convergence.kernel = &kernel;
    convergence.rhs = o.physicalB;
    convergence.tolerance = p.tolerance;
    convergence.limit = p.iterations;
    check(VecDuplicate(o.x, &convergence.trial));
    check(VecDuplicate(o.x, &convergence.residual));
    check(VecNorm(o.physicalB, NORM_2, &convergence.rhsNorm));
    check(KSPConvergedDefaultCreate(&convergence.defaults));
    check(KSPSetConvergenceTest(o.k, MaxwellConvergence::test, &convergence, nullptr));
    check(KSPMonitorSet(
        o.k,
        [](KSP, PetscInt i, PetscReal r, void *) -> PetscErrorCode
        {
            if (i % 25 == 0)
                PetscPrintf(PETSC_COMM_WORLD, "iteration %d residual %.6g\n", int(i), double(r));
            return PETSC_SUCCESS;
        },
        nullptr, nullptr));
    const double setupSeconds = totalTimer.elapsed() / 1000.;
    QElapsedTimer timer;
    timer.start();
    if (!rank)
        std::cout << "Solving scattered field...\n" << std::flush;
    check(KSPSolve(o.k, o.b, o.x));
    double seconds = timer.elapsed() / 1000.;
    KSPConvergedReason reason;
    PetscInt iterations;
    check(KSPGetConvergedReason(o.k, &reason));
    check(KSPGetIterationNumber(o.k, &iterations));
    check(MatMult(o.A, o.x, o.r));
    check(VecAXPY(o.r, -1, o.b));
    PetscReal rn, bn;
    check(VecNorm(o.r, NORM_2, &rn));
    check(VecNorm(o.b, NORM_2, &bn));
    double modifiedResidual = bn > 0 ? rn / bn : rn;
    // Verify the unmodified Maxwell system using the independent stencil path,
    // even when LU/ILU used the assembled corrected matrix.
    check(kernel.apply(o.x, o.r, false));
    check(VecAXPY(o.r, -1, o.physicalB));
    check(VecNorm(o.r, NORM_2, &rn));
    check(VecNorm(o.physicalB, NORM_2, &bn));
    double residual = bn > 0 ? rn / bn : rn;
    bool converged = reason > 0 && std::isfinite(residual) && residual <= p.tolerance * (1 + 1e-6);
    if (converged && p.saveFields)
    {
        check(VecScatterCreateToZero(o.x, &o.scatter, &o.all));
        check(VecScatterBegin(o.scatter, o.x, o.all, INSERT_VALUES, SCATTER_FORWARD));
        check(VecScatterEnd(o.scatter, o.x, o.all, INSERT_VALUES, SCATTER_FORWARD));
    }
    if (!rank)
    {
        QJsonObject result{{"format", "mvz-results"},
                           {"version", 1},
                           {"project", p.json()},
                           {"mesh", mesh.json()},
                           {"status", converged ? "converged" : "not_converged"},
                           {"solver_reason", int(reason)},
                           {"iterations", int(iterations)},
                           {"relative_residual", residual},
                           {"solve_seconds", seconds},
                           {"setup_seconds", setupSeconds},
                           {"operator", matrixFree ? "matrix-free" : "assembled"},
                           {"formulation", p.formulation},
                           {"preconditioner", p.method == "direct" ? "lu" : preconditioner},
                           {"shift_strength", (shiftedAmg || sweeping) ? p.shiftStrength : 0.0},
                           {"modified_relative_residual", modifiedResidual},
                           {"estimated_storage_gib", estimated},
                           {"mpi_ranks", size},
                           {"threads", p.threads},
#ifdef _OPENMP
                           {"openmp", true},
#else
                           {"openmp", false},
#endif
                           {"backend", "petsc-3d-yee"},
                           {"precision", sizeof(PetscReal) == 8 ? "double" : "float"},
                           {"message", "Original Maxwell residual verified. Residual is algebraic; mesh/PML "
                                       "convergence is a separate requirement."}};
        QJsonArray fields;
        if (converged && p.saveFields)
        {
            const Scalar *sc;
            check(VecGetArrayRead(o.all, &sc));
            for (int c = 0; c < 6; ++c)
            {
                QJsonArray data, scattered, coords;
                for (int a = 0; a < 3; ++a)
                {
                    QJsonArray axis;
                    for (int i = 0; i < op.count[a]; ++i)
                    {
                        auto &x = mesh.nodes[a];
                        bool half = ((a == c % 3) != (c >= 3));
                        axis.append(half ? (x[i] + x[i + 1]) / 2 : x[i]);
                    }
                    coords.append(axis);
                }
                for (int n = 0; n < op.N; ++n)
                {
                    C es, total;
                    if (c < 3)
                    {
                        es = C(sc[3 * n + c]);
                        total = es + op.incidentAt(c, n);
                    }
                    else
                    {
                        es = 0;
                        for (auto [i, v] : op.curl(c - 3, n, true))
                            es += v * C(sc[i]);
                        es /= C(0, op.k0);
                        auto r = op.position(c - 3, op.indices(n), true);
                        double theta = 0;
                        for (int a = 0; a < 3; ++a)
                            theta += op.wave[a] * r[a];
                        int a = (c - 3 + 1) % 3, b = (c - 3 + 2) % 3;
                        C inc = (op.wave[a] * op.polarization[b] - op.wave[b] * op.polarization[a]) / op.k0 *
                                std::exp(C(0, theta));
                        total = es + inc;
                    }
                    data.append(pair(total));
                    scattered.append(pair(es));
                }
                fields.append(QJsonObject{{"component", QStringList{"Ex", "Ey", "Ez", "Hx", "Hy", "Hz"}[c]},
                                          {"coordinates_um", coords},
                                          {"shape", QJsonArray{op.count[0], op.count[1], op.count[2]}},
                                          {"order", "x-fastest"},
                                          {"units", c < 3 ? "relative E" : "Z0 H relative to incident E"},
                                          {"total", data},
                                          {"scattered", scattered}});
            }
            check(VecRestoreArrayRead(o.all, &sc));
        }
        result["fields"] = fields;
        writeObject(output, result);
        std::cout << (converged ? "Converged" : "Not converged") << ", true relative residual " << residual
                  << "\n"
                  << std::flush;
    }
    return converged ? 0 : 3;
}
} // namespace mvz::studio
