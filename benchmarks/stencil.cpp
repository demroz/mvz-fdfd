#include "matrix_free.hpp"
#include <QCoreApplication>
#include <chrono>
#include <iostream>
using namespace mvz::studio;
int main(int argc, char **argv)
{
    QCoreApplication app(argc, argv);
    PetscInitialize(&argc, &argv, nullptr, nullptr);
    int code = 0;
    try
    {
        int edge = argc > 1 ? std::stoi(argv[1]) : 48, repeats = argc > 2 ? std::stoi(argv[2]) : 100;
        if (edge < 4 || edge > 256 || repeats < 1 || repeats > 10000)
            throw std::runtime_error("Usage: mvz-stencil-benchmark [edge 4..256] [repeats 1..10000]");
        Project p;
        p.snapGeometry = false;
        p.axes[0].length = p.axes[1].length = p.axes[2].length = 1;
        for (auto &a : p.axes)
            a.maxStep = 1.0 / edge;
        p.axes[2].pml = .25;
        p.kx = .2;
        p.ky = .1;
        auto mesh = makeMesh(p);
        YeeOperator op(p, mesh);
        MatrixFree kernel(op, true);
        Vec x = nullptr, y = nullptr;
        VecDuplicate(kernel.layout, &x);
        VecDuplicate(x, &y);
        VecSet(x, PetscScalar(1, .5));
        for (int threads : {1, 2, 4})
        {
            p.threads = threads;
            kernel.apply(x, y, true);
            MPI_Barrier(PETSC_COMM_WORLD);
            auto start = std::chrono::steady_clock::now();
            for (int i = 0; i < repeats; ++i)
                if (kernel.apply(x, y, true))
                    throw std::runtime_error("Stencil application failed");
            MPI_Barrier(PETSC_COMM_WORLD);
            double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            PetscPrintf(PETSC_COMM_WORLD,
                        "{\"cells\": %lld, \"threads_per_rank\": %d, \"applications\": %d, \"seconds\": "
                        "%.6f, \"ms_per_application\": %.6f}\n",
                        (long long)mesh.cells, threads, repeats, seconds, 1000 * seconds / repeats);
        }
        VecDestroy(&y);
        VecDestroy(&x);
    }
    catch (const std::exception &e)
    {
        std::cerr << e.what() << '\n';
        code = 1;
    }
    PetscFinalize();
    return code;
}
