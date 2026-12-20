#include <iostream>
#include <mvz/config.hpp>
#include <string_view>
#ifdef MVZ_PROJECT_IO
#include "project.hpp"
#include <QCoreApplication>
#endif
#ifdef MVZ_PETSC
#include "driven.hpp"
#include <petscsys.h>
#include <type_traits>
static_assert(std::is_same_v<mvz::Real, PetscReal>, "PETSc precision must match MVZ_PRECISION");
#endif
int main(int argc, char **argv)
{
#ifdef MVZ_PROJECT_IO
    QCoreApplication app(argc, argv);
    auto args = app.arguments();
    if (args.size() == 4 && (args[1] == "--validate" || args[1] == "--solve" || args[1] == "--export-job"))
    {
        bool initialized = false;
        int code = 0;
        try
        {
            auto p = mvz::studio::Project::parse(mvz::studio::readObject(args[2]));
            auto mesh = mvz::studio::makeMesh(p);
            if (args[1] == "--export-job")
            {
                mvz::studio::exportHpcBundle(p, args[3]);
                return 0;
            }
            if (args[1] == "--validate")
            {
                mvz::studio::writeObject(
                    args[3],
                    {{"format", "mvz-mesh"}, {"version", 1}, {"project", p.json()}, {"mesh", mesh.json()}});
                std::cout << "Valid project: " << mesh.cells << " cells\n";
                return 0;
            }
#ifdef MVZ_PETSC
            int backendArgc = 1;
            char *backendArgs[]{argv[0], nullptr};
            char **backendArgv = backendArgs;
            if (PetscInitialize(&backendArgc, &backendArgv, nullptr, nullptr))
                throw std::runtime_error("PETSc initialization failed");
            initialized = true;
            PetscPushErrorHandler(PetscTraceBackErrorHandler, nullptr);
            code = mvz::studio::solveDriven(p, args[3]);
#else
            throw std::runtime_error(
                "This executable has no 3D backend. Build with MVZ_ENABLE_PETSC=ON and complex PETSc.");
#endif
        }
        catch (const std::exception &e)
        {
            std::cerr << e.what() << '\n';
            code = 2;
        }
#ifdef MVZ_PETSC
        if (initialized)
        {
            PetscPopErrorHandler();
            PetscFinalize();
        }
#endif
        return code;
    }
#endif
    if (argc == 2 && std::string_view(argv[1]) == "--version")
    {
        std::cout << "mvz-fdfd3d " << mvz::version << " (" << mvz::precision << ")\n";
        return 0;
    }
    if (argc == 1 || (argc == 2 && std::string_view(argv[1]) == "--help"))
    {
        std::cout << "mvz-fdfd3d: geometry, rectilinear meshes and prototype driven Maxwell solver\nUsage:\n "
                     " --version\n";
#ifdef MVZ_PROJECT_IO
        std::cout << "  --validate project.json mesh.json\n  --solve project.json results.json\n  "
                     "--export-job project.json new-job-directory\n";
#else
        std::cout
            << "Project IO is not built. Configure MVZ_ENABLE_PROJECT_IO=ON to enable project commands.\n";
#endif
#ifdef MVZ_PETSC
        std::cout << "3D backend: enabled (complex PETSc). Periodic X/Y, PML Z, lossless exterior.\n";
#else
        std::cout << "3D backend: not built. Configure MVZ_ENABLE_PETSC=ON to enable solves.\n";
#endif
        return 0;
    }
    std::cerr << "Unknown arguments; use --help.\n";
    return 2;
}
