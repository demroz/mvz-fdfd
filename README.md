# mvz-fdfd3d

A research-stage, three-dimensional finite-difference frequency-domain (FDFD)
electromagnetic solver and simulation studio written in C++20.

The project includes a rectilinear staggered Yee-grid discretization of the
driven Maxwell equations, with a PETSc backend for assembled and matrix-free
linear systems. A Qt-based desktop interface provides project editing, mesh
inspection, and electromagnetic field visualization.

## Capabilities

- Nonuniform rectilinear grids with geometry-aligned mesh anchors.
- Periodic/Bloch boundaries in X and Y and stretched-coordinate PML in Z.
- Complex-valued materials with box, ellipsoid, and cylindrical primitives.
- Direct LU and Krylov solvers (GMRES, BiCGStab, and TFQMR).
- Curl-curl and continuity-corrected formulations; Jacobi, ILU,
  shifted-AMG, and experimental Z-sweeping preconditioning.
- MPI-distributed solving and optional OpenMP threading.
- JSON project serialization, field export, and HPC job bundle generation.
- Float and double precision builds, with matching PETSc precision required
  for the driven backend.

The driven solver is a prototype. In particular, it requires a lossless
homogeneous exterior and a propagating incident wave. Direct LU and the
current sweeping preconditioner require one MPI rank.

## Build

Requires a C++20 compiler and CMake 3.20 or newer. Qt 6 Core is required
for project I/O; Qt 6 Widgets and Qt 6 Test are required for the studio
and its tests. The driven solver additionally requires **complex-scalar PETSc**
with the selected precision.

### Dependency-free core

```sh
cmake -S . -B build/core -DMVZ_ENABLE_PROJECT_IO=OFF
cmake --build build/core --parallel
ctest --test-dir build/core --output-on-failure
```

### Project I/O

```sh
cmake --preset cpu-double
cmake --build --preset cpu-double --parallel
ctest --preset cpu-double
```

Use the `cpu-float` preset to test the single-precision core instead.

### Full solver and studio

With Qt and complex double-precision PETSc available (including its pkg-config
metadata):

```sh
cmake --preset studio
cmake --build --preset studio --parallel
ctest --preset studio
./build/studio/mvz-studio
```

The studio can be built without PETSc for project and mesh editing by setting
`MVZ_BUILD_STUDIO=ON` and `MVZ_ENABLE_PETSC=OFF` in a separate build directory.

## Command-line interface

The full build provides:

```sh
mvz-fdfd3d --version
mvz-fdfd3d --validate project.json mesh.json
mvz-fdfd3d --solve project.json results.json
mvz-fdfd3d --export-job project.json job-directory
```

Create your own project in the studio and save it locally before running the
CLI. Project coordinates and wavelengths are expressed in micrometres. JSON
simulation inputs and outputs, geometry files, and generated results are
excluded from version control by default.

For MPI execution, set the project's rank count to the number of ranks used
by the MPI launcher.

## Layout

| Directory | Contents |
| --- | --- |
| `include/mvz/`, `src/` | Core library and reciprocal-lattice pupil sampling |
| `solver/` | Yee operator, driven solver, matrix-free kernels, sweeping preconditioner |
| `studio/` | Project data, meshing, serialization, and job export |
| `gui/` | Qt studio and field visualization |
| `app/` | Command-line executable |
| `tests/` | Self-contained regression tests |
| `benchmarks/` | Stencil and solver performance tools |

Tests construct synthetic inputs at runtime; no saved geometry or simulation
results are required. The Python solver benchmark takes a caller-supplied
small, single-box project via `--project`. See `python3 benchmarks/solver.py
--help` for its arguments.

## Status

Version 0.1.0 is an experimental implementation. Numerical validation and
performance characterization are ongoing.
