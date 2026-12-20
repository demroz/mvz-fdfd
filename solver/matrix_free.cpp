#include "matrix_free.hpp"
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace mvz::studio
{
namespace
{
void check(PetscErrorCode e)
{
    if (e)
        throw std::runtime_error("PETSc error " + std::to_string(e));
}
PetscErrorCode multiply(Mat a, Vec x, Vec y)
{
    MatrixFree *p;
    PetscFunctionBeginUser;
    PetscCall(MatShellGetContext(a, &p));
    PetscCall(p->apply(x, y, p->continuity));
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode getDiagonal(Mat a, Vec d)
{
    MatrixFree *p;
    PetscFunctionBeginUser;
    PetscCall(MatShellGetContext(a, &p));
    PetscCall(p->diagonal(d));
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace
MatrixFree::MatrixFree(const YeeOperator &a, bool corrected) : op(a), continuity(corrected)
{
    if (continuity)
    {
        if (op.p.backgroundN * op.p.backgroundN + op.p.backgroundK * op.p.backgroundK < 1e-12)
            throw std::runtime_error("Continuity requires nonzero permittivity; select curl-curl for ENZ.");
        for (const auto &shape : op.p.shapes)
            if (shape.n * shape.n + shape.k * shape.k < 1e-12)
                throw std::runtime_error(
                    "Continuity requires nonzero permittivity; select curl-curl for ENZ.");
    }
    int rank, size;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    MPI_Comm_size(PETSC_COMM_WORLD, &size);
    if (size > op.count[2])
        throw std::runtime_error("MPI ranks must not exceed the Z cell count.");
    zBegin = op.count[2] * rank / size;
    zEnd = op.count[2] * (rank + 1) / size;
    plane = op.count[0] * op.count[1];
    localCells = plane * (zEnd - zBegin);
    for (int d = 0; d < 3; ++d)
    {
        phase[d] = PetscScalar(op.phase[d]);
        for (auto x : op.forward[d])
            forward[d].push_back(PetscScalar(x));
        for (auto x : op.backward[d])
            backward[d].push_back(PetscScalar(x));
    }
    // Guard temporary indexing too, not just the global unknown count.
    if (3LL * plane * (op.count[2] / size + 3) > std::numeric_limits<int>::max())
        throw std::runtime_error("Local halo storage exceeds the supported index range.");
    auto haloCells = plane * (zEnd - zBegin + 2);
    eps.resize(3 * haloCells);
    nodeInverse.resize(haloCells);
    curls.resize(3 * haloCells);
    divergence.resize(haloCells);
    // Geometry sampling uses Qt implicitly-shared containers: keep setup serial.
    for (int k = std::max(0, zBegin - 1); k < std::min(op.count[2], zEnd + 1); ++k)
        for (int j = 0; j < op.count[1]; ++j)
            for (int i = 0; i < op.count[0]; ++i)
            {
                int n = op.index({i, j, k}), s = slot(i, j, k);
                for (int c = 0; c < 3; ++c)
                    eps[3 * s + c] = PetscScalar(op.epsilon(c, n));
                if (continuity)
                    nodeInverse[s] = PetscScalar(C(1) / op.nodeEpsilon(n));
            }
    std::vector<PetscInt> ghosts;
    // Ghost list order is lower then upper, omitting physical boundaries.
    for (int k : {zBegin - 1, zEnd})
        if (k >= 0 && k < op.count[2])
            for (int n = 0; n < 3 * plane; ++n)
                ghosts.push_back(3 * k * plane + n);
    check(VecCreateGhost(PETSC_COMM_WORLD, 3 * localCells, 3 * op.N, ghosts.size(), ghosts.data(), &layout));
}
MatrixFree::~MatrixFree()
{
    VecDestroy(&layout);
}
PetscScalar MatrixFree::epsilon(int c, int i, int j, int k) const
{
    return eps[3 * slot(i, j, k) + c];
}
PetscScalar MatrixFree::value(const PetscScalar *v, int c, int i, int j, int k, bool weighted) const
{
    if (k < 0 || k >= op.count[2] || k < zBegin - 1 || k > zEnd)
        return 0;
    PetscScalar factor = 1;
    if (i < 0)
    {
        i += op.count[0];
        factor /= phase[0];
    }
    else if (i >= op.count[0])
    {
        i -= op.count[0];
        factor *= phase[0];
    }
    if (j < 0)
    {
        j += op.count[1];
        factor /= phase[1];
    }
    else if (j >= op.count[1])
    {
        j -= op.count[1];
        factor *= phase[1];
    }
    int n = i + op.count[0] * j, offset;
    if (k < zBegin)
        offset = localCells + n;
    else if (k >= zEnd)
        offset = localCells + (zBegin > 0 ? plane : 0) + n;
    else
        offset = (k - zBegin) * plane + n;
    PetscScalar result = factor * v[3 * offset + c];
    return weighted ? result * epsilon(c, i, j, k) : result;
}
PetscScalar MatrixFree::intermediate(int c, int i, int j, int k) const
{
    if (k < 0 || k >= op.count[2] || k < zBegin - 1 || k > zEnd)
        return 0;
    PetscScalar factor = 1;
    if (i < 0)
    {
        i += op.count[0];
        factor /= phase[0];
    }
    else if (i >= op.count[0])
    {
        i -= op.count[0];
        factor *= phase[0];
    }
    if (j < 0)
    {
        j += op.count[1];
        factor /= phase[1];
    }
    else if (j >= op.count[1])
    {
        j -= op.count[1];
        factor *= phase[1];
    }
    auto s = slot(i, j, k);
    return factor * (c == 3 ? divergence[s] : curls[3 * s + c]);
}
PetscScalar MatrixFree::difference(const PetscScalar *v, int c, int i, int j, int k, int axis, bool plus,
                                   bool weighted) const
{
    std::array<int, 3> n{i, j, k};
    int at = n[axis];
    n[axis] += plus ? 1 : -1;
    auto center = value(v, c, i, j, k, weighted), neighbor = value(v, c, n[0], n[1], n[2], weighted);
    return plus ? forward[axis][at] * (neighbor - center) : backward[axis][at] * (center - neighbor);
}
PetscScalar MatrixFree::intermediateDifference(int c, int i, int j, int k, int axis, bool plus) const
{
    std::array<int, 3> n{i, j, k};
    int at = n[axis];
    n[axis] += plus ? 1 : -1;
    auto center = intermediate(c, i, j, k), neighbor = intermediate(c, n[0], n[1], n[2]);
    return plus ? forward[axis][at] * (neighbor - center) : backward[axis][at] * (center - neighbor);
}
PetscErrorCode MatrixFree::apply(Vec x, Vec y, bool corrected, bool sourceOnly)
{
    PetscFunctionBeginUser;
    // PETSc may supply ordinary vectors (e.g. Krylov work vectors). Keep one
    // owned ghost buffer rather than requiring every Krylov vector to have halos.
    PetscCall(VecCopy(x, layout));
    PetscCall(VecGhostUpdateBegin(layout, INSERT_VALUES, SCATTER_FORWARD));
    PetscCall(VecGhostUpdateEnd(layout, INSERT_VALUES, SCATTER_FORWARD));
    Vec local;
    const PetscScalar *in;
    PetscScalar *out;
    PetscCall(VecGhostGetLocalForm(layout, &local));
    PetscCall(VecGetArrayRead(local, &in));
    PetscCall(VecGetArray(y, &out));
    const int nx = op.count[0], ny = op.count[1], begin = std::max(0, zBegin - 1),
              end = std::min(op.count[2], zEnd + 1);
    // H at the lower halo and divergence at the upper halo need only one E halo.
    // Other halo intermediates are unused, so no second communication is necessary.
#pragma omp parallel for collapse(2) num_threads(op.p.threads) if (localCells > 2048)
    for (int k = begin; k < end; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i)
            {
                int s = slot(i, j, k);
                if (!sourceOnly)
                    for (int c = 0; c < 3; ++c)
                    {
                        int a = (c + 1) % 3, b = (c + 2) % 3;
                        curls[3 * s + c] =
                            difference(in, b, i, j, k, a, true) - difference(in, a, i, j, k, b, true);
                    }
                if (corrected)
                {
                    PetscScalar q = 0;
                    // The eliminated lower tangential PEC rows must not enter the divergence.
                    // q=0 on that plane makes D curl^- curl^+ = 0 on all retained scalar rows.
                    if (k > 0)
                        for (int c = 0; c < 3; ++c)
                            q += difference(in, c, i, j, k, c, false, !sourceOnly);
                    divergence[s] = q * nodeInverse[s];
                }
            }
    const auto k2 = PetscReal(op.k0 * op.k0);
#pragma omp parallel for collapse(2) num_threads(op.p.threads) if (localCells > 2048)
    for (int k = zBegin; k < zEnd; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i)
                for (int c = 0; c < 3; ++c)
                {
                    int local = 3 * ((k - zBegin) * plane + j * nx + i) + c;
                    PetscScalar v = in[local];
                    if (c < 2 && k == 0)
                    {
                        out[local] = v;
                        continue;
                    }
                    if (sourceOnly)
                        out[local] = v + (corrected ? intermediateDifference(3, i, j, k, c, true) / k2
                                                    : PetscScalar(0));
                    else
                    {
                        int a = (c + 1) % 3, b = (c + 2) % 3;
                        out[local] = intermediateDifference(b, i, j, k, a, false) -
                                     intermediateDifference(a, i, j, k, b, false) -
                                     k2 * epsilon(c, i, j, k) * v;
                        if (corrected)
                            out[local] -= intermediateDifference(3, i, j, k, c, true);
                    }
                }
    PetscCall(VecRestoreArray(y, &out));
    PetscCall(VecRestoreArrayRead(local, &in));
    PetscCall(VecGhostRestoreLocalForm(layout, &local));
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode MatrixFree::diagonal(Vec d)
{
    PetscFunctionBeginUser;
    PetscScalar *out;
    PetscCall(VecGetArray(d, &out));
    for (int k = zBegin; k < zEnd; ++k)
        for (int j = 0; j < op.count[1]; ++j)
            for (int i = 0; i < op.count[0]; ++i)
                for (int c = 0; c < 3; ++c)
                {
                    int n = op.index({i, j, k}), offset = 3 * (n - zBegin * plane) + c;
                    if (op.count[0] == 1 || op.count[1] == 1)
                    {
                        auto row = op.row(c, n, continuity);
                        out[offset] = PetscScalar(row[3 * n + c]);
                        continue;
                    }
                    if (c < 2 && k == 0)
                    {
                        out[offset] = 1;
                        continue;
                    }
                    std::array<int, 3> xyz{i, j, k};
                    PetscScalar diagonal = -PetscReal(op.k0 * op.k0) * epsilon(c, i, j, k);
                    for (int a = 0; a < 3; ++a)
                        if (a != c)
                        {
                            int at = xyz[a], prev = (at + op.count[a] - 1) % op.count[a];
                            diagonal += backward[a][at] * (forward[a][at] + forward[a][prev]);
                        }
                    if (continuity)
                    {
                        int at = xyz[c];
                        auto next = xyz;
                        next[c] = (at + 1) % op.count[c];
                        PetscScalar center =
                            k > 0 ? backward[c][at] * nodeInverse[slot(i, j, k)] : PetscScalar(0);
                        PetscScalar neighbor =
                            (c == 2 && k == op.count[2] - 1)
                                ? PetscScalar(0)
                                : backward[c][next[c]] * nodeInverse[slot(next[0], next[1], next[2])];
                        if (next[2] == 0)
                            neighbor = 0;
                        diagonal += epsilon(c, i, j, k) * forward[c][at] * (center + neighbor);
                    }
                    out[offset] = diagonal;
                }
    PetscCall(VecRestoreArray(d, &out));
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode MatrixFree::shell(Mat *a)
{
    PetscFunctionBeginUser;
    PetscCall(MatCreateShell(PETSC_COMM_WORLD, 3 * localCells, 3 * localCells, 3 * op.N, 3 * op.N, this, a));
    PetscCall(MatShellSetOperation(*a, MATOP_MULT, reinterpret_cast<void (*)(void)>(multiply)));
    PetscCall(MatShellSetOperation(*a, MATOP_GET_DIAGONAL, reinterpret_cast<void (*)(void)>(getDiagonal)));
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace mvz::studio
