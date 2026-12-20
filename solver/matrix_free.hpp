#pragma once
#include "yee.hpp"
#include <petscksp.h>

namespace mvz::studio
{
// Z-slab decomposition. Only one input halo plane per neighbor is exchanged.
// The two local stencil passes need no global field or assembled curl-curl matrix.
class MatrixFree
{
  public:
    const YeeOperator &op;
    int zBegin = 0, zEnd = 0, plane = 0, localCells = 0;
    bool continuity;
    Vec layout = nullptr;
    std::vector<PetscScalar> eps, nodeInverse, curls, divergence;
    explicit MatrixFree(const YeeOperator &, bool);
    ~MatrixFree();
    MatrixFree(const MatrixFree &) = delete;
    MatrixFree &operator=(const MatrixFree &) = delete;
    PetscErrorCode apply(Vec, Vec, bool corrected, bool sourceOnly = false);
    PetscErrorCode diagonal(Vec);
    PetscErrorCode shell(Mat *);
    PetscScalar epsilon(int c, int i, int j, int k) const;

  private:
    std::array<std::vector<PetscScalar>, 3> forward, backward;
    std::array<PetscScalar, 3> phase;
    int slot(int i, int j, int k) const
    {
        return i + op.count[0] * j + plane * (k - zBegin + 1);
    }
    PetscScalar value(const PetscScalar *, int c, int i, int j, int k, bool weighted = false) const;
    PetscScalar intermediate(int c, int i, int j, int k) const;
    PetscScalar difference(const PetscScalar *, int c, int i, int j, int k, int axis, bool plus,
                           bool weighted = false) const;
    PetscScalar intermediateDifference(int c, int i, int j, int k, int axis, bool plus) const;
};
} // namespace mvz::studio
