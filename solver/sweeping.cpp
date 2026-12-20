#include "sweeping.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace mvz::studio
{
namespace
{
void check(PetscErrorCode e)
{
    if (e)
        throw std::runtime_error("PETSc error " + std::to_string(e));
}
}
SweepingPreconditioner::Factor::~Factor()
{
    VecDestroy(&solution);
    VecDestroy(&rhs);
    KSPDestroy(&solver);
    MatDestroy(&matrix);
}
SweepingPreconditioner::SweepingPreconditioner(const YeeOperator &op, bool continuity, double absorption)
    : op_(op), continuity_(continuity), plane_(op.count[0] * op.count[1]), nz_(op.count[2]),
      lowerCoupling_(nz_), upperCoupling_(nz_), work_(3 * plane_), forward_(3 * plane_ * nz_),
      result_(3 * plane_ * nz_)
{
    if (absorption <= 0 || !std::isfinite(absorption))
        throw std::runtime_error("The sweeping preconditioner requires positive sweep absorption.");
    factors_.reserve(nz_);
    for (int k = 0; k < nz_; ++k)
    {
        auto f = std::make_unique<Factor>();
        f->lower = std::max(0, k - 1);
        const int layers = k == 0 ? 1 : 2;
        f->dimension = 3 * plane_ * layers;
        check(MatCreateSeqAIJ(PETSC_COMM_SELF, f->dimension, f->dimension, 40, nullptr, &f->matrix));
        check(MatSetOption(f->matrix, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
        for (int layer = 0; layer < layers; ++layer)
        {
            const int globalZ = f->lower + layer;
            const bool absorb = k > 0 && layer == 0;
            for (int nxy = 0; nxy < plane_; ++nxy)
            {
                const int n = nxy + plane_ * globalZ;
                for (int c = 0; c < 3; ++c)
                {
                    const PetscInt row = 3 * (layer * plane_ + nxy) + c;
                    auto stencil = op_.row(c, n, continuity_);
                    PetscInt cols[64];
                    PetscScalar values[64];
                    PetscInt count = 0;
                    for (auto [global, value] : stencil)
                    {
                        const int component = global % 3;
                        const int cell = global / 3;
                        const int z = cell / plane_;
                        if (z < f->lower || z >= f->lower + layers)
                            continue;
                        const int xy = cell % plane_;
                        cols[count] = 3 * ((z - f->lower) * plane_ + xy) + component;
                        values[count++] = PetscScalar(value);
                    }
                    if (absorb && !op_.constrained(c, n))
                    {
                        C eps = op_.epsilon(c, n);
                        values[count] = PetscScalar(C(0, -absorption * op_.k0 * op_.k0 * std::abs(eps)));
                        cols[count++] = row;
                    }
                    check(MatSetValues(f->matrix, 1, &row, count, cols, values, ADD_VALUES));
                }
            }
        }
        check(MatAssemblyBegin(f->matrix, MAT_FINAL_ASSEMBLY));
        check(MatAssemblyEnd(f->matrix, MAT_FINAL_ASSEMBLY));
        check(KSPCreate(PETSC_COMM_SELF, &f->solver));
        check(KSPSetOperators(f->solver, f->matrix, f->matrix));
        check(KSPSetType(f->solver, KSPPREONLY));
        PC pc;
        check(KSPGetPC(f->solver, &pc));
        check(PCSetType(pc, PCLU));
        check(KSPSetUp(f->solver));
        check(VecCreateSeq(PETSC_COMM_SELF, f->dimension, &f->rhs));
        check(VecDuplicate(f->rhs, &f->solution));
        factors_.push_back(std::move(f));
    }
    for (int k = 0; k < nz_; ++k)
    {
        auto &lo = lowerCoupling_[k];
        auto &up = upperCoupling_[k];
        lo.resize(3 * plane_);
        up.resize(3 * plane_);
        for (int xy = 0; xy < plane_; ++xy)
        {
            int n = xy + k * plane_;
            for (int c = 0; c < 3; ++c)
            {
                int row = 3 * xy + c;
                for (auto [global, value] : op_.row(c, n, continuity_))
                {
                    int z = (global / 3) / plane_;
                    int col = 3 * ((global / 3) % plane_) + global % 3;
                    if (z == k - 1)
                        lo[row].emplace_back(col, PetscScalar(value));
                    else if (z == k + 1)
                        up[row].emplace_back(col, PetscScalar(value));
                }
            }
        }
    }
}
SweepingPreconditioner::~SweepingPreconditioner() = default;
void SweepingPreconditioner::applyCoupling(const std::vector<std::vector<Entry>> &matrix,
                                           const PetscScalar *x, PetscScalar *y) const
{
    std::fill(y, y + 3 * plane_, PetscScalar(0));
    for (int row = 0; row < 3 * plane_; ++row)
        for (auto [col, value] : matrix[row])
            y[row] += value * x[col];
}
PetscErrorCode SweepingPreconditioner::solveSchur(int k, const PetscScalar *rhs, PetscScalar *out)
{
    PetscFunctionBeginUser;
    auto &f = *factors_[k];
    PetscScalar *b = nullptr;
    PetscCall(VecSet(f.rhs, 0));
    PetscCall(VecGetArray(f.rhs, &b));
    const int upperOffset = f.dimension - 3 * plane_;
    std::copy(rhs, rhs + 3 * plane_, b + upperOffset);
    PetscCall(VecRestoreArray(f.rhs, &b));
    PetscCall(KSPSolve(f.solver, f.rhs, f.solution));
    const PetscScalar *x = nullptr;
    PetscCall(VecGetArrayRead(f.solution, &x));
    std::copy(x + upperOffset, x + f.dimension, out);
    PetscCall(VecRestoreArrayRead(f.solution, &x));
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode SweepingPreconditioner::apply(Vec input, Vec output)
{
    PetscFunctionBeginUser;
    const PetscScalar *b = nullptr;
    PetscScalar *x = nullptr;
    PetscCall(VecGetArrayRead(input, &b));
    PetscCall(VecGetArray(output, &x));
    const int block = 3 * plane_;
    for (int k = 0; k < nz_; ++k)
    {
        const PetscScalar *bk = b + k * block;
        if (k == 0)
            std::copy(bk, bk + block, work_.begin());
        else
        {
            applyCoupling(lowerCoupling_[k], result_.data() + (k - 1) * block, work_.data());
            for (int j = 0; j < block; ++j)
                work_[j] = bk[j] - work_[j];
        }
        PetscCall(solveSchur(k, work_.data(), forward_.data() + k * block));
        std::copy(forward_.data() + k * block, forward_.data() + (k + 1) * block,
                  result_.data() + k * block);
    }
    for (int k = nz_ - 2; k >= 0; --k)
    {
        applyCoupling(upperCoupling_[k], result_.data() + (k + 1) * block, work_.data());
        PetscCall(solveSchur(k, work_.data(), forward_.data() + k * block));
        for (int j = 0; j < block; ++j)
            result_[k * block + j] -= forward_[k * block + j];
    }
    std::copy(result_.begin(), result_.end(), x);
    PetscCall(VecRestoreArray(output, &x));
    PetscCall(VecRestoreArrayRead(input, &b));
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode SweepingPreconditioner::shellApply(PC pc, Vec x, Vec y)
{
    PetscFunctionBeginUser;
    SweepingPreconditioner *sweep = nullptr;
    PetscCall(PCShellGetContext(pc, &sweep));
    PetscCall(sweep->apply(x, y));
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace mvz::studio
