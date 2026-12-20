#pragma once
#include "yee.hpp"
#include <petscksp.h>
#include <memory>
#include <vector>

namespace mvz::studio
{
// Serial moving-absorber Schur approximation for the Yee-grid Maxwell operator.
// Each plane Schur inverse is represented by a two-plane sparse LU problem,
// with artificial absorption on the lower plane. This is a low-order approximation
// to the moving-PML construction; it does not coordinate-stretch a full local PML.
class SweepingPreconditioner
{
  public:
    SweepingPreconditioner(const YeeOperator &, bool continuity, double absorption);
    ~SweepingPreconditioner();
    SweepingPreconditioner(const SweepingPreconditioner &) = delete;
    SweepingPreconditioner &operator=(const SweepingPreconditioner &) = delete;
    PetscErrorCode apply(Vec, Vec);
    static PetscErrorCode shellApply(PC, Vec, Vec);

  private:
    struct Factor
    {
        int lower = 0;
        int dimension = 0;
        Mat matrix = nullptr;
        KSP solver = nullptr;
        Vec rhs = nullptr, solution = nullptr;
        ~Factor();
    };
    using Entry = std::pair<int, PetscScalar>;
    const YeeOperator &op_;
    bool continuity_;
    int plane_, nz_;
    std::vector<std::unique_ptr<Factor>> factors_;
    std::vector<std::vector<std::vector<Entry>>> lowerCoupling_, upperCoupling_;
    std::vector<PetscScalar> work_, forward_, result_;
    PetscErrorCode solveSchur(int, const PetscScalar *, PetscScalar *);
    void applyCoupling(const std::vector<std::vector<Entry>> &, const PetscScalar *, PetscScalar *) const;
};
} // namespace mvz::studio
