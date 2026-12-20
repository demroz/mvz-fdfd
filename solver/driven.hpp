#pragma once
#include "project.hpp"
namespace mvz::studio
{
// PETSc must be initialized; all ranks call collectively. Rank zero writes output.
int solveDriven(const Project &, const QString &output);
} // namespace mvz::studio
