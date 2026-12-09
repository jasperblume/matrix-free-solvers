#include "Poisson3D.hpp"

// *******************
// *** Constructor ***
// *******************

// Specific constructor
Poisson3D::Poisson3D(const Grid3D &grid,
                     std::function<double(double x, double y, double z)> u_exact,
                     std::function<double(double x, double y, double z)> f)
    : mGrid(grid),
      mFuncExactSolution(u_exact),
      mFuncF(f)
{
    SetExactSolution(grid.Discretize(u_exact));
    SetRightHandSide(grid.Discretize(f));
}