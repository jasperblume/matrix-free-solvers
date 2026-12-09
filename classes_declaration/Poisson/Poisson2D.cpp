#include "Poisson2D.hpp"

// *******************
// *** Constructor ***
// *******************

// Specific constructor
Poisson2D::Poisson2D(const Grid2D &grid,
                     std::function<double(double x, double y)> u_exact,
                     std::function<double(double x, double y)> f)
    : mGrid(grid),
      mFuncExactSolution(u_exact),
      mFuncF(f)
{
    SetExactSolution(grid.Discretize(u_exact));
    SetRightHandSide(grid.Discretize(f));
}