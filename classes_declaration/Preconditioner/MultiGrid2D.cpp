#include "MultiGrid2D.hpp"

// *******************
// *** Constructor ***
// *******************

// Build the grid hierarchy, rediscretize the operator on every level, factorize the coarsest
MultiGrid2D::MultiGrid2D(const Grid2D &fineGrid, int smoothingSteps, double smoothingWeight)
    : MultiGrid(smoothingSteps, smoothingWeight)
{
    // Coarsen while the next grid keeps at least 3 points in each direction.
    // Grids that are one point wide are never built; the coarsest one
    // (3 x 3 when Nx = Ny = 2^k - 1) is solved directly.
    mGrids.push_back(std::make_unique<Grid2D>(fineGrid));
    while (mGrids.back()->CanCoarsen() && mGrids.back()->GetNx() >= 7 && mGrids.back()->GetNy() >= 7)
    {
        mGrids.push_back(std::make_unique<Grid2D>(mGrids.back()->Coarsen()));
    }

    for (const auto &grid : mGrids)
    {
        mOperators.push_back(std::make_unique<LinearOperator2D>(*grid));
        AddLevel(*mOperators.back());
    }

    FactorizeCoarsestLevel();
}

// *******************
// ***** Methods *****
// *******************

// Get the grid of a level
const Grid2D &MultiGrid2D::GetGrid(int level) const
{
    return *mGrids.at(level);
}

// Restrict from a level to the next coarser one
Eigen::VectorXd MultiGrid2D::Restrict(int level, const Eigen::VectorXd &fine) const
{
    return mGrids[level]->Restrict(fine);
}

// Interpolate from the next coarser level to a level
Eigen::VectorXd MultiGrid2D::Prolongate(int level, const Eigen::VectorXd &coarse) const
{
    return mGrids[level]->Prolongate(coarse);
}
