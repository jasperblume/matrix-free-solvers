#ifndef MULTIGRID_2D_HPP
#define MULTIGRID_2D_HPP

#include "MultiGrid.hpp"
#include "../Grid/Grid2D.hpp"
#include "../LinearOperator/LinearOperator2D.hpp"
#include <memory>
#include <vector>

/**
 * \brief Geometric multigrid preconditioner for the 2D Poisson problem.
 *
 * Level 0 is the given grid, and each next level is Grid2D::Coarsen() of the
 * previous one for as long as Nx and Ny stay odd and the coarser grid keeps at
 * least 3 points in each direction. A grid with Nx = Ny = 2^k - 1 therefore
 * coarsens down to 3 x 3, where the system is solved directly. Every level
 * rediscretizes the 5-point Laplacian (LinearOperator2D) on its own grid, and
 * the grid transfers are Grid2D::Restrict() and Grid2D::Prolongate().
 *
 * Usage:
 * \code
 * Grid2D grid(127, 127, 1.0, 1.0);
 * LinearOperator2D A(grid);
 * MultiGrid2D multigrid(grid);
 * SolverPCG solver(1e-10, 1000, multigrid);
 * Eigen::VectorXd u = solver.Solve(A, f);
 * \endcode
 */
class MultiGrid2D : public MultiGrid
{
public:
    // Constructor
    /**
     * \brief Builds the grid hierarchy below fineGrid and factorizes the coarsest operator.
     * \param fineGrid Finest grid, copied.
     * \param smoothingSteps Damped Jacobi sweeps before and after each correction.
     * \param smoothingWeight Damping factor omega in (0, 1]. 0.8 damps high
     *        frequencies best for the 2D Laplacian with hx = hy.
     * \throws std::invalid_argument if a smoother parameter is out of range, or
     *         if Nx or Ny cannot be halved often enough for the coarsest grid
     *         to fit the direct solve.
     */
    explicit MultiGrid2D(const Grid2D &fineGrid, int smoothingSteps = 2, double smoothingWeight = 0.8);

    // Methods
    /// Grid of a level, 0 being the finest.
    const Grid2D &GetGrid(int level) const;

protected:
    /// Grid2D::Restrict() on the grid of `level`.
    Eigen::VectorXd Restrict(int level, const Eigen::VectorXd &fine) const override;
    /// Grid2D::Prolongate() on the grid of `level`.
    Eigen::VectorXd Prolongate(int level, const Eigen::VectorXd &coarse) const override;

private:
    // Variables
    /// Grids, finest first. Held through pointers because each LinearOperator2D keeps a reference to its grid.
    std::vector<std::unique_ptr<Grid2D>> mGrids;
    /// Rediscretized operator of each level. Declared after mGrids, so it is destroyed before the grids.
    std::vector<std::unique_ptr<LinearOperator2D>> mOperators;
};

#endif
