#ifndef GRID_2D_HPP
#define GRID_2D_HPP

#include "Grid.hpp"
#include <Eigen/Dense>
#include <functional>

/**
 * \brief 2D grid of Nx x Ny interior points on [0, Lx] x [0, Ly].
 *
 * Point (i, j), with 0 <= i < Nx and 0 <= j < Ny, sits at
 * x = (i + 1) hx, y = (j + 1) hy, and is stored at index i + j * Nx
 * (x varies fastest).
 *
 * For multigrid, the grid also knows its next coarser grid (Coarsen()) and
 * how to move vectors between the two (Restrict() and Prolongate()).
 */
class Grid2D : public Grid
{
public:
    // Constructor
    /**
     * \brief Grid of Nx x Ny interior points on [0, Lx] x [0, Ly].
     * \throws std::invalid_argument if Nx, Ny < 1 or Lx, Ly <= 0.
     */
    Grid2D(int Nx, int Ny, double Lx, double Ly);

    // Methods
    /// Number of unknowns, Nx * Ny.
    int GetNumberOfUnknowns() const;

    /**
     * \brief Position of point (i, j) in a vector, i + j * Nx.
     * \note There is no bounds check: LinearOperator2D computes the index of
     * neighbours outside the grid and discards them at the boundary.
     */
    int GetIndex(int i, int j) const;

    /// Samples f at every interior point.
    Eigen::VectorXd Discretize(const std::function<double(double x, double y)> &f) const;

    /// True if Nx and Ny are odd and at least 3, so that Coarsen() is defined.
    bool CanCoarsen() const;

    /**
     * \brief Next coarser grid for multigrid. Requires Nx, Ny odd; coarse point I sits on fine point 2I + 1.
     *
     * The coarse grid has (Nx - 1) / 2 x (Ny - 1) / 2 points and twice the spacing.
     * \throws std::logic_error if CanCoarsen() is false.
     */
    Grid2D Coarsen() const;

    /**
     * \brief Full-weighting restriction R of a vector on this grid to the grid Coarsen().
     *
     * Coarse point (I, J) takes a weighted average of the 3 x 3 fine points around
     * (2I + 1, 2J + 1), with stencil
     * \f[
     *   \frac{1}{16} \begin{pmatrix} 1 & 2 & 1 \\ 2 & 4 & 2 \\ 1 & 2 & 1 \end{pmatrix}.
     * \f]
     * \param fine Vector with GetNumberOfUnknowns() entries.
     * \return Vector with Coarsen().GetNumberOfUnknowns() entries.
     */
    Eigen::VectorXd Restrict(const Eigen::VectorXd &fine) const;

    /**
     * \brief Bilinear interpolation P of a vector on the grid Coarsen() to this grid.
     *
     * Fine points on a coarse point copy its value, points between two coarse
     * points take their mean and the remaining points the mean of four; the
     * boundary counts as zero. P is 4 times the transpose of Restrict(), which
     * keeps the multigrid V-cycle symmetric.
     * \param coarse Vector with Coarsen().GetNumberOfUnknowns() entries.
     * \return Vector with GetNumberOfUnknowns() entries.
     */
    Eigen::VectorXd Prolongate(const Eigen::VectorXd &coarse) const;
};

#endif
