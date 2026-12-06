#ifndef GRID_2D_HPP
#define GRID_2D_HPP

#include "Grid.hpp"
#include <Eigen/Dense>
#include <functional>

/**
 * @brief 2D grid of Nx x Ny interior points on [0, Lx] x [0, Ly].
 *
 * Point (i, j), with 0 <= i < Nx and 0 <= j < Ny, sits at
 * x = (i + 1) hx, y = (j + 1) hy, and is stored at index i + j * Nx
 * (x varies fastest).
 */
class Grid2D : public Grid
{
public:
    Grid2D(int Nx, int Ny, double Lx, double Ly);

    /// Number of unknowns, Nx * Ny.
    int GetNumberOfUnknowns() const;

    /// Total number of points
    int GetNumberOfPoints() const;

    /// Position of point (i, j) in a vector.
    int GetGridIndex(int i, int j) const;

    /// Position of interior point (i, j) in a vector.
    int GetIndex(int i, int j) const;

    /// Samples f at every point.
    Eigen::VectorXd DiscretizeGrid(std::function<double(double x, double y)> &f) const;

    /// Samples f at every interior point.
    Eigen::VectorXd Discretize(std::function<double(double x, double y)> &f) const;

    /// Next coarser grid for multigrid. Requires Nx, Ny odd; coarse point I sits on fine point 2I + 1.
    Grid2D Coarsen() const;
};

#endif
