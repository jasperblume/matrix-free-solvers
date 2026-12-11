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
    // Constructors
    Grid2D(int Nx, int Ny, double Lx, double Ly);

    // Methods
    int GetNumberOfUnknowns() const;
    int GetIndex(int i, int j) const;
    Eigen::VectorXd Discretize(const std::function<double(double x, double y)> &f) const;
    int GetMaxDim() const override;
    bool CanCoarsen() const;
};

#endif