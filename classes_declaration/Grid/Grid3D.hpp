#ifndef GRID_3D_HPP
#define GRID_3D_HPP

#include "Grid.hpp"
#include <Eigen/Dense>
#include <functional>

/**
 * @brief 3D grid of Nx x Ny x Nz interior points on [0, Lx] x [0, Ly] x [0, Lz].
 *
 * Point (i, j, l) sits at x = (i + 1) hx, y = (j + 1) hy, z = (l + 1) hz,
 * and is stored at index i + Nx * (j + Ny * l) (x fastest, then y).
 */
class Grid3D : public Grid
{
private:
    int mNz;
    double mLz;
    double mHz;

public:
    Grid3D(int Nx, int Ny, int Nz, double Lx, double Ly, double Lz);

    int GetNz() const;
    double GetLz() const;
    double GetHz() const;

    /// Number of unknowns, Nx * Ny * Nz.
    int GetNumberOfUnknowns() const;

    /// Position of point (i, j, l) in a vector.
    int GetIndex(int i, int j, int l) const;

    /// Samples f at every interior point.
    Eigen::VectorXd Discretize(std::function<double(double x, double y, double z)> f) const;

    /// Next coarser grid for multigrid. Requires Nx, Ny, Nz odd; coarse point I sits on fine point 2I + 1.
    Grid3D Coarsen() const;
};

#endif
