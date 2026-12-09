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
    // Variables
    int mNz;
    double mLz;
    double mHz;

public:
    // Constructor
    Grid3D(int Nx, int Ny, int Nz, double Lx, double Ly, double Lz);

    // Methods
    int GetNz() const;
    double GetLz() const;
    double GetHz() const;
    int GetNumberOfUnknowns() const;
    int GetIndex(int i, int j, int l) const;
    Eigen::VectorXd Discretize(std::function<double(double x, double y, double z)> f) const;
    Grid3D Coarsen() const;
};

#endif
