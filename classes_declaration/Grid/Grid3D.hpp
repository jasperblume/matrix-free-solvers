#ifndef GRID_3D_HPP
#define GRID_3D_HPP

#include "Grid.hpp"
#include <Eigen/Dense>
#include <functional>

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
    double GetHz() const;

    Eigen::VectorXd Discretize(std::function<double(double x, double y, double z)> f) const;
    int GetIndex(int i, int j, int l) const;
};

#endif