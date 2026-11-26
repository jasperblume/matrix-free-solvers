#ifndef GRID_2D_HPP
#define GRID_2D_HPP

#include <Eigen/Dense>
#include <functional>
#include "Grid.hpp"

class Grid2D : public Grid
{
public:
    // Constructor
    Grid2D(int Nx, int Ny, double Lx, double Ly);

    // Methods
    Eigen::VectorXd Discretize(std::function<double(double x, double y)> f) const;
    int GetIndex(int i, int j) const;
};

#endif