#ifndef POISSON_3D_HPP
#define POISSON_3D_HPP

#include "../Grid/Grid3D.hpp"
#include <Eigen/Dense>
#include <functional>

class Poisson3D
{
private:
    // Variables
    const Grid3D &mGrid;
    std::function<double(double x, double y, double z)> mFuncExactSolution;
    std::function<double(double x, double y, double z)> mFuncF;
    const Eigen::VectorXd mExactSolution;
    const Eigen::VectorXd mF;

public:
    // Constructor
    Poisson3D(
        Grid3D grid,
        std::function<double(double x, double y, double z)> u_exact,
        std::function<double(double x, double y, double z)> f);

    // Methods
    const Eigen::VectorXd &GetExactSolution() const;
    const Eigen::VectorXd &GetRightHandSide() const;
};

#endif