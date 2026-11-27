#ifndef POISSON_2D_HPP
#define POISSON_2D_HPP

#include "../Grid/Grid2D.hpp"
#include <Eigen/Dense>
#include <functional>

class Poisson2D
{
private:
    // Variables
    const Grid2D &mGrid;
    std::function<double(double x, double y)> mFuncExactSolution;
    std::function<double(double x, double y)> mFuncF;
    const Eigen::VectorXd mExactSolution;
    const Eigen::VectorXd mF;

public:
    // Constructor
    Poisson2D(
        Grid2D grid,
        std::function<double(double x, double y)> u_exact,
        std::function<double(double x, double y)> f);

    // Methods
    const Eigen::VectorXd &GetExactSolution() const;
    const Eigen::VectorXd &GetRightHandSide() const;
};

#endif