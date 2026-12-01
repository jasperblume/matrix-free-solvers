#ifndef POISSON_2D_HPP
#define POISSON_2D_HPP

#include "Poisson.hpp"
#include "../Grid/Grid2D.hpp"

class Poisson2D : public Poisson
{
private:
    // Variables
    const Grid2D &mGrid;
    std::function<double(double x, double y)> mFuncExactSolution;
    std::function<double(double x, double y)> mFuncF;

public:
    // Constructor
    Poisson2D(
        const Grid2D &grid,
        std::function<double(double x, double y)> u_exact,
        std::function<double(double x, double y)> f);
};

#endif