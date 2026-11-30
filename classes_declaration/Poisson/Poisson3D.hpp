#ifndef POISSON_3D_HPP
#define POISSON_3D_HPP

#include "Poisson.hpp"
#include "../Grid/Grid3D.hpp"

class Poisson3D : public Poisson
{
private:
    // Variables
    const Grid3D &mGrid;
    std::function<double(double x, double y, double z)> mFuncExactSolution;
    std::function<double(double x, double y, double z)> mFuncF;

public:
    // Constructor
    Poisson3D(
        const Grid3D &grid,
        std::function<double(double x, double y, double z)> u_exact,
        std::function<double(double x, double y, double z)> f);
};

#endif