#ifndef POISSON_3D_HPP
#define POISSON_3D_HPP

#include "Poisson.hpp"
#include "../Grid/Grid3D.hpp"

/**
 * \brief 3D Poisson problem on a Grid3D, defined by an exact solution u and \f$f = -\Delta u\f$.
 * \note Part of the unfinished 3D extension: there is no 3D operator to solve it with yet.
 */
class Poisson3D : public Poisson
{
private:
    // Variables
    /// Grid of the problem (not owned).
    const Grid3D &mGrid;
    /// Exact solution u(x, y, z).
    std::function<double(double x, double y, double z)> mFuncExactSolution;
    /// Right-hand side f(x, y, z).
    std::function<double(double x, double y, double z)> mFuncF;

public:
    // Constructor
    /**
     * \brief Samples u_exact and f at the interior points of grid.
     * \param grid Grid of the problem, which must outlive the object.
     * \param u_exact Exact solution, zero on the boundary.
     * \param f Right-hand side, \f$f = -\Delta u\f$.
     */
    Poisson3D(
        const Grid3D &grid,
        std::function<double(double x, double y, double z)> u_exact,
        std::function<double(double x, double y, double z)> f);
};

#endif