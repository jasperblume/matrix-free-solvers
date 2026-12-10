#ifndef POISSON_2D_HPP
#define POISSON_2D_HPP

#include "Poisson.hpp"
#include "../Grid/Grid2D.hpp"

/**
 * \brief 2D Poisson problem on a Grid2D, defined by an exact solution u and \f$f = -\Delta u\f$.
 *
 * The constructor samples both functions at the interior points;
 * MakeManufacturedSolution() provides matching pairs.
 */
class Poisson2D : public Poisson
{
private:
    // Variables
    /// Grid of the problem (not owned).
    const Grid2D &mGrid;
    /// Exact solution u(x, y).
    std::function<double(double x, double y)> mFuncExactSolution;
    /// Right-hand side f(x, y).
    std::function<double(double x, double y)> mFuncF;

public:
    // Constructor
    /**
     * \brief Samples u_exact and f at the interior points of grid.
     * \param grid Grid of the problem, which must outlive the object.
     * \param u_exact Exact solution, zero on the boundary.
     * \param f Right-hand side, \f$f = -\Delta u\f$.
     */
    Poisson2D(
        const Grid2D &grid,
        std::function<double(double x, double y)> u_exact,
        std::function<double(double x, double y)> f);
};

#endif