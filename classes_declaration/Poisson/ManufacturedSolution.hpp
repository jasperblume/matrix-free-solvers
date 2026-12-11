#ifndef MANUFACTURED_SOLUTION_HPP
#define MANUFACTURED_SOLUTION_HPP

#include <functional>
#include <string>
#include <vector>

/**
 * \brief Exact solution u and right-hand side \f$f = -\Delta u\f$ of a 2D test problem.
 *
 * Every u vanishes on the boundary of \f$[0, L_x] \times [0, L_y]\f$, as the
 * homogeneous Dirichlet condition of the discrete problem requires.
 */
struct ManufacturedSolution2D
{
    std::function<double(double x, double y)> u; ///< Exact solution.
    std::function<double(double x, double y)> f; ///< Right-hand side, \f$f = -\Delta u\f$.
};

/**
 * \brief Test problem by name.
 *
 * - `sine`: \f$u = \sin(\pi x / L_x) \sin(\pi y / L_y)\f$, the validation case of
 *   the project statement. Sampled on the grid it is an eigenvector of the
 *   discrete Laplacian, so CG converges on it in one iteration.
 * - `two-modes`: \f$u = \sin(\pi x / L_x) \sin(\pi y / L_y) + \tfrac{1}{2} \sin(2 \pi x / L_x) \sin(3 \pi y / L_y)\f$,
 *   two eigenvectors, so CG needs two iterations.
 * - `polynomial`: \f$u = x (L_x - x)\, y (L_y - y)\f$. The 5-point stencil is
 *   exact on it, so the discrete solution equals u at the grid points.
 *
 * \param name One of GetManufacturedSolutionNames().
 * \param Lx Length of the domain in x.
 * \param Ly Length of the domain in y.
 * \throws std::invalid_argument for an unknown name.
 */
ManufacturedSolution2D MakeManufacturedSolution(const std::string &name, double Lx, double Ly);

/// Names accepted by MakeManufacturedSolution().
std::vector<std::string> GetManufacturedSolutionNames();

#endif
