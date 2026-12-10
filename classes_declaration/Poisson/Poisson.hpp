#ifndef POISSON_HPP
#define POISSON_HPP

#include <Eigen/Dense>

/**
 * \brief Discrete Poisson problem \f$-\Delta u = f\f$: right-hand side and exact solution sampled on a grid.
 *
 * Base class of Poisson2D and Poisson3D, which do the sampling. The exact
 * solution is kept to measure the error of a computed solution.
 */
class Poisson
{
private:
    // Variables
    /// Exact solution at the interior points.
    Eigen::VectorXd mExactSolution;
    /// Right-hand side f at the interior points.
    Eigen::VectorXd mF;

protected:
    // Constructor
    /// Only derived classes may construct a Poisson problem.
    Poisson() = default;

    // Methods
    /// Stores the sampled exact solution.
    void SetExactSolution(const Eigen::VectorXd &v);
    /// Stores the sampled right-hand side.
    void SetRightHandSide(const Eigen::VectorXd &v);

public:
    // Destructor
    virtual ~Poisson() = default;

    // Methods
    /// Exact solution at the interior points, in the order of the grid's unknowns.
    const Eigen::VectorXd &GetExactSolution() const;
    /// Right-hand side at the interior points, in the order of the grid's unknowns.
    const Eigen::VectorXd &GetRightHandSide() const;
};

#endif