#ifndef SOLVER_CG_HPP
#define SOLVER_CG_HPP

#include "Solver.hpp"

/**
 * \brief Conjugate gradient method for symmetric positive definite operators.
 *
 * Each iteration costs one product with A and a few vector operations. For
 * the Poisson problem the iteration count grows like
 * \f$\sqrt{\kappa(A)} = O(1/h)\f$: it doubles each time h is halved.
 */
class SolverCG : public Solver
{
public:
    // Constructor
    /**
     * \param tol Tolerance on the relative residual, positive.
     * \param iter Iteration limit, at least 1.
     */
    SolverCG(const double &tol, const int &iter);

    // Methods
    /// Runs CG from u = 0; see Solver::Solve().
    Eigen::VectorXd Solve(const LinearOperator &A, const Eigen::VectorXd &f) override;
};

#endif