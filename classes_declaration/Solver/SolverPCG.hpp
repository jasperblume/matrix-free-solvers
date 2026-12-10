#ifndef SOLVER_PCG_HPP
#define SOLVER_PCG_HPP

#include "Solver.hpp"
#include "../Preconditioner/Preconditioner.hpp"

/**
 * \brief Preconditioned conjugate gradient method.
 *
 * The CG iteration with an SPD preconditioner M (Jacobi or MultiGrid). The
 * stopping test is the same relative residual as for CG, so the iteration
 * counts of different preconditioners can be compared.
 * \warning The solver keeps a reference to the preconditioner, which must outlive it.
 */
class SolverPCG : public Solver
{
private:
    // Variables
    /// Preconditioner (not owned).
    const Preconditioner &mPrecond;

public:
    // Constructor
    /**
     * \param tol Tolerance on the relative residual, positive.
     * \param iter Iteration limit, at least 1.
     * \param Precond SPD preconditioner, which must outlive the solver.
     */
    SolverPCG(const double &tol, const int &iter, const Preconditioner &Precond);

    // Methods
    /// Runs PCG from u = 0; see Solver::Solve().
    Eigen::VectorXd Solve(const LinearOperator &A, const Eigen::VectorXd &f) override;
};

#endif