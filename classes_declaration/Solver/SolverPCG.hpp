#ifndef SOLVER_PCG_HPP
#define SOLVER_PCG_HPP

#include "Solver.hpp"
#include "../Preconditioner/Preconditioner.hpp"

class SolverPCG : public Solver
{
private:
    // Variables
    Preconditioner &mPrecond;

    // Constructor
    SolverPCG(double tol, int iter, Preconditioner &mPrecond);

    // Methods
    Eigen::VectorXd Solve(const LinearOperator &A, const Eigen::VectorXd f) const override;
};

#endif