#ifndef SOLVER_PCG_HPP
#define SOLVER_PCG_HPP

#include "Solver.hpp"
#include "../Preconditioner/Preconditioner.hpp"

class SolverPCG : public Solver
{
private:
    // Variables
    const Preconditioner &mPrecond;

public:
    // Constructor
    SolverPCG(const double &tol, const int &iter, const Preconditioner &Precond);

    // Methods
    const Preconditioner &GetmPrecond() const;
    Eigen::VectorXd Solve(const LinearOperator &A, const Eigen::VectorXd &f) const;
};

#endif