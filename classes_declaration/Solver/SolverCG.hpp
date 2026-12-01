#ifndef SOLVER_CG_HPP
#define SOLVER_CG_HPP

#include "Solver.hpp"

class SolverCG : public Solver
{
public:
    // Constructor
    SolverCG(const double &tol, const int &iter);

    // Methods
    Eigen::VectorXd Solve(const LinearOperator &A, const Eigen::VectorXd &f) const override;
};

#endif