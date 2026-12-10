#include "SolverPCG.hpp"

// *******************
// *** Constructor ***
// *******************

// Specific constructor
SolverPCG::SolverPCG(const double &tol, const int &iter, const Preconditioner &precond)
    : mPrecond(precond)
{
    SetmTol(tol);
    SetmMaxIter(iter);
}

// *******************
// ***** Methods *****
// *******************

// Iterative preconditioned conjugate gradient algorithm to approximate u
Eigen::VectorXd SolverPCG::Solve(const LinearOperator &A, const Eigen::VectorXd &f)
{
    int maxIter = GetmMaxIter();
    double tol = GetmTol();
    int unknowns = f.size();
    const Preconditioner &precond = mPrecond;

    Eigen::VectorXd u_old = Eigen::VectorXd::Zero(unknowns);

    // f = 0 has the solution u = 0; dividing by ||f|| below would give NaN
    if (f.norm() == 0.0)
    {
        RecordResult(0, 0.0);
        return u_old;
    }

    Eigen::VectorXd u_new = Eigen::VectorXd::Zero(unknowns);

    Eigen::VectorXd res_old = f - A.ComputeMatVectProduct(u_old);
    Eigen::VectorXd res_new = Eigen::VectorXd::Zero(unknowns);

    Eigen::VectorXd z_old = precond.ApplyPrecond(res_old);
    Eigen::VectorXd z_new = Eigen::VectorXd::Zero(unknowns);

    Eigen::VectorXd dir_old = z_old;
    Eigen::VectorXd dir_new = Eigen::VectorXd::Zero(unknowns);

    Eigen::VectorXd y = Eigen::VectorXd::Zero(unknowns);

    double alpha = 0;
    double beta = 0;

    double err = res_old.norm() / f.norm();

    int i = 0;

    while ((err > tol) && (i < maxIter))
    {
        y = A.ComputeMatVectProduct(dir_old);

        alpha = res_old.dot(z_old) / dir_old.dot(y);

        u_new = u_old + alpha * dir_old;

        res_new = res_old - alpha * y;
        z_new = precond.ApplyPrecond(res_new);

        beta = res_new.dot(z_new) / res_old.dot(z_old);
        dir_new = z_new + beta * dir_old;

        err = res_new.norm() / f.norm();

        u_old = u_new;
        res_old = res_new;
        z_old = z_new;
        dir_old = dir_new;

        i++;
    }
    RecordResult(i, err);
    return u_old;
}