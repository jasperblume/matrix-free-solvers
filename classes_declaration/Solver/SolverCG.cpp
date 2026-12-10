#include "SolverCG.hpp"

#include <iostream>

// *******************
// *** Constructor ***
// *******************

// Specific constructor
SolverCG::SolverCG(const double &tol, const int &iter)
{
    SetmTol(tol);
    SetmMaxIter(iter);
}

// *******************
// ***** Methods *****
// *******************

// Iterative conjugate gradient algorithm to approximate u
Eigen::VectorXd SolverCG::Solve(const LinearOperator &A, const Eigen::VectorXd &f) const
{
    int maxIter = GetmMaxIter();
    double tol = GetmTol();
    int unknowns = f.size();

    Eigen::VectorXd u_old = Eigen::VectorXd::Zero(unknowns);
    Eigen::VectorXd u_new = Eigen::VectorXd::Zero(unknowns);

    Eigen::VectorXd res_old = f - A.ComputeMatVectProduct(u_old);
    Eigen::VectorXd res_new = Eigen::VectorXd::Zero(unknowns);

    Eigen::VectorXd dir_old = res_old;
    Eigen::VectorXd dir_new = Eigen::VectorXd::Zero(unknowns);

    Eigen::VectorXd y = Eigen::VectorXd::Zero(unknowns);

    double alpha = 0;
    double beta = 0;

    double err = res_old.norm() / f.norm();

    int i = 0;

    while ((err > tol) && (i < maxIter))
    {
        y = A.ComputeMatVectProduct(dir_old);
        alpha = res_old.dot(res_old) / dir_old.dot(y);

        u_new = u_old + alpha * dir_old;
        res_new = res_old - alpha * y;

        beta = res_new.dot(res_new) / res_old.dot(res_old);
        dir_new = res_new + beta * dir_old;

        err = res_new.norm() / f.norm();
        // err = res_new.norm();

        u_old = u_new;
        res_old = res_new;
        dir_old = dir_new;

        i++;
    }
    std::cout << "i : " << i << std::endl;
    // std::cout << "err : " << err << std::endl;
    return u_old;
}