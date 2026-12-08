#include "Jacobi.hpp"

// *******************
// *** Constructor ***
// *******************

Jacobi::Jacobi(const Eigen::VectorXd &invdiagA)
    : mInvDiag(invdiagA)
{
}

// *******************
// ***** Methods *****
// *******************

Eigen::VectorXd Jacobi::ApplyPrecond(const Eigen::VectorXd &r) const
{
    Eigen::VectorXd precond = mInvDiag.cwiseProduct(r);
    return precond;
}
