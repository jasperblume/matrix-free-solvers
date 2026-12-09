#include "Jacobi.hpp"

// *******************
// *** Constructor ***
// *******************

// Specific constructor
Jacobi::Jacobi(const Eigen::VectorXd &invdiagA)
    : mInvDiag(invdiagA)
{
}

// *******************
// ***** Methods *****
// *******************

// Apply the preconditioner to the residual
Eigen::VectorXd Jacobi::ApplyPrecond(const Eigen::VectorXd &r) const
{
    Eigen::VectorXd precond = mInvDiag.cwiseProduct(r);
    return precond;
}
