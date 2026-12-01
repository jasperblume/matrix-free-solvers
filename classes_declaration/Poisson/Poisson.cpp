#include "Poisson.hpp"

// *******************
// ***** Methods *****
// *******************

// Set the value of the exact solution vector
void Poisson::SetExactSolution(const Eigen::VectorXd &v)
{
    mExactSolution = v;
}

// Set the value of the right hand side vector
void Poisson::SetRightHandSide(const Eigen::VectorXd &v)
{
    mF = v;
}

// Get the vector of the exact solution
const Eigen::VectorXd &Poisson::GetExactSolution() const
{
    return mExactSolution;
}

// Get the vector of the right hand side
const Eigen::VectorXd &Poisson::GetRightHandSide() const
{
    return mF;
}