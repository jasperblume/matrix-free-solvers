#include "Solver.hpp"

// *******************
// ***** Methods *****
// *******************

// Set the value of the tolerance private variable
void Solver::SetmTol(const double &tol)
{
    mTol = tol;
}

// Set the value of the maximum number of iterations private variable
void Solver::SetmMaxIter(const int &iter)
{
    mMaxIter = iter;
}

// Get the value of the tolerance private variable
double Solver::GetmTol() const
{
    return mTol;
}

// Get the value of the maximum number of iterations private variable
double Solver::GetmMaxIter() const
{
    return mMaxIter;
}