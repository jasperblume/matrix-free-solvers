#include "Solver.hpp"

#include <stdexcept>

// *******************
// ***** Methods *****
// *******************

// Set the value of the tolerance private variable
void Solver::SetmTol(const double &tol)
{
    // Written as !(tol > 0) so that NaN is rejected too
    if (!(tol > 0.0))
    {
        throw std::invalid_argument("Solver: the tolerance must be positive");
    }
    mTol = tol;
}

// Set the value of the maximum number of iterations private variable
void Solver::SetmMaxIter(const int &iter)
{
    if (iter < 1)
    {
        throw std::invalid_argument("Solver: the maximum number of iterations must be at least 1");
    }
    mMaxIter = iter;
}

// Get the value of the tolerance private variable
double Solver::GetmTol() const
{
    return mTol;
}

// Get the value of the maximum number of iterations private variable
int Solver::GetmMaxIter() const
{
    return mMaxIter;
}

// Store the outcome of the last solve
void Solver::RecordResult(int iterations, double relativeResidual)
{
    mNumberOfIterations = iterations;
    mRelativeResidual = relativeResidual;
}

// Get the number of iterations of the last solve
int Solver::GetNumberOfIterations() const
{
    return mNumberOfIterations;
}

// Get the relative residual ||f - A u|| / ||f|| reached by the last solve
double Solver::GetRelativeResidual() const
{
    return mRelativeResidual;
}

// Check whether the last solve reached the tolerance
bool Solver::HasConverged() const
{
    return mRelativeResidual <= mTol;
}
