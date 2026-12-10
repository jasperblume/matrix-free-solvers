#include "MultiGrid.hpp"

#include <cassert>
#include <stdexcept>
#include <string>

// *******************
// *** Constructor ***
// *******************

// Specific constructor, checks the smoother parameters
MultiGrid::MultiGrid(int smoothingSteps, double smoothingWeight)
    : mSmoothingSteps(smoothingSteps), mSmoothingWeight(smoothingWeight)
{
    if (smoothingSteps < 1)
    {
        throw std::invalid_argument("MultiGrid: at least one smoothing step is needed");
    }
    // Written as !(w > 0) so that NaN is rejected too
    if (!(smoothingWeight > 0.0) || smoothingWeight > 1.0)
    {
        throw std::invalid_argument("MultiGrid: the smoothing weight must be in (0, 1]");
    }
}

// *******************
// ***** Methods *****
// *******************

// Apply one V-cycle from a zero initial guess
Eigen::VectorXd MultiGrid::ApplyPrecond(const Eigen::VectorXd &r) const
{
    return VCycle(0, r);
}

// Get the number of registered levels
int MultiGrid::GetNumberOfLevels() const
{
    return static_cast<int>(mOperators.size());
}

// Get the private SmoothingSteps variable
int MultiGrid::GetSmoothingSteps() const
{
    return mSmoothingSteps;
}

// Get the private SmoothingWeight variable
double MultiGrid::GetSmoothingWeight() const
{
    return mSmoothingWeight;
}

// Register the operator and inverse diagonal of the next coarser level
void MultiGrid::AddLevel(const LinearOperator &A, const Eigen::VectorXd &inverseDiagonal)
{
    mOperators.push_back(&A);
    mInverseDiagonals.push_back(inverseDiagonal);
}

// Assemble the coarsest operator from its action on unit vectors, then factorize it
void MultiGrid::FactorizeCoarsestLevel()
{
    assert(!mOperators.empty());
    const LinearOperator &A = *mOperators.back();
    const int n = static_cast<int>(mInverseDiagonals.back().size());
    if (n > MaxCoarseUnknowns)
    {
        throw std::invalid_argument(
            "MultiGrid: the coarsest grid still has " + std::to_string(n) +
            " unknowns, more than the " + std::to_string(MaxCoarseUnknowns) +
            " allowed for the direct solve. Use Nx and Ny of the form 2^k - 1 (e.g. 63, 127, 255).");
    }

    Eigen::MatrixXd dense(n, n);
    Eigen::VectorXd unit = Eigen::VectorXd::Zero(n);
    for (int k = 0; k < n; k++)
    {
        unit(k) = 1.0;
        dense.col(k) = A.ComputeMatVectProduct(unit);
        unit(k) = 0.0;
    }

    mCoarseSolver.compute(dense);
    if (mCoarseSolver.info() != Eigen::Success)
    {
        throw std::runtime_error("MultiGrid: the coarsest operator is not symmetric positive definite");
    }
}

// Recursive V-cycle: smooth, correct on the coarser level, smooth again
Eigen::VectorXd MultiGrid::VCycle(int level, const Eigen::VectorXd &b) const
{
    if (level == GetNumberOfLevels() - 1)
    {
        return mCoarseSolver.solve(b);
    }

    Eigen::VectorXd x = Eigen::VectorXd::Zero(b.size());
    Smooth(level, b, x);

    const Eigen::VectorXd residual = b - mOperators[level]->ComputeMatVectProduct(x);
    x += Prolongate(level, VCycle(level + 1, Restrict(level, residual)));

    Smooth(level, b, x);
    return x;
}

// Damped Jacobi sweeps x <- x + omega D^{-1} (b - A x)
void MultiGrid::Smooth(int level, const Eigen::VectorXd &b, Eigen::VectorXd &x) const
{
    const LinearOperator &A = *mOperators[level];
    for (int sweep = 0; sweep < mSmoothingSteps; sweep++)
    {
        x += mSmoothingWeight * mInverseDiagonals[level].cwiseProduct(b - A.ComputeMatVectProduct(x));
    }
}
