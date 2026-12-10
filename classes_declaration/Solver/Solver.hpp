#ifndef SOLVER_HPP
#define SOLVER_HPP

#include "../LinearOperator/LinearOperator.hpp"
#include <Eigen/Dense>

/**
 * \brief Iterative solver for \f$A u = f\f$ with a matrix-free operator A.
 *
 * Holds the tolerance, the iteration limit and the outcome of the last
 * Solve(). Iterations start from \f$u_0 = 0\f$ and stop when
 * \f$\|f - A u_k\|_2 / \|f\|_2 \le \mathrm{tol}\f$.
 */
class Solver
{
private:
    // Variables
    /// Tolerance on the relative residual.
    double mTol;
    /// Iteration limit.
    int mMaxIter;
    /// Iterations done by the last Solve().
    int mNumberOfIterations = 0;
    /// Relative residual reached by the last Solve().
    double mRelativeResidual = 0.0;

protected:
    // Methods
    /**
     * \brief Sets the tolerance on the relative residual.
     * \throws std::invalid_argument if tol is not positive.
     */
    void SetmTol(const double &tol);
    /**
     * \brief Sets the iteration limit.
     * \throws std::invalid_argument if iter < 1.
     */
    void SetmMaxIter(const int &iter);
    /// Tolerance on the relative residual.
    double GetmTol() const;
    /// Iteration limit.
    int GetmMaxIter() const;
    /// Stores the outcome of a solve for the public getters.
    void RecordResult(int iterations, double relativeResidual);

public:
    // Destructor
    virtual ~Solver() = default;

    // Methods
    /**
     * \brief Solves \f$A u = f\f$, starting from u = 0.
     * \param A Symmetric positive definite operator.
     * \param f Right-hand side.
     * \return The approximate solution; HasConverged() tells whether the tolerance was reached.
     */
    virtual Eigen::VectorXd Solve(
        const LinearOperator &A,
        const Eigen::VectorXd &f) = 0;
    /// Iterations done by the last Solve().
    int GetNumberOfIterations() const;
    /// \f$\|r\|_2 / \|f\|_2\f$ after the last Solve(), with r the residual updated by the CG recurrence.
    double GetRelativeResidual() const;
    /// True if the last Solve() reached the tolerance before the iteration limit.
    bool HasConverged() const;
};

#endif