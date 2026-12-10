#ifndef SOLVER_HPP
#define SOLVER_HPP

#include "../LinearOperator/LinearOperator.hpp"
#include <Eigen/Dense>

class Solver
{
private:
    // Variables
    double mTol;
    int mMaxIter;
    int mNumberOfIterations = 0;
    double mRelativeResidual = 0.0;

protected:
    // Methods
    void SetmTol(const double &tol);
    void SetmMaxIter(const int &iter);
    double GetmTol() const;
    int GetmMaxIter() const;
    void RecordResult(int iterations, double relativeResidual);

public:
    // Destructor
    virtual ~Solver() = default;

    // Methods
    virtual Eigen::VectorXd Solve(
        const LinearOperator &A,
        const Eigen::VectorXd &f) = 0;
    int GetNumberOfIterations() const;
    double GetRelativeResidual() const;
    bool HasConverged() const;
};

#endif