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

protected:
    // Methods
    void SetmTol(const double &tol);
    void SetmMaxIter(const int &iter);
    double GetmTol() const;
    int GetmMaxIter() const;

public:
    // Destructor
    virtual ~Solver() = default;

    // Methods
    virtual Eigen::VectorXd Solve(
        const LinearOperator &A,
        const Eigen::VectorXd &f) const = 0;
};

#endif