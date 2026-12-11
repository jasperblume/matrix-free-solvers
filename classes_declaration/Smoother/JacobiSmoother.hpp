#ifndef SMOOTHER_JACOBI_HPP
#define SMOOTHER_JACOBI_HPP

#include "Smoother.hpp"
#include "../Preconditioner/Jacobi.hpp"

class JacobiSmoother : public Smoother
{
private:
    // Variables
    const double mOmega;

public:
    // Constructor
    JacobiSmoother(const double omega, const int iter);

    // Methods
    Eigen::VectorXd Smooth(
        const Grid &Grid,
        const LinearOperator &A,
        const Eigen::VectorXd &f,
        const Eigen::VectorXd &u) const;
};

#endif