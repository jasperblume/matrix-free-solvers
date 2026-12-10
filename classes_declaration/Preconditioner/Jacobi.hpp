#ifndef JACOBI_HPP
#define JACOBI_HPP

#include "Preconditioner.hpp"
#include "../LinearOperator/LinearOperator.hpp"

class Jacobi : public Preconditioner
{
private:
    // Variables
    Eigen::VectorXd mInvDiag;

public:
    // Constructor
    Jacobi(const Eigen::VectorXd &invdiagA);
    explicit Jacobi(const LinearOperator &A);

    // Methods
    Eigen::VectorXd ApplyPrecond(const Eigen::VectorXd &r) const override;
};

#endif