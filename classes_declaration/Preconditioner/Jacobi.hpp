#ifndef JACOBI_HPP
#define JACOBI_HPP

#include "Preconditioner.hpp"

class Jacobi : public Preconditioner
{
private:
    // Variables
    Eigen::VectorXd mInvDiag;

public:
    // Constructor
    Jacobi(const Eigen::VectorXd &invdiagA);

    // Methods
    Eigen::VectorXd ApplyPrecond(const Eigen::VectorXd &r) const override;
};

#endif