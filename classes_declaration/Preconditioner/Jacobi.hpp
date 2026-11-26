#ifndef JACOBI_HPP
#define JACOBI_HPP

#include "Preconditioner.hpp"
#include <Eigen/Dense>

class Jacobi : public Preconditioner
{
private:
    // Variables
    Eigen::VectorXd mInvDiag;

public:
    // Constructor
    Jacobi(const Eigen::VectorXd &diagA);

    // Methods
    Eigen::VectorXd ApplyPrecond(Eigen::VectorXd &r) const override;
};

#endif