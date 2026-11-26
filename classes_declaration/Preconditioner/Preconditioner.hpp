#ifndef PRECONDITIONER_HPP
#define PRECONDITIONER_HPP

#include <Eigen/Dense>

class Preconditioner
{
public:
    // Methods
    virtual Eigen::VectorXd ApplyPrecond(Eigen::VectorXd &r) const = 0;
};

#endif