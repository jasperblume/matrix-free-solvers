#ifndef PRECONDITIONER_HPP
#define PRECONDITIONER_HPP

#include <Eigen/Dense>

class Preconditioner
{
public:
    // Destructor
    virtual ~Preconditioner() = default;

    // Methods
    virtual Eigen::VectorXd ApplyPrecond(const Eigen::VectorXd &r) const = 0;
};

#endif