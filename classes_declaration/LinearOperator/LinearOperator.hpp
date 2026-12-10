#ifndef LINEAR_OPERATOR_HPP
#define LINEAR_OPERATOR_HPP

#include <Eigen/Dense>

class LinearOperator
{
public:
    // Destructor
    virtual ~LinearOperator() = default;

    // Methods
    virtual Eigen::VectorXd ComputeMatVectProduct(const Eigen::VectorXd &u) const = 0;
    virtual Eigen::VectorXd GetDiagonal() const = 0;
};
#endif