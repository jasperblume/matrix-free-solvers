#ifndef LINEAR_OPERATOR_2D_HPP
#define LINEAR_OPERATOR_2D_HPP

#include "LinearOperator.hpp"
#include "../Grid/Grid2D.hpp"

class LinearOperator2D : public LinearOperator
{
private:
    // Variables
    const Grid2D &mgrid;

public:
    // Constructor
    LinearOperator2D(const Grid2D &grid);

    // Methods
    Eigen::VectorXd ComputeMatVectProduct(const Eigen::VectorXd &u) const override;
    Eigen::VectorXd GetDiagonal() const override;
};

#endif