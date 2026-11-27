#ifndef LINEAR_OPERATOR_3D_HPP
#define LINEAR_OPERATOR_3D_HPP

#include "LinearOperator.hpp"
#include "../Grid/Grid3D.hpp"
#include <Eigen/Dense>

class LinearOperator3D : public LinearOperator
{
private:
    // Variables
    const Grid3D &mGrid;

public:
    // Constructor
    LinearOperator3D(const Grid3D &grid);

    // Methods
    Eigen::VectorXd ComputeMatVectProduct(const Eigen::VectorXd &u) const override;
};

#endif