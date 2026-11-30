#include "LinearOperator3D.hpp"

// *******************
// *** Constructor ***
// *******************

LinearOperator3D::LinearOperator3D(const Grid3D &grid)
    : mgrid(grid)
{
}

// *******************
// ***** Methods *****
// *******************

Eigen::VectorXd LinearOperator3D::ComputeMatVectProduct(const Eigen::VectorXd &u) const
{
}