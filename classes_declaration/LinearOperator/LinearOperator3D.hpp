#ifndef LINEAR_OPERATOR_3D_HPP
#define LINEAR_OPERATOR_3D_HPP

#include "LinearOperator.hpp"
#include "../Grid/Grid3D.hpp"

/**
 * \brief 7-point approximation of \f$-\Delta\f$ on a Grid3D (3D extension).
 * \todo Not implemented: ComputeMatVectProduct and GetDiagonal have no
 * definition yet, so this class is not part of the build.
 */
class LinearOperator3D : public LinearOperator
{
private:
    // Variables
    /// Grid the stencil is applied on (not owned).
    const Grid3D &mgrid;

public:
    // Constructor
    /// Operator on the given grid, which must outlive it.
    LinearOperator3D(const Grid3D &grid);

    // Methods
    /// Applies the 7-point stencil to u (not implemented yet).
    Eigen::VectorXd ComputeMatVectProduct(const Eigen::VectorXd &u) const override;
    /// Analytic diagonal \f$2/h_x^2 + 2/h_y^2 + 2/h_z^2\f$ (not implemented yet).
    Eigen::VectorXd GetDiagonal() const override;
};

#endif