#ifndef LINEAR_OPERATOR_2D_HPP
#define LINEAR_OPERATOR_2D_HPP

#include "LinearOperator.hpp"
#include "../Grid/Grid2D.hpp"

/**
 * \brief 5-point finite-difference approximation of \f$-\Delta\f$ on a Grid2D, with u = 0 on the boundary.
 *
 * \f[
 *   (A u)_{i,j} = \frac{-u_{i-1,j} + 2 u_{i,j} - u_{i+1,j}}{h_x^2}
 *               + \frac{-u_{i,j-1} + 2 u_{i,j} - u_{i,j+1}}{h_y^2},
 * \f]
 * where neighbours outside the grid are boundary points and count as 0.
 * The matrix is never stored; one product costs O(Nx Ny) operations.
 * \warning The operator keeps a reference to the grid, which must outlive it.
 */
class LinearOperator2D : public LinearOperator
{
private:
    // Variables
    /// Grid the stencil is applied on (not owned).
    const Grid2D &mgrid;

public:
    // Constructor
    /// Operator on the given grid, which must outlive it.
    LinearOperator2D(const Grid2D &grid);

    // Methods
    /// Applies the 5-point stencil to u.
    Eigen::VectorXd ComputeMatVectProduct(const Eigen::VectorXd &u) const override;
    /// Analytic diagonal \f$2/h_x^2 + 2/h_y^2\f$, the same at every point.
    Eigen::VectorXd GetDiagonal() const override;
};

#endif