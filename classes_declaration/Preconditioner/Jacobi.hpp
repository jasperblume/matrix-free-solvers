#ifndef JACOBI_HPP
#define JACOBI_HPP

#include "Preconditioner.hpp"
#include "../LinearOperator/LinearOperator.hpp"

/**
 * \brief Jacobi preconditioner \f$M = \mathrm{diag}(A)\f$.
 *
 * For the 5-point Laplacian the diagonal is the constant \f$2/h_x^2 + 2/h_y^2\f$,
 * so Jacobi only rescales the residual and PCG takes the same iterations as CG.
 * It is the baseline multigrid is compared with.
 */
class Jacobi : public Preconditioner
{
private:
    // Variables
    /// Entrywise inverse of the diagonal of A.
    Eigen::VectorXd mInvDiag;

public:
    // Constructor
    /// Preconditioner from the inverse diagonal \f$1 / A_{kk}\f$.
    Jacobi(const Eigen::VectorXd &invdiagA);
    /// Preconditioner from the analytic diagonal of A, LinearOperator::GetDiagonal().
    explicit Jacobi(const LinearOperator &A);

    // Methods
    /// Returns \f$z_k = r_k / A_{kk}\f$.
    Eigen::VectorXd ApplyPrecond(const Eigen::VectorXd &r) const override;
};

#endif