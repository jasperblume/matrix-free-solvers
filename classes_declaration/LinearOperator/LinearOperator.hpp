#ifndef LINEAR_OPERATOR_HPP
#define LINEAR_OPERATOR_HPP

#include <Eigen/Dense>

/**
 * \brief Matrix-free linear operator: applies A to a vector without storing A.
 *
 * The solvers and preconditioners only use this interface, so any operator
 * that can compute \f$A u\f$ and its diagonal works with CG, PCG, Jacobi and
 * multigrid. CG requires A to be symmetric positive definite.
 */
class LinearOperator
{
public:
    // Destructor
    virtual ~LinearOperator() = default;

    // Methods
    /**
     * \brief Computes \f$A u\f$.
     * \param u Vector with one entry per unknown.
     * \return The product \f$A u\f$, of the same size as u.
     */
    virtual Eigen::VectorXd ComputeMatVectProduct(const Eigen::VectorXd &u) const = 0;
    /// Diagonal of A, computed analytically; used by Jacobi and by the multigrid smoother.
    virtual Eigen::VectorXd GetDiagonal() const = 0;
};
#endif