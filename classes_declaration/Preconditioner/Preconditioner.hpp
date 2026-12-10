#ifndef PRECONDITIONER_HPP
#define PRECONDITIONER_HPP

#include <Eigen/Dense>

/**
 * \brief Preconditioner M for PCG: ApplyPrecond(r) returns \f$z = M^{-1} r\f$.
 *
 * PCG requires \f$M^{-1}\f$ to be symmetric positive definite.
 * Implementations: Jacobi and MultiGrid.
 */
class Preconditioner
{
public:
    // Destructor
    virtual ~Preconditioner() = default;

    // Methods
    /**
     * \brief Applies \f$M^{-1}\f$ to a residual.
     * \param r Residual, one entry per unknown.
     * \return \f$z = M^{-1} r\f$.
     */
    virtual Eigen::VectorXd ApplyPrecond(const Eigen::VectorXd &r) const = 0;
};

#endif