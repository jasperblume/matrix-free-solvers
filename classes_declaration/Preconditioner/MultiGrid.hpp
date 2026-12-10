#ifndef MULTIGRID_HPP
#define MULTIGRID_HPP

#include "Preconditioner.hpp"
#include "../LinearOperator/LinearOperator.hpp"
#include <Eigen/Dense>
#include <vector>

/**
 * \brief Geometric multigrid V-cycle, used as a preconditioner for PCG.
 *
 * ApplyPrecond(r) returns \f$z = B r\f$, one V-cycle for \f$A z = r\f$ started
 * from \f$z = 0\f$.
 *
 * This class holds the part of the algorithm that does not depend on the
 * dimension. A derived class (MultiGrid2D) builds the grid hierarchy,
 * registers the operator of every level with AddLevel(), finest first, and
 * implements the grid transfers Restrict() and Prolongate().
 *
 * One V-cycle on level \f$\ell\f$ for \f$A_\ell x = b\f$:
 * 1. pre-smoothing: \f$\nu\f$ damped Jacobi sweeps
 *    \f$x \leftarrow x + \omega D_\ell^{-1}(b - A_\ell x)\f$, starting from \f$x = 0\f$;
 * 2. coarse-grid correction: \f$x \leftarrow x + P\, V_{\ell+1}\big(R\,(b - A_\ell x)\big)\f$;
 * 3. post-smoothing: \f$\nu\f$ more sweeps of the same smoother.
 *
 * On the coarsest level the system is solved directly, with a dense Cholesky
 * factorization computed once by FactorizeCoarsestLevel().
 *
 * PCG needs B to be symmetric positive definite. This holds because
 * - damped Jacobi is self-adjoint in the A inner product, and the same number
 *   of sweeps is done before and after the correction;
 * - the restriction R is proportional to \f$P^T\f$;
 * - every level operator is SPD (each level rediscretizes the Laplacian) and
 *   the coarsest solve is exact;
 * - the smoother converges (\f$0 < \omega \le 1\f$ for the 5-point
 *   Laplacian), which makes B positive definite and not only symmetric.
 */
class MultiGrid : public Preconditioner
{
public:
    // Constructors
    /// Not copyable: the copy would point to the operators of the original.
    MultiGrid(const MultiGrid &) = delete;
    /// Not copyable: the copy would point to the operators of the original.
    MultiGrid &operator=(const MultiGrid &) = delete;

    // Methods
    /**
     * \brief One V-cycle for A z = r, starting from z = 0.
     * \param r Residual on the finest grid.
     * \return The preconditioned residual z = B r.
     */
    Eigen::VectorXd ApplyPrecond(const Eigen::VectorXd &r) const override;

    /// Number of levels, the finest and the coarsest included.
    int GetNumberOfLevels() const;
    /// Number of damped Jacobi sweeps before, and again after, each coarse-grid correction.
    int GetSmoothingSteps() const;
    /// Damping factor omega of the Jacobi smoother.
    double GetSmoothingWeight() const;

    /// Largest number of unknowns allowed on the coarsest level, where a dense matrix is factorized.
    static constexpr int MaxCoarseUnknowns = 1024;

protected:
    // Constructor
    /**
     * \param smoothingSteps Jacobi sweeps before and after each correction, at least 1.
     * \param smoothingWeight Damping factor omega, in (0, 1].
     * \throws std::invalid_argument if a parameter is out of range.
     */
    MultiGrid(int smoothingSteps, double smoothingWeight);

    // Methods
    /**
     * \brief Registers the next level, finest first.
     * \param A Operator of the level. The derived class owns it and keeps it alive.
     * \param inverseDiagonal Entrywise inverse of the diagonal of A, used by the smoother.
     */
    void AddLevel(const LinearOperator &A, const Eigen::VectorXd &inverseDiagonal);

    /**
     * \brief Assembles the operator of the last registered level and computes its Cholesky factorization.
     *
     * Column k of the matrix is A applied to the k-th unit vector, so the
     * operator stays matrix-free everywhere else. Call this once, after the
     * last AddLevel().
     * \throws std::invalid_argument if the coarsest level has more than MaxCoarseUnknowns unknowns.
     * \throws std::runtime_error if the coarsest operator is not SPD.
     */
    void FactorizeCoarsestLevel();

    /// Restricts a vector of `level` to `level + 1`.
    virtual Eigen::VectorXd Restrict(int level, const Eigen::VectorXd &fine) const = 0;
    /// Interpolates a vector of `level + 1` to `level`.
    virtual Eigen::VectorXd Prolongate(int level, const Eigen::VectorXd &coarse) const = 0;

private:
    // Methods
    /// Recursive V-cycle on `level` for A x = b, starting from x = 0.
    Eigen::VectorXd VCycle(int level, const Eigen::VectorXd &b) const;
    /// GetSmoothingSteps() damped Jacobi sweeps on `level`, updating x in place.
    void Smooth(int level, const Eigen::VectorXd &b, Eigen::VectorXd &x) const;

    // Variables
    int mSmoothingSteps;                            ///< Sweeps before and after each correction.
    double mSmoothingWeight;                        ///< Damping factor omega.
    std::vector<const LinearOperator *> mOperators; ///< Operator of each level, finest first (not owned).
    std::vector<Eigen::VectorXd> mInverseDiagonals; ///< Inverse diagonal of each level.
    Eigen::LLT<Eigen::MatrixXd> mCoarseSolver;      ///< Cholesky factorization of the coarsest operator.
};

#endif
