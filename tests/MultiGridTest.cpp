
#include "Grid/Grid2D.hpp"
#include "LinearOperator/LinearOperator2D.hpp"
#include "Preconditioner/MultiGrid2D.hpp"
#include "Smoother/JacobiSmoother.hpp"

#include <cmath>
#include <gtest/gtest.h>

// A V-cycle with no descent should solve the system directly.
TEST(MultiGrid2DTest, DirectSolveIsExact)
{
    Grid2D grid(4, 5, 1.0, 1.0);
    LinearOperator2D A(grid);
    JacobiSmoother smoother(0.8, 2);

    MultiGrid2D multigrid(0, 3, 2, smoother, grid, A);

    const Eigen::VectorXd b =
        Eigen::VectorXd::Random(grid.GetNumberOfUnknowns());

    const Eigen::VectorXd x = multigrid.ApplyPrecond(b);

    EXPECT_LT((A.ComputeMatVectProduct(x) - b).norm(),
              1e-10 * b.norm());
}

// Applying the preconditioner to zero should return zero.
TEST(MultiGrid2DTest, ZeroResidualReturnsZero)
{
    Grid2D grid(15, 15, 1.0, 1.0);
    LinearOperator2D A(grid);
    JacobiSmoother smoother(0.8, 2);

    MultiGrid2D multigrid(2, 3, 2, smoother, grid, A);

    const Eigen::VectorXd r =
        Eigen::VectorXd::Zero(grid.GetNumberOfUnknowns());

    const Eigen::VectorXd z = multigrid.ApplyPrecond(r);

    EXPECT_EQ(z.size(), r.size());
    EXPECT_DOUBLE_EQ(z.norm(), 0.0);
}

// The V-cycle must return a vector of the correct size
// containing only finite values.
TEST(MultiGrid2DTest, ReturnsFiniteVectorOfCorrectSize)
{
    Grid2D grid(15, 15, 1.0, 1.0);
    LinearOperator2D A(grid);
    JacobiSmoother smoother(0.8, 2);

    MultiGrid2D multigrid(2, 3, 2, smoother, grid, A);

    const Eigen::VectorXd r =
        Eigen::VectorXd::Random(grid.GetNumberOfUnknowns());

    const Eigen::VectorXd z = multigrid.ApplyPrecond(r);

    ASSERT_EQ(z.size(), grid.GetNumberOfUnknowns());
    EXPECT_TRUE(z.allFinite());
}

// PCG requires a symmetric positive definite preconditioner.
TEST(MultiGrid2DTest, VCycleIsSymmetricPositiveDefinite)
{
    Grid2D grid(15, 15, 1.0, 1.0);
    LinearOperator2D A(grid);
    JacobiSmoother smoother(0.8, 2);

    MultiGrid2D multigrid(2, 3, 2, smoother, grid, A);

    const Eigen::VectorXd x =
        Eigen::VectorXd::Random(grid.GetNumberOfUnknowns());
    const Eigen::VectorXd y =
        Eigen::VectorXd::Random(grid.GetNumberOfUnknowns());

    const Eigen::VectorXd Bx = multigrid.ApplyPrecond(x);
    const Eigen::VectorXd By = multigrid.ApplyPrecond(y);

    // Symmetry: <x, B y> = <B x, y>
    EXPECT_NEAR(x.dot(By), Bx.dot(y),
                1e-10 * x.norm() * By.norm());

    // Positive definiteness: <x, B x> > 0
    EXPECT_GT(x.dot(Bx), 0.0);
}
