#include "Grid/Grid2D.hpp"
#include "LinearOperator/LinearOperator2D.hpp"
#include "Preconditioner/MultiGrid2D.hpp"

#include <cmath>
#include <gtest/gtest.h>
#include <stdexcept>

// 31 = 2^5 - 1 coarsens to 15, 7 and 3; the 3 x 3 grid is solved directly
TEST(MultiGrid2DTest, CoarsensDownToThreeByThree)
{
    const MultiGrid2D multigrid(Grid2D(31, 31, 1.0, 1.0));
    ASSERT_EQ(multigrid.GetNumberOfLevels(), 4);
    EXPECT_EQ(multigrid.GetGrid(3).GetNx(), 3);
    EXPECT_EQ(multigrid.GetGrid(3).GetNy(), 3);
}

// Coarsening stops before a direction would drop below 3 points: 31x7, 15x3
TEST(MultiGrid2DTest, StopsBeforeAGridOnePointWide)
{
    const MultiGrid2D multigrid(Grid2D(31, 7, 1.0, 1.0));
    ASSERT_EQ(multigrid.GetNumberOfLevels(), 2);
    EXPECT_EQ(multigrid.GetGrid(1).GetNx(), 15);
    EXPECT_EQ(multigrid.GetGrid(1).GetNy(), 3);
}

// An even size cannot be coarsened, which leaves too many unknowns for the direct solve
TEST(MultiGrid2DTest, RejectsGridsThatDoNotCoarsen)
{
    EXPECT_THROW(MultiGrid2D(Grid2D(64, 64, 1.0, 1.0)), std::invalid_argument);
}

TEST(MultiGrid2DTest, RejectsInvalidSmootherParameters)
{
    const Grid2D grid(7, 7, 1.0, 1.0);
    EXPECT_THROW(MultiGrid2D(grid, 0, 0.8), std::invalid_argument);
    EXPECT_THROW(MultiGrid2D(grid, 2, 0.0), std::invalid_argument);
    EXPECT_THROW(MultiGrid2D(grid, 2, 1.5), std::invalid_argument);
}

// A grid that cannot be coarsened is a single level, solved directly: B = A^{-1}
TEST(MultiGrid2DTest, SingleLevelIsExactSolve)
{
    const Grid2D grid(4, 6, 1.0, 1.0);
    const LinearOperator2D A(grid);
    const MultiGrid2D multigrid(grid);
    ASSERT_EQ(multigrid.GetNumberOfLevels(), 1);

    const Eigen::VectorXd b = Eigen::VectorXd::Random(grid.GetNumberOfUnknowns());
    EXPECT_LT((A.ComputeMatVectProduct(multigrid.ApplyPrecond(b)) - b).norm(), 1e-12 * b.norm());
}

// PCG needs an SPD preconditioner: <B x, y> = <x, B y> and <B x, x> > 0
TEST(MultiGrid2DTest, VCycleIsSymmetricPositiveDefinite)
{
    const Grid2D grid(63, 31, 1.0, 0.5);
    const MultiGrid2D multigrid(grid);
    for (int trial = 0; trial < 3; trial++)
    {
        const Eigen::VectorXd x = Eigen::VectorXd::Random(grid.GetNumberOfUnknowns());
        const Eigen::VectorXd y = Eigen::VectorXd::Random(grid.GetNumberOfUnknowns());
        const Eigen::VectorXd By = multigrid.ApplyPrecond(y);

        EXPECT_NEAR(x.dot(By), y.dot(multigrid.ApplyPrecond(x)), 1e-12 * x.norm() * By.norm());
        EXPECT_GT(x.dot(multigrid.ApplyPrecond(x)), 0.0);
    }
}

// Used as a stationary iteration x <- x + B (b - A x), the V-cycle shrinks the
// residual by the same factor (about 0.14) on every grid
TEST(MultiGrid2DTest, VCycleConvergesIndependentlyOfGridSize)
{
    for (int n : {15, 31, 63, 127})
    {
        const Grid2D grid(n, n, 1.0, 1.0);
        const LinearOperator2D A(grid);
        const MultiGrid2D multigrid(grid);
        const Eigen::VectorXd b = Eigen::VectorXd::Random(grid.GetNumberOfUnknowns());

        Eigen::VectorXd x = Eigen::VectorXd::Zero(b.size());
        Eigen::VectorXd r = b;
        const int cycles = 5;
        for (int cycle = 0; cycle < cycles; cycle++)
        {
            x += multigrid.ApplyPrecond(r);
            r = b - A.ComputeMatVectProduct(x);
        }
        const double factor = std::pow(r.norm() / b.norm(), 1.0 / cycles);
        EXPECT_LT(factor, 0.2) << "n = " << n;
    }
}
