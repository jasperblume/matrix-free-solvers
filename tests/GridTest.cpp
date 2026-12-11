#include "Grid/Grid2D.hpp"

#include <gtest/gtest.h>
#include <stdexcept>

// Spacing excludes the boundary points: h = L / (N + 1)
TEST(Grid2DTest, SpacingAndSize)
{
    const Grid2D grid(3, 7, 2.0, 4.0);
    EXPECT_DOUBLE_EQ(grid.GetHx(), 0.5);
    EXPECT_DOUBLE_EQ(grid.GetHy(), 0.5);
    EXPECT_EQ(grid.GetNumberOfUnknowns(), 21);
}

// x varies fastest: (i, j) is stored at i + j * Nx
TEST(Grid2DTest, IndexConvention)
{
    const Grid2D grid(3, 2, 1.0, 1.0);
    EXPECT_EQ(grid.GetIndex(0, 0), 0);
    EXPECT_EQ(grid.GetIndex(2, 0), 2);
    EXPECT_EQ(grid.GetIndex(0, 1), 3);
    EXPECT_EQ(grid.GetIndex(2, 1), 5);
}

// Discretize stores f((i + 1) hx, (j + 1) hy) at GetIndex(i, j)
TEST(Grid2DTest, DiscretizeSamplesInteriorPoints)
{
    const Grid2D grid(4, 3, 1.0, 2.0);
    const Eigen::VectorXd v = grid.Discretize([](double x, double y)
                                              {
                                                  return x + 10.0 * y;
                                              });
    for (int j = 0; j < grid.GetNy(); j++)
    {
        for (int i = 0; i < grid.GetNx(); i++)
        {
            EXPECT_DOUBLE_EQ(v(grid.GetIndex(i, j)), (i + 1) * 0.2 + 10.0 * (j + 1) * 0.5);
        }
    }
}

TEST(Grid2DTest, RejectsInvalidSizes)
{
    EXPECT_THROW(Grid2D(0, 5, 1.0, 1.0), std::invalid_argument);
    EXPECT_THROW(Grid2D(5, 5, -1.0, 1.0), std::invalid_argument);
    EXPECT_THROW(Grid2D(5, 5, 1.0, 0.0), std::invalid_argument);
}

// Coarse point I sits on fine point 2I + 1, so the spacing doubles
TEST(Grid2DTest, CoarsenHalvesTheGrid)
{
    const Grid2D fine(7, 15, 1.0, 2.0);
    const Grid2D coarse = fine.Coarsen();
    EXPECT_EQ(coarse.GetNx(), 3);
    EXPECT_EQ(coarse.GetNy(), 7);
    EXPECT_DOUBLE_EQ(coarse.GetHx(), 2.0 * fine.GetHx());
    EXPECT_DOUBLE_EQ(coarse.GetHy(), 2.0 * fine.GetHy());
}

TEST(Grid2DTest, CoarsenNeedsOddSizesOfAtLeastThree)
{
    EXPECT_TRUE(Grid2D(3, 7, 1.0, 1.0).CanCoarsen());
    EXPECT_FALSE(Grid2D(8, 7, 1.0, 1.0).CanCoarsen());
    EXPECT_FALSE(Grid2D(1, 7, 1.0, 1.0).CanCoarsen());
    EXPECT_THROW(Grid2D(8, 7, 1.0, 1.0).Coarsen(), std::logic_error);
}

// Bilinear interpolation of the constant 1, with zero on the boundary
TEST(Grid2DTest, ProlongateInterpolatesBilinearly)
{
    const Grid2D fine(7, 7, 1.0, 1.0);
    const Eigen::VectorXd p = fine.Prolongate(Eigen::VectorXd::Ones(9));
    EXPECT_DOUBLE_EQ(p(fine.GetIndex(1, 1)), 1.0);  // on a coarse point
    EXPECT_DOUBLE_EQ(p(fine.GetIndex(2, 3)), 1.0);  // between two coarse points
    EXPECT_DOUBLE_EQ(p(fine.GetIndex(0, 3)), 0.5);  // between the boundary and a coarse point
    EXPECT_DOUBLE_EQ(p(fine.GetIndex(0, 0)), 0.25); // corner: one coarse point, three boundary points
}

// Full weighting is an average, so it reproduces constants
TEST(Grid2DTest, RestrictPreservesConstants)
{
    const Grid2D fine(15, 7, 1.0, 1.0);
    const Eigen::VectorXd r = fine.Restrict(Eigen::VectorXd::Constant(fine.GetNumberOfUnknowns(), 3.0));
    ASSERT_EQ(r.size(), fine.Coarsen().GetNumberOfUnknowns());
    for (int k = 0; k < r.size(); k++)
    {
        EXPECT_DOUBLE_EQ(r(k), 3.0);
    }
}

// <R u, v> = <u, P v> / 4 for all u, v: the property that keeps the V-cycle symmetric
TEST(Grid2DTest, ProlongateIsFourTimesRestrictTransposed)
{
    const Grid2D fine(15, 31, 1.0, 3.0);
    const Eigen::VectorXd u = Eigen::VectorXd::Random(fine.GetNumberOfUnknowns());
    const Eigen::VectorXd v = Eigen::VectorXd::Random(fine.Coarsen().GetNumberOfUnknowns());
    EXPECT_NEAR(4.0 * fine.Restrict(u).dot(v), u.dot(fine.Prolongate(v)), 1e-12 * u.norm() * v.norm());
}
