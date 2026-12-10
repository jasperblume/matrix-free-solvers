#include "Grid/Grid2D.hpp"
#include "LinearOperator/LinearOperator2D.hpp"
#include "Poisson/ManufacturedSolution.hpp"

#include <cmath>
#include <gtest/gtest.h>
#include <numbers>

// A unit vector at an interior point returns one column of the 5-point stencil
TEST(LinearOperator2DTest, AppliesFivePointStencil)
{
    const Grid2D grid(3, 3, 1.0, 2.0); // hx = 0.25, hy = 0.5
    const LinearOperator2D A(grid);
    Eigen::VectorXd e = Eigen::VectorXd::Zero(grid.GetNumberOfUnknowns());
    e(grid.GetIndex(1, 1)) = 1.0;
    const Eigen::VectorXd Ae = A.ComputeMatVectProduct(e);

    const double cx = 1.0 / (0.25 * 0.25);
    const double cy = 1.0 / (0.5 * 0.5);
    EXPECT_DOUBLE_EQ(Ae(grid.GetIndex(1, 1)), 2.0 * cx + 2.0 * cy);
    EXPECT_DOUBLE_EQ(Ae(grid.GetIndex(0, 1)), -cx);
    EXPECT_DOUBLE_EQ(Ae(grid.GetIndex(2, 1)), -cx);
    EXPECT_DOUBLE_EQ(Ae(grid.GetIndex(1, 0)), -cy);
    EXPECT_DOUBLE_EQ(Ae(grid.GetIndex(1, 2)), -cy);
    EXPECT_DOUBLE_EQ(Ae(grid.GetIndex(0, 0)), 0.0);
}

// Neighbours outside the grid are boundary points where u = 0
TEST(LinearOperator2DTest, TreatsBoundaryAsZero)
{
    const Grid2D grid(3, 2, 1.0, 1.0);
    const LinearOperator2D A(grid);
    const Eigen::VectorXd Aones = A.ComputeMatVectProduct(Eigen::VectorXd::Ones(grid.GetNumberOfUnknowns()));

    const double cx = 1.0 / (grid.GetHx() * grid.GetHx());
    const double cy = 1.0 / (grid.GetHy() * grid.GetHy());
    // Corner (0, 0): one neighbour inside in each direction
    EXPECT_NEAR(Aones(grid.GetIndex(0, 0)), cx + cy, 1e-9);
    // Edge point (1, 0): both x neighbours inside, one y neighbour outside
    EXPECT_NEAR(Aones(grid.GetIndex(1, 0)), cy, 1e-9);
}

// CG requires A to be symmetric positive definite
TEST(LinearOperator2DTest, IsSymmetricPositiveDefinite)
{
    const Grid2D grid(15, 9, 1.0, 2.0);
    const LinearOperator2D A(grid);
    const Eigen::VectorXd u = Eigen::VectorXd::Random(grid.GetNumberOfUnknowns());
    const Eigen::VectorXd v = Eigen::VectorXd::Random(grid.GetNumberOfUnknowns());
    const Eigen::VectorXd Au = A.ComputeMatVectProduct(u);

    EXPECT_NEAR(Au.dot(v), u.dot(A.ComputeMatVectProduct(v)), 1e-12 * Au.norm() * v.norm());
    EXPECT_GT(Au.dot(u), 0.0);
}

// The second difference is exact on quadratics, so A u_h = f_h for the polynomial problem
TEST(LinearOperator2DTest, IsExactOnPolynomialSolution)
{
    const Grid2D grid(31, 15, 2.0, 1.0);
    const LinearOperator2D A(grid);
    const ManufacturedSolution2D solution = MakeManufacturedSolution("polynomial", 2.0, 1.0);
    const Eigen::VectorXd f = grid.Discretize(solution.f);

    EXPECT_LT((A.ComputeMatVectProduct(grid.Discretize(solution.u)) - f).norm(), 1e-10 * f.norm());
}

// The sampled sine solution is an eigenvector, with eigenvalue
// 4 / hx^2 sin^2(pi hx / (2 Lx)) + 4 / hy^2 sin^2(pi hy / (2 Ly))
TEST(LinearOperator2DTest, SineModeIsEigenvector)
{
    const double Lx = 1.0;
    const double Ly = 2.0;
    const Grid2D grid(15, 31, Lx, Ly);
    const LinearOperator2D A(grid);
    const Eigen::VectorXd s = grid.Discretize(MakeManufacturedSolution("sine", Lx, Ly).u);

    const double pi = std::numbers::pi;
    const double hx = grid.GetHx();
    const double hy = grid.GetHy();
    const double lambda = 4.0 / (hx * hx) * std::pow(std::sin(pi * hx / (2.0 * Lx)), 2) +
                          4.0 / (hy * hy) * std::pow(std::sin(pi * hy / (2.0 * Ly)), 2);

    EXPECT_LT((A.ComputeMatVectProduct(s) - lambda * s).norm(), 1e-10 * lambda * s.norm());
}

// On a grid one point wide, both x neighbours are boundary points: the stencil
// must not read the next row instead (regression test)
TEST(LinearOperator2DTest, HandlesGridsOnePointWide)
{
    const Grid2D grid(1, 5, 1.0, 3.0); // hx = 0.5, hy = 0.5
    const LinearOperator2D A(grid);
    Eigen::VectorXd e = Eigen::VectorXd::Zero(grid.GetNumberOfUnknowns());
    e(grid.GetIndex(0, 2)) = 1.0;
    const Eigen::VectorXd Ae = A.ComputeMatVectProduct(e);

    EXPECT_DOUBLE_EQ(Ae(grid.GetIndex(0, 2)), 2.0 / 0.25 + 2.0 / 0.25);
    EXPECT_DOUBLE_EQ(Ae(grid.GetIndex(0, 1)), -1.0 / 0.25);
    EXPECT_DOUBLE_EQ(Ae(grid.GetIndex(0, 3)), -1.0 / 0.25);
    EXPECT_DOUBLE_EQ(Ae(grid.GetIndex(0, 0)), 0.0);
}

// The analytic diagonal is e_k^T A e_k
TEST(LinearOperator2DTest, DiagonalMatchesTheStencil)
{
    const Grid2D grid(5, 4, 1.0, 2.0);
    const LinearOperator2D A(grid);
    const Eigen::VectorXd diagonal = A.GetDiagonal();
    ASSERT_EQ(diagonal.size(), grid.GetNumberOfUnknowns());
    for (int k = 0; k < grid.GetNumberOfUnknowns(); k++)
    {
        Eigen::VectorXd e = Eigen::VectorXd::Zero(grid.GetNumberOfUnknowns());
        e(k) = 1.0;
        EXPECT_NEAR(diagonal(k), A.ComputeMatVectProduct(e)(k), 1e-12 * diagonal(k));
    }
}
