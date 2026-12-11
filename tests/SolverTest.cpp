#include "Grid/Grid2D.hpp"
#include "LinearOperator/LinearOperator2D.hpp"
#include "Poisson/ManufacturedSolution.hpp"
#include "Poisson/Poisson2D.hpp"
#include "Preconditioner/Jacobi.hpp"
#include "Solver/SolverCG.hpp"

#include <gtest/gtest.h>
#include <vector>

// The polynomial problem has no discretization error, so CG must reproduce u up to the solver tolerance
TEST(SolverCGTest, SolvesPolynomialProblemExactly)
{
    const Grid2D grid(31, 31, 1.0, 1.0);
    const ManufacturedSolution2D solution = MakeManufacturedSolution("polynomial", 1.0, 1.0);
    const Poisson2D problem(grid, solution.u, solution.f);
    const LinearOperator2D A(grid);
    SolverCG solver(1e-12, 1000);

    const Eigen::VectorXd u = solver.Solve(A, problem.GetRightHandSide());
    EXPECT_LT((u - problem.GetExactSolution()).lpNorm<Eigen::Infinity>(), 1e-9);
}

// Validation against the analytical solution of the project statement:
// the error is O(h^2), so halving h divides it by about 4
TEST(SolverCGTest, SineErrorDecreasesAsHSquared)
{
    const double Lx = 1.0;
    const double Ly = 2.0;
    const ManufacturedSolution2D solution = MakeManufacturedSolution("sine", Lx, Ly);

    std::vector<double> errors;
    for (int n : {15, 31, 63})
    {
        const Grid2D grid(n, n, Lx, Ly);
        const Poisson2D problem(grid, solution.u, solution.f);
        const LinearOperator2D A(grid);
        SolverCG solver(1e-12, 1000);
        const Eigen::VectorXd u = solver.Solve(A, problem.GetRightHandSide());
        errors.push_back((u - problem.GetExactSolution()).lpNorm<Eigen::Infinity>());
    }

    for (std::size_t k = 1; k < errors.size(); k++)
    {
        const double ratio = errors[k - 1] / errors[k];
        EXPECT_GT(ratio, 3.8);
        EXPECT_LT(ratio, 4.2);
    }
}

// Jacobi multiplies the residual entrywise by the inverse diagonal
TEST(JacobiTest, ScalesByInverseDiagonal)
{
    const Jacobi jacobi(Eigen::Vector3d(1.0, 0.5, 0.25));
    const Eigen::VectorXd z = jacobi.ApplyPrecond(Eigen::Vector3d(4.0, 4.0, 4.0));
    EXPECT_DOUBLE_EQ(z(0), 4.0);
    EXPECT_DOUBLE_EQ(z(1), 2.0);
    EXPECT_DOUBLE_EQ(z(2), 1.0);
}
