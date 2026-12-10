#include "Grid/Grid2D.hpp"
#include "LinearOperator/LinearOperator2D.hpp"
#include "Poisson/ManufacturedSolution.hpp"
#include "Poisson/Poisson2D.hpp"
#include "Preconditioner/Jacobi.hpp"
#include "Preconditioner/MultiGrid2D.hpp"
#include "Solver/SolverCG.hpp"
#include "Solver/SolverPCG.hpp"

#include <cstdlib>
#include <gtest/gtest.h>
#include <stdexcept>
#include <vector>

namespace
{
// Jacobi preconditioner of the 5-point Laplacian, whose diagonal is the constant 2 / hx^2 + 2 / hy^2
Jacobi MakeJacobi(const Grid2D &grid)
{
    const double diagonal = 2.0 / (grid.GetHx() * grid.GetHx()) + 2.0 / (grid.GetHy() * grid.GetHy());
    return Jacobi(Eigen::VectorXd::Constant(grid.GetNumberOfUnknowns(), 1.0 / diagonal));
}
} // namespace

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

// PCG stops on the relative residual ||f - A u|| / ||f||, like CG. Stopping on the
// preconditioned residual instead ended Jacobi-PCG about 4 / h^2 times too early
// (regression test)
TEST(SolverPCGTest, ReachesRequestedRelativeResidual)
{
    const Grid2D grid(31, 31, 1.0, 1.0);
    const LinearOperator2D A(grid);
    const Eigen::VectorXd f = Eigen::VectorXd::Random(grid.GetNumberOfUnknowns());
    const double inverseDiagonal = 1.0 / (2.0 / (grid.GetHx() * grid.GetHx()) + 2.0 / (grid.GetHy() * grid.GetHy()));
    const Jacobi jacobi(Eigen::VectorXd::Constant(grid.GetNumberOfUnknowns(), inverseDiagonal));
    const double tolerance = 1e-8;
    SolverPCG solver(tolerance, 1000, jacobi);

    const Eigen::VectorXd u = solver.Solve(A, f);
    EXPECT_LT((f - A.ComputeMatVectProduct(u)).norm() / f.norm(), 1.1 * tolerance);
}

// The sampled sine is an eigenvector of A, so CG is exact after one step
TEST(SolverCGTest, ConvergesInOneIterationOnSineProblem)
{
    const Grid2D grid(63, 63, 1.0, 1.0);
    const LinearOperator2D A(grid);
    const Eigen::VectorXd f = grid.Discretize(MakeManufacturedSolution("sine", 1.0, 1.0).f);
    SolverCG solver(1e-10, 1000);
    solver.Solve(A, f);
    EXPECT_EQ(solver.GetNumberOfIterations(), 1);
    EXPECT_TRUE(solver.HasConverged());
}

// Stopping at the iteration limit is reported, not hidden
TEST(SolverCGTest, ReportsIterationLimit)
{
    const Grid2D grid(31, 31, 1.0, 1.0);
    const LinearOperator2D A(grid);
    SolverCG solver(1e-10, 3);
    solver.Solve(A, Eigen::VectorXd::Random(grid.GetNumberOfUnknowns()));
    EXPECT_EQ(solver.GetNumberOfIterations(), 3);
    EXPECT_FALSE(solver.HasConverged());
    EXPECT_GT(solver.GetRelativeResidual(), 1e-10);
}

TEST(SolverCGTest, ZeroRightHandSideGivesZero)
{
    const Grid2D grid(7, 7, 1.0, 1.0);
    const LinearOperator2D A(grid);
    SolverCG solver(1e-10, 100);
    EXPECT_EQ(solver.Solve(A, Eigen::VectorXd::Zero(49)).norm(), 0.0);
    EXPECT_EQ(solver.GetNumberOfIterations(), 0);
}

TEST(SolverCGTest, RejectsInvalidParameters)
{
    EXPECT_THROW(SolverCG(0.0, 100), std::invalid_argument);
    EXPECT_THROW(SolverCG(1e-8, 0), std::invalid_argument);
}

// The diagonal of A is a constant, so Jacobi only rescales: PCG takes the same steps as CG
TEST(SolverPCGTest, ConstantJacobiMatchesCG)
{
    const Grid2D grid(31, 31, 1.0, 1.0);
    const LinearOperator2D A(grid);
    const Eigen::VectorXd f = Eigen::VectorXd::Random(grid.GetNumberOfUnknowns());
    const Jacobi jacobi = MakeJacobi(grid);
    SolverCG cg(1e-10, 1000);
    SolverPCG pcg(1e-10, 1000, jacobi);
    cg.Solve(A, f);
    pcg.Solve(A, f);
    EXPECT_LE(std::abs(pcg.GetNumberOfIterations() - cg.GetNumberOfIterations()), 1);
}

// The central result of the project: multigrid-preconditioned CG needs about the
// same number of iterations on every grid, while Jacobi-PCG needs about twice as
// many each time h is halved
TEST(SolverPCGTest, MultigridIterationsAreGridIndependent)
{
    std::vector<int> multigridIterations;
    std::vector<int> jacobiIterations;
    for (int n : {15, 31, 63, 127})
    {
        const Grid2D grid(n, n, 1.0, 1.0);
        const LinearOperator2D A(grid);
        const Eigen::VectorXd f = Eigen::VectorXd::Random(grid.GetNumberOfUnknowns());
        const MultiGrid2D multigrid(grid);
        const Jacobi jacobi = MakeJacobi(grid);
        SolverPCG multigridSolver(1e-10, 1000, multigrid);
        SolverPCG jacobiSolver(1e-10, 10000, jacobi);

        multigridSolver.Solve(A, f);
        jacobiSolver.Solve(A, f);
        ASSERT_TRUE(multigridSolver.HasConverged());
        ASSERT_TRUE(jacobiSolver.HasConverged());
        multigridIterations.push_back(multigridSolver.GetNumberOfIterations());
        jacobiIterations.push_back(jacobiSolver.GetNumberOfIterations());
    }

    for (std::size_t k = 1; k < multigridIterations.size(); k++)
    {
        EXPECT_LE(std::abs(multigridIterations[k] - multigridIterations[0]), 2);
        EXPECT_GT(jacobiIterations[k], 1.7 * jacobiIterations[k - 1]);
    }
    EXPECT_LE(multigridIterations.back(), 12);
}
