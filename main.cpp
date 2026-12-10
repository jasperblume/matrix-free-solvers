/**
 * \file main.cpp
 * \brief Central executable: solves \f$-\Delta u = f\f$ on \f$[0, L_x] \times [0, L_y]\f$,
 * \f$u = 0\f$ on the boundary, with the options of an input file.
 *
 * Usage: `main [input file]`. Without an argument it reads input/solve.txt of
 * the source tree. Every option is documented in that file.
 *
 * Flow of a run:
 * 1. read and check the input file (InputReader);
 * 2. build the grid (Grid2D), the right-hand side and the exact solution
 *    (Poisson2D with a ManufacturedSolution2D, or a random right-hand side)
 *    and the matrix-free operator (LinearOperator2D);
 * 3. build the preconditioner (Jacobi or MultiGrid2D) and the solver
 *    (SolverCG or SolverPCG);
 * 4. solve and report iterations, residual, time and error.
 *
 * In `study` mode, step 2 to 4 run for every size of `study_sizes` with CG,
 * Jacobi-PCG and multigrid-PCG, and the iteration counts are printed side by
 * side: the grid-independence result of the project.
 */

#include "Grid/Grid2D.hpp"
#include "Input/InputReader.hpp"
#include "LinearOperator/LinearOperator2D.hpp"
#include "Poisson/ManufacturedSolution.hpp"
#include "Poisson/Poisson2D.hpp"
#include "Preconditioner/Jacobi.hpp"
#include "Preconditioner/MultiGrid2D.hpp"
#include "Solver/SolverCG.hpp"
#include "Solver/SolverPCG.hpp"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

/// Input file read when none is given on the command line; CMake points it to input/solve.txt of the source tree.
#ifndef MFS_DEFAULT_INPUT
#define MFS_DEFAULT_INPUT "input/solve.txt"
#endif

/// Options of a run, read from the input file. input/solve.txt documents each key.
struct Settings
{
    std::string mode;            ///< `solve` or `study`.
    int Nx;                      ///< Interior points in x (solve mode).
    int Ny;                      ///< Interior points in y (solve mode).
    double Lx;                   ///< Length of the domain in x.
    double Ly;                   ///< Length of the domain in y.
    std::string problem;         ///< Test problem, or `random` for a random right-hand side.
    std::string solver;          ///< `cg` or `pcg`.
    std::string preconditioner;  ///< `jacobi` or `multigrid`, used by `pcg`.
    double tolerance;            ///< Tolerance on the relative residual.
    int maxIterations;           ///< Iteration limit of the solver.
    int smoothingSteps;          ///< Multigrid: damped Jacobi sweeps before and after each correction.
    double smoothingWeight;      ///< Multigrid: damping factor omega.
    std::vector<int> studySizes; ///< Study mode: grid sizes n (n x n points).
    std::string outputFile;      ///< Solve mode: file for the solution, empty for none.
};

/// Right-hand side on a grid and, unless it is random, the exact solution.
struct DiscreteProblem
{
    Eigen::VectorXd rightHandSide;                ///< f at the interior points.
    std::optional<Eigen::VectorXd> exactSolution; ///< u at the interior points, if known.
};

/// Outcome of one timed solve.
struct SolveResult
{
    Eigen::VectorXd solution; ///< Approximate solution.
    int iterations;           ///< Iterations done.
    bool converged;           ///< True if the tolerance was reached.
    double seconds;           ///< Wall-clock time, preconditioner setup included.
};

/// Throws if value is not one of the allowed choices of key.
void CheckChoice(const std::string &key, const std::string &value, const std::vector<std::string> &choices)
{
    if (std::find(choices.begin(), choices.end(), value) == choices.end())
    {
        std::string list;
        for (const std::string &choice : choices)
        {
            list += (list.empty() ? "" : ", ") + choice;
        }
        throw std::runtime_error("'" + key + "' must be one of " + list + ", got '" + value + "'");
    }
}

/// Reads the options of a run, with defaults for the keys the file does not set.
Settings ReadSettings(const std::string &fileName)
{
    const InputReader input(fileName);
    input.CheckKeys({"mode", "Nx", "Ny", "Lx", "Ly", "problem", "solver", "preconditioner", "tolerance",
                     "max_iterations", "smoothing_steps", "smoothing_weight", "study_sizes", "output_file"});

    Settings settings;
    settings.mode = input.GetString("mode", "solve");
    settings.Nx = input.GetInt("Nx", 127);
    settings.Ny = input.GetInt("Ny", settings.Nx);
    settings.Lx = input.GetDouble("Lx", 1.0);
    settings.Ly = input.GetDouble("Ly", 1.0);
    settings.problem = input.GetString("problem", "sine");
    settings.solver = input.GetString("solver", "pcg");
    settings.preconditioner = input.GetString("preconditioner", "multigrid");
    settings.tolerance = input.GetDouble("tolerance", 1e-10);
    settings.maxIterations = input.GetInt("max_iterations", 10000);
    settings.smoothingSteps = input.GetInt("smoothing_steps", 2);
    settings.smoothingWeight = input.GetDouble("smoothing_weight", 0.8);
    settings.studySizes = input.GetIntList("study_sizes", {15, 31, 63, 127, 255});
    settings.outputFile = input.GetString("output_file", "");

    std::vector<std::string> problems = GetManufacturedSolutionNames();
    problems.push_back("random");
    CheckChoice("mode", settings.mode, {"solve", "study"});
    CheckChoice("problem", settings.problem, problems);
    CheckChoice("solver", settings.solver, {"cg", "pcg"});
    CheckChoice("preconditioner", settings.preconditioner, {"jacobi", "multigrid"});
    return settings;
}

/// Samples the named test problem on the grid, or draws a reproducible random right-hand side.
DiscreteProblem MakeDiscreteProblem(const std::string &name, const Grid2D &grid)
{
    if (name == "random")
    {
        std::mt19937 generator(2026); // fixed seed: every run sees the same vector
        std::uniform_real_distribution<double> uniform(-1.0, 1.0);
        Eigen::VectorXd rightHandSide(grid.GetNumberOfUnknowns());
        for (int k = 0; k < rightHandSide.size(); k++)
        {
            rightHandSide(k) = uniform(generator);
        }
        return {rightHandSide, std::nullopt};
    }

    const ManufacturedSolution2D solution = MakeManufacturedSolution(name, grid.GetLx(), grid.GetLy());
    const Poisson2D problem(grid, solution.u, solution.f);
    return {problem.GetRightHandSide(), problem.GetExactSolution()};
}

/**
 * \brief Builds the preconditioner, then solves A u = f, and times both steps together.
 * \param preconditioner `none` (plain CG), `jacobi` or `multigrid`.
 * \param settings Tolerance, iteration limit and multigrid smoother of the run.
 * \param grid Grid of the problem, for multigrid.
 * \param A Operator of the problem.
 * \param f Right-hand side.
 */
SolveResult TimedSolve(const std::string &preconditioner, const Settings &settings, const Grid2D &grid,
                       const LinearOperator2D &A, const Eigen::VectorXd &f)
{
    const auto start = std::chrono::steady_clock::now();

    std::unique_ptr<Preconditioner> M;
    if (preconditioner == "jacobi")
    {
        M = std::make_unique<Jacobi>(A);
    }
    else if (preconditioner == "multigrid")
    {
        M = std::make_unique<MultiGrid2D>(grid, settings.smoothingSteps, settings.smoothingWeight);
    }

    std::unique_ptr<Solver> solver;
    if (M)
    {
        solver = std::make_unique<SolverPCG>(settings.tolerance, settings.maxIterations, *M);
    }
    else
    {
        solver = std::make_unique<SolverCG>(settings.tolerance, settings.maxIterations);
    }
    Eigen::VectorXd u = solver->Solve(A, f);

    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
    return {u, solver->GetNumberOfIterations(), solver->HasConverged(), elapsed.count()};
}

/// Writes `x y u_h [u_exact]` lines with a blank line after each row, the layout of gnuplot's splot.
void WriteSolution(const std::string &fileName, const Grid2D &grid, const Eigen::VectorXd &u,
                   const std::optional<Eigen::VectorXd> &exactSolution)
{
    std::ofstream file(fileName);
    if (!file.is_open())
    {
        throw std::runtime_error("Cannot write the output file '" + fileName + "'");
    }
    file << "# x y u_h" << (exactSolution ? " u_exact" : "") << "\n";
    file << std::setprecision(12);
    for (int j = 0; j < grid.GetNy(); j++)
    {
        for (int i = 0; i < grid.GetNx(); i++)
        {
            const int k = grid.GetIndex(i, j);
            file << (i + 1) * grid.GetHx() << " " << (j + 1) * grid.GetHy() << " " << u(k);
            if (exactSolution)
            {
                file << " " << (*exactSolution)(k);
            }
            file << "\n";
        }
        file << "\n";
    }
}

/// Solve mode: one solve on the grid of the input file, with a report.
void RunSolve(const Settings &settings)
{
    const Grid2D grid(settings.Nx, settings.Ny, settings.Lx, settings.Ly);
    const LinearOperator2D A(grid);
    const DiscreteProblem problem = MakeDiscreteProblem(settings.problem, grid);
    const std::string preconditioner = (settings.solver == "cg") ? "none" : settings.preconditioner;

    std::cout << "Grid        : " << grid.GetNx() << " x " << grid.GetNy() << " interior points on [0, "
              << grid.GetLx() << "] x [0, " << grid.GetLy() << "], hx = " << grid.GetHx() << ", hy = " << grid.GetHy() << "\n";
    std::cout << "Problem     : " << settings.problem << "\n";
    std::cout << "Solver      : " << (preconditioner == "none" ? "CG" : "PCG, " + preconditioner + " preconditioner");
    if (preconditioner == "multigrid")
    {
        std::cout << " (" << settings.smoothingSteps << " + " << settings.smoothingSteps
                  << " damped Jacobi sweeps, omega = " << settings.smoothingWeight << ")";
    }
    std::cout << "\nTolerance   : " << settings.tolerance << " on ||f - A u|| / ||f||, at most "
              << settings.maxIterations << " iterations\n\n";

    const SolveResult result = TimedSolve(preconditioner, settings, grid, A, problem.rightHandSide);
    const double residual = (problem.rightHandSide - A.ComputeMatVectProduct(result.solution)).norm() /
                            problem.rightHandSide.norm();

    std::cout << (result.converged ? "Converged in " : "Did NOT converge: stopped after ") << result.iterations
              << " iterations, relative residual " << std::scientific << std::setprecision(2) << residual
              << ", " << std::fixed << std::setprecision(3) << result.seconds << " s\n";

    if (problem.exactSolution)
    {
        const Eigen::VectorXd error = result.solution - *problem.exactSolution;
        std::cout << "Error against the exact solution: max " << std::scientific << std::setprecision(3)
                  << error.lpNorm<Eigen::Infinity>() << ", relative 2-norm "
                  << error.norm() / problem.exactSolution->norm() << "\n";
    }

    if (!settings.outputFile.empty())
    {
        WriteSolution(settings.outputFile, grid, result.solution, problem.exactSolution);
        std::cout << "Solution written to " << settings.outputFile << "\n";
    }
}

/// Study mode: CG, Jacobi-PCG and multigrid-PCG on n x n grids for every n of study_sizes.
void RunStudy(const Settings &settings)
{
    std::cout << "Grid-independence study: problem " << settings.problem << " on [0, " << settings.Lx << "] x [0, "
              << settings.Ly << "], tolerance " << settings.tolerance << " on ||f - A u|| / ||f||\n"
              << "Iterations and wall-clock seconds; multigrid times include building the hierarchy.\n"
              << "* = stopped at max_iterations without converging.\n\n";
    std::cout << std::setw(6) << "n" << std::setw(10) << "unknowns" << " |" << std::setw(8) << "CG"
              << std::setw(10) << "time" << " |" << std::setw(12) << "Jacobi-PCG" << std::setw(10) << "time"
              << " |" << std::setw(8) << "MG-PCG" << std::setw(10) << "time" << " |" << std::setw(12)
              << "max error" << "\n";

    for (int n : settings.studySizes)
    {
        const Grid2D grid(n, n, settings.Lx, settings.Ly);
        const LinearOperator2D A(grid);
        const DiscreteProblem problem = MakeDiscreteProblem(settings.problem, grid);

        std::cout << std::setw(6) << n << std::setw(10) << grid.GetNumberOfUnknowns() << " |";
        Eigen::VectorXd multigridSolution;
        for (const std::string preconditioner : {"none", "jacobi", "multigrid"})
        {
            const SolveResult result = TimedSolve(preconditioner, settings, grid, A, problem.rightHandSide);
            const std::string iterations = std::to_string(result.iterations) + (result.converged ? "" : "*");
            std::cout << std::setw(preconditioner == "jacobi" ? 12 : 8) << iterations << std::setw(10)
                      << std::fixed << std::setprecision(3) << result.seconds << " |";
            if (preconditioner == "multigrid")
            {
                multigridSolution = result.solution;
            }
        }

        // Discretization error of the multigrid solution, when the exact solution is known
        if (problem.exactSolution)
        {
            std::cout << std::setw(12) << std::scientific << std::setprecision(3)
                      << (multigridSolution - *problem.exactSolution).lpNorm<Eigen::Infinity>();
        }
        else
        {
            std::cout << std::setw(12) << "-";
        }
        std::cout << "\n";
    }
}

/// Reads the input file named on the command line and runs the requested mode.
int main(int argc, char *argv[])
{
    if (argc > 2)
    {
        std::cerr << "Usage: " << argv[0] << " [input file]\n";
        return EXIT_FAILURE;
    }
    const std::string inputFile = (argc == 2) ? argv[1] : MFS_DEFAULT_INPUT;

    try
    {
        const Settings settings = ReadSettings(inputFile);
        std::cout << "Input file  : " << inputFile << "\n";
        if (settings.mode == "study")
        {
            RunStudy(settings);
        }
        else
        {
            RunSolve(settings);
        }
    }
    catch (const std::exception &error)
    {
        std::cerr << "Error: " << error.what() << "\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
