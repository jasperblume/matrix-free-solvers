#include "classes_declaration/Grid/Grid.hpp"
#include "classes_declaration/Grid/Grid2D.hpp"

#include "classes_declaration/Poisson/Poisson.hpp"
#include "classes_declaration/Poisson/Poisson2D.hpp"
#include "classes_declaration/Poisson/ManufacturedSolution.hpp"

#include "classes_declaration/LinearOperator/LinearOperator2D.hpp"

#include "classes_declaration/Preconditioner/Preconditioner.hpp"
#include "classes_declaration/Preconditioner/Jacobi.hpp"
#include "classes_declaration/Preconditioner/MultiGrid2D.hpp"

#include "classes_declaration/Smoother/Smoother.hpp"
#include "classes_declaration/Smoother/JacobiSmoother.hpp"

#include "classes_declaration/Solver/Solver.hpp"
#include "classes_declaration/Solver/SolverCG.hpp"
#include "classes_declaration/Solver/SolverPCG.hpp"

#include "classes_declaration/Input/InputReader.hpp"

#include <iostream>
#include <cmath>
#include <stdexcept>
#include <chrono>

void print(const Eigen::VectorXd &u_approx, const Eigen::VectorXd &u_exact);

int main(int argc, char *argv[])
{
    const InputReader input(argv[1]);
    const int Nx = input.GetInt("Nx", 255);
    const int Ny = input.GetInt("Ny", 255);
    const double Lx = input.GetDouble("Lx", 1.);
    const double Ly = input.GetDouble("Ly", 1.);

    const double tol = input.GetDouble("tolerance", 1.);
    const int maxIter = input.GetInt("max_iter", 10000);

    const std::string TypeSol = input.GetString("solution", "polynomial");

    const int Levels = input.GetInt("V_levels", 4);
    const int MinSize = input.GetInt("MinSize", 7);
    const int SmoothingIter = input.GetInt("smoothing_iterations", 3);
    const double smootherOmega = input.GetDouble("smoother_omega", 2.0 / 3.0);
    Grid2D MyGrid(Nx, Ny, Lx, Ly);
    try
    {
        if (Nx <= 0 || Ny <= 0)
        {
            throw std::invalid_argument("Grid dimensions must be positive.");
        }
        if (Nx != Ny)
        {
            throw std::invalid_argument("Grid must be uniforme");
        }
        if (MyGrid.CanCoarsen() == false)
        {
            throw std::invalid_argument("Grid values can't perform coarse operation");
        }
        if (Lx <= 0. || Ly <= 0.)
        {
            throw std::invalid_argument("Lenghts must be positive.");
        }

        if (tol <= 0)
        {
            throw std::invalid_argument("Tolerence must be positive.");
        }
        if (maxIter <= 0 || SmoothingIter <= 0)
        {
            throw std::invalid_argument("Number of iterations must be positive.");
        }
        if (Levels <= 0)
        {
            throw std::invalid_argument("Number of V-cycle levels must be positive.");
        }

        if (MinSize <= 0)
        {
            throw std::invalid_argument("Minimum number of grid dimensions for V-cycle must be positive");
        }
        if (smootherOmega <= 0 || smootherOmega >= 1)
        {
            throw std::invalid_argument("Smoother omega must be between 0 and 1");
        }
    }
    catch (const std::exception &e)
    {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }

    ManufacturedSolution2D MySolution = MakeManufacturedSolution(TypeSol, Lx, Ly);

    Poisson2D MyPb(MyGrid, MySolution.u, MySolution.f);
    LinearOperator2D A(MyGrid);
    SolverCG MySolver1(tol, maxIter);

    double hx = MyGrid.GetHx();
    double hy = MyGrid.GetHy();
    int unknows = MyGrid.GetNumberOfUnknowns();
    double A_inv = 1 / ((2. / pow(hx, 2)) + (2. / pow(hy, 2)));

    Eigen::VectorXd InvA = Eigen::VectorXd::Constant(unknows, A_inv);
    const Jacobi &MyJacobi(InvA);

    JacobiSmoother MySmoother(smootherOmega, SmoothingIter);
    MultiGrid2D MyMultiGrid(Levels, MinSize, SmoothingIter, MySmoother, MyGrid, A);

    SolverPCG MySolver2(tol, maxIter, MyJacobi);
    SolverPCG MySolver3(tol, maxIter, MyMultiGrid);

    Eigen::VectorXd u_exact = MyPb.GetExactSolution();
    Eigen::VectorXd f_vect = MyPb.GetRightHandSide();

    Eigen::VectorXd u_approx1(unknows);
    Eigen::VectorXd u_approx2(unknows);
    Eigen::VectorXd u_approx3(unknows);

    std::cout << "CG : ";
    auto startCG = std::chrono::high_resolution_clock::now();
    u_approx1 = MySolver1.Solve(A, f_vect);
    auto endCG = std::chrono::high_resolution_clock::now();
    double timeCG = std::chrono::duration<double>(endCG - startCG).count();

    std::cout << "PCG (JACOBI): ";
    auto startJacobi = std::chrono::high_resolution_clock::now();
    u_approx2 = MySolver2.Solve(A, f_vect);
    auto endJacobi = std::chrono::high_resolution_clock::now();
    double timeJacobi = std::chrono::duration<double>(endJacobi - startJacobi).count();

    auto startMulti = std::chrono::high_resolution_clock::now();
    std::cout << "PCG (MULTIGRID): ";
    u_approx3 = MySolver3.Solve(A, f_vect);
    auto endMulti = std::chrono::high_resolution_clock::now();
    double timeMulti = std::chrono::duration<double>(endMulti - startMulti).count();

    double diff1 = (u_approx1 - u_exact).norm();
    double diff2 = (u_approx2 - u_exact).norm();
    double diff3 = (u_approx3 - u_exact).norm();

    double relError1 = (u_approx1 - u_exact).norm() / u_exact.norm();
    double relError2 = (u_approx2 - u_exact).norm() / u_exact.norm();
    double relError3 = (u_approx3 - u_exact).norm() / u_exact.norm();

    std::cout << "Error CG: " << diff1 << std::endl;
    std::cout << "Error PCG (Jacobi): " << diff2 << std::endl;
    std::cout << "Error PCG (Multigrid): " << diff3 << std::endl;

    std::cout << "Rel error CG: " << relError1 << std::endl;
    std::cout << "Rel error PCG (Jacobi): " << relError2 << std::endl;
    std::cout << "Rel error PCG (Multigrid): " << relError3 << std::endl;

    std::cout << "Time CG: " << timeCG << "s" << std::endl;
    std::cout << "Time PCG (Jacobi): " << timeJacobi << "s" << std::endl;
    std::cout << "Time PCG (Multigrid): " << timeMulti << "s" << std::endl;

    return 0;
}

void print(const Eigen::VectorXd &u_approx, const Eigen::VectorXd &u_exact)
{
    for (int i = 0; i < u_approx.size(); i++)
    {
        std::cout << u_approx[i] << " | " << u_exact[i] << std::endl;
    }
}