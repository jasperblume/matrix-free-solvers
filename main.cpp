#include "classes_declaration/Grid/Grid.hpp"
#include "classes_declaration/Grid/Grid2D.hpp"

#include "classes_declaration/Poisson/Poisson.hpp"
#include "classes_declaration/Poisson/Poisson2D.hpp"

#include "classes_declaration/LinearOperator/LinearOperator2D.hpp"

#include "classes_declaration/Preconditioner/Preconditioner.hpp"
#include "classes_declaration/Preconditioner/Jacobi.hpp"
#include "classes_declaration/Preconditioner/MultiGrid2D.hpp"

#include "classes_declaration/Smoother/Smoother.hpp"
#include "classes_declaration/Smoother/JacobiSmoother.hpp"

#include "classes_declaration/Solver/Solver.hpp"
#include "classes_declaration/Solver/SolverCG.hpp"
#include "classes_declaration/Solver/SolverPCG.hpp"

#include <iostream>
#include <cmath>

void print(const Eigen::VectorXd &u_approx, const Eigen::VectorXd &u_exact);

// int Nx = 127;
// int Ny = 127;

int Nx = 1023;
int Ny = 1023;
double Lx = 1;
double Ly = 1;
/*
std::function<double(double, double)> u = [](double x, double y)
{
    return std::sin((M_PI * x) / Lx) * std::sin((M_PI * y) / Ly);
};

std::function<double(double, double)>
    f = [](double x, double y)
{
    return pow(M_PI, 2) * ((1.0 / pow(Lx, 2)) + (1.0 / (pow(Ly, 2)))) * u(x, y);
};
*/

// TEST 1 : Mode sinusoïdal différent
auto u1 = [](double x, double y)
{
    return sin(M_PI * x / Lx) * sin(2 * M_PI * y / Ly);
};

auto f1 = [](double x, double y)
{
    return M_PI * M_PI * (1.0 / (Lx * Lx) + 4.0 / (Ly * Ly)) * sin(M_PI * x / Lx) * sin(2 * M_PI * y / Ly);
};

// TEST 2 : Combinaison de deux modes
auto u2 = [](double x, double y)
{
    return sin(M_PI * x / Lx) * sin(M_PI * y / Ly) + 0.5 * sin(2 * M_PI * x / Lx) * sin(3 * M_PI * y / Ly);
};

auto f2 = [](double x, double y)
{
    return M_PI * M_PI * (1.0 / (Lx * Lx) + 1.0 / (Ly * Ly)) * sin(M_PI * x / Lx) * sin(M_PI * y / Ly) + 0.5 * M_PI * M_PI * (4.0 / (Lx * Lx) + 9.0 / (Ly * Ly)) * sin(2 * M_PI * x / Lx) * sin(3 * M_PI * y / Ly);
};

// TEST 3 : Fonction polynomiale
auto u3 = [](double x, double y)
{
    return x * (Lx - x) * y * (Ly - y);
};

auto f3 = [](double x, double y)
{
    return 2.0 * y * (Ly - y) + 2.0 * x * (Lx - x);
};

int main()
{
    const double tol = 1e-10;
    const int maxIter = 10000;

    Grid2D MyGrid(Nx, Ny, Lx, Ly);
    Poisson2D MyPb(MyGrid, u1, f1);
    LinearOperator2D A(MyGrid);
    SolverCG MySolver1(tol, maxIter);

    double hx = MyGrid.GetHx();
    double hy = MyGrid.GetHy();
    int unknows = MyGrid.GetNumberOfUnknowns();
    double A_inv = 1 / ((2. / pow(hx, 2)) + (2. / pow(hy, 2)));

    Eigen::VectorXd InvA = Eigen::VectorXd::Constant(unknows, A_inv);
    const Jacobi &MyJacobi(InvA);

    JacobiSmoother MySmoother(2. / 3., 3);
    MultiGrid2D MyMultiGrid(4, 7, 3, MySmoother, MyGrid, A);

    SolverPCG MySolver2(tol, maxIter, MyJacobi);
    SolverPCG MySolver3(tol, maxIter, MyMultiGrid);

    Eigen::VectorXd u_exact = MyPb.GetExactSolution();
    Eigen::VectorXd f_vect = MyPb.GetRightHandSide();

    Eigen::VectorXd u_approx1(unknows);
    Eigen::VectorXd u_approx2(unknows);
    Eigen::VectorXd u_approx3(unknows);

    std::cout << "CG : ";
    u_approx1 = MySolver1.Solve(A, f_vect);

    std::cout << "PCG (JACOBI): ";
    u_approx2 = MySolver2.Solve(A, f_vect);

    std::cout << "PCG (MULTIGRID): ";
    u_approx3 = MySolver3.Solve(A, f_vect);

    // std::cout << "Solution (approx | exact) :\n";
    // print(u_approx1, u_exact);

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

    return 0;
}

void print(const Eigen::VectorXd &u_approx, const Eigen::VectorXd &u_exact)
{
    for (int i = 0; i < u_approx.size(); i++)
    {
        std::cout << u_approx[i] << " | " << u_exact[i] << std::endl;
    }
}