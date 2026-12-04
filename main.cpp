#include "classes_declaration/Grid/Grid.hpp"
#include "classes_declaration/Grid/Grid2D.hpp"
#include "classes_declaration/Grid/Grid3D.hpp"

#include "classes_declaration/Poisson/Poisson.hpp"
#include "classes_declaration/Poisson/Poisson2D.hpp"
#include "classes_declaration/Poisson/Poisson3D.hpp"

#include "classes_declaration/LinearOperator/LinearOperator2D.hpp"

#include "classes_declaration/Solver/Solver.hpp"
#include "classes_declaration/Solver/SolverCG.hpp"

#include <iostream>
#include <cmath>

void print(const Eigen::VectorXd &u_approx, const Eigen::VectorXd &u_exact);

int Nx = 1000;
int Ny = 1000;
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
    double tol = 1e-10;
    int maxIter = 10000;

    Grid2D MyGrid(Nx, Ny, Lx, Ly);
    Poisson2D MyPb(MyGrid, u2, f2);
    LinearOperator2D A(MyGrid);
    SolverCG MySolver(tol, maxIter);

    Eigen::VectorXd u_exact = MyPb.GetExactSolution();
    Eigen::VectorXd f_vect = MyPb.GetRightHandSide();

    Eigen::VectorXd u_approx(MyGrid.GetNumberOfUnknowns());

    u_approx = MySolver.Solve(A, f_vect);

    // std::cout << "Solution (approx | exact) :\n";
    // print(u_approx, u_exact);

    double diff = (u_approx - u_exact).norm();
    double relativeError = (u_approx - u_exact).norm() / u_exact.norm();
    std::cout << "Error : " << diff << std::endl;
    std::cout << "Rel error : " << relativeError << std::endl;

    return 0;
}

void print(const Eigen::VectorXd &u_approx, const Eigen::VectorXd &u_exact)
{
    for (int i = 0; i < u_approx.size(); i++)
    {
        std::cout << u_approx[i] << " | " << u_exact[i] << std::endl;
    }
}