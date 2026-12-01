#include "classes_declaration/Grid/Grid.hpp"
#include "classes_declaration/Grid/Grid2D.hpp"
#include "classes_declaration/Grid/Grid3D.hpp"

#include "classes_declaration/Poisson/Poisson.hpp"
#include "classes_declaration/Poisson/Poisson2D.hpp"
#include "classes_declaration/Poisson/Poisson3D.hpp"

#include "classes_declaration/LinearOperator/LinearOperator2D.hpp"
// #include "classes_declaration/LinearOperator/LinearOperator3D.hpp"

#include "classes_declaration/Solver/Solver.hpp"
#include "classes_declaration/Solver/SolverCG.hpp"

#include <iostream>
#include <cmath>

void print(const Eigen::VectorXd &u_approx, const Eigen::VectorXd &u_exact);

int Nx = 10;
int Ny = 10;
double Lx = 11;
double Ly = 11;

std::function<double(double, double)> u = [](double x, double y)
{
    return std::sin((M_PI * x) / Lx) * std::sin((M_PI * y) / Ly);
};

std::function<double(double, double)>
    f = [](double x, double y)
{
    return pow(M_PI, 2) * ((1.0 / pow(Lx, 2)) + (1.0 / (pow(Ly, 2)))) * u(x, y);
};

int main()
{
    double tol = 1e-6;
    int maxIter = 100;

    Grid2D MyGrid(Nx, Ny, Lx, Ly);
    Poisson2D MyPb(MyGrid, u, f);
    LinearOperator2D A(MyGrid);
    SolverCG MySolver(tol, maxIter);

    Eigen::VectorXd u_exact = MyPb.GetExactSolution();
    Eigen::VectorXd f_vect = MyPb.GetRightHandSide();

    Eigen::VectorXd u_approx(MyGrid.GetNumberOfUnknowns());

    u_approx = MySolver.Solve(A, f_vect);

    std::cout << "Solution (approx | exact) :\n";
    print(u_approx, u_exact);

    return 0;
}

void print(const Eigen::VectorXd &u_approx, const Eigen::VectorXd &u_exact)
{
    for (int i = 0; i < u_approx.size(); i++)
    {
        std::cout << u_approx[i] << " | " << u_exact[i] << std::endl;
    }
}