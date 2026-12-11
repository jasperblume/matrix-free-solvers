#include "ManufacturedSolution.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>

// *******************
// ***** Methods *****
// *******************

// Build the exact solution and the matching right-hand side of a named test problem
ManufacturedSolution2D MakeManufacturedSolution(const std::string &name, double Lx, double Ly)
{
    const double pi = std::numbers::pi;

    if (name == "sine")
    {
        auto u = [=](double x, double y)
        {
            return std::sin(pi * x / Lx) * std::sin(pi * y / Ly);
        };
        auto f = [=](double x, double y)
        {
            return pi * pi * (1.0 / (Lx * Lx) + 1.0 / (Ly * Ly)) * u(x, y);
        };
        return {u, f};
    }

    if (name == "two-modes")
    {
        auto mode = [=](int kx, int ky, double x, double y)
        {
            return std::sin(kx * pi * x / Lx) * std::sin(ky * pi * y / Ly);
        };
        // -Laplacian of mode (kx, ky) is pi^2 (kx^2 / Lx^2 + ky^2 / Ly^2) times the mode
        auto eigenvalue = [=](int kx, int ky)
        {
            return pi * pi * (kx * kx / (Lx * Lx) + ky * ky / (Ly * Ly));
        };
        auto u = [=](double x, double y)
        {
            return mode(1, 1, x, y) + 0.5 * mode(2, 3, x, y);
        };
        auto f = [=](double x, double y)
        {
            return eigenvalue(1, 1) * mode(1, 1, x, y) + 0.5 * eigenvalue(2, 3) * mode(2, 3, x, y);
        };
        return {u, f};
    }

    if (name == "polynomial")
    {
        auto u = [=](double x, double y)
        {
            return x * (Lx - x) * y * (Ly - y);
        };
        auto f = [=](double x, double y)
        {
            return 2.0 * y * (Ly - y) + 2.0 * x * (Lx - x);
        };
        return {u, f};
    }

    throw std::invalid_argument("Unknown problem '" + name + "' (expected sine, two-modes or polynomial)");
}

// List the names accepted by MakeManufacturedSolution
std::vector<std::string> GetManufacturedSolutionNames()
{
    return {"sine", "two-modes", "polynomial"};
}
