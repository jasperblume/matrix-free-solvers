#include "Grid2D.hpp"

// *******************
// *** Constructor ***
// *******************

// Specific constructor
Grid2D::Grid2D(int Nx, int Ny, double Lx, double Ly)
    : Grid(Nx, Ny, Lx, Ly)
{
    if (Nx <= 0 || Ny <= 0 || Lx <= 0.0 || Ly <= 0.0)
    {
        throw std::invalid_argument("Invalid Grid2D dimensions or lengths");
    }
}

// *******************
// ***** Methods *****
// *******************

// Compute the number of unknows in the system
int Grid2D::GetNumberOfUnknowns() const
{
    return GetNx() * GetNy();
}

// Extract the vector index out of the grid (See convention)
int Grid2D::GetIndex(int i, int j) const
{
    return i + j * GetNx();
}

// Discretize a function over the interior points of our grid
Eigen::VectorXd Grid2D::Discretize(const std::function<double(double x, double y)> &f) const
{
    double SpaceX = GetHx();
    double Spacey = GetHy();
    Eigen::VectorXd v(GetNumberOfUnknowns());
    for (int j = 0; j < GetNy(); j++)
    {
        for (int i = 0; i < GetNx(); i++)
        {

            v(GetIndex(i, j)) = f((i + 1) * SpaceX, (j + 1) * Spacey);
        }
    }
    return v;
}

// Return the maximum dimensio
int Grid2D::GetMaxDim() const
{
    if (GetNx() > GetNy())
    {
        return GetNx();
    }
    else if (GetNx() < GetNy())
    {
        return GetNy();
    }
    else
    {
        return GetNx();
    }
}

// Return either we can coarsen the grid or not
bool Grid2D::CanCoarsen() const
{
    if ((GetNx() % 2 == 0))
    {
        return false;
    }
    else if ((GetNy() % 2 == 0))
    {
        return false;
    }
    else if ((GetNx() < 3) || (GetNy() < 3))
    {
        return false;
    }
    else
    {
        return true;
    }
}