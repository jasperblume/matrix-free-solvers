#include "Grid2D.hpp"

// *******************
// *** Constructor ***
// *******************

// Specific constructor
Grid2D::Grid2D(int Nx, int Ny, double Lx, double Ly)
    : Grid(Nx, Ny, Lx, Ly)
{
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
Eigen::VectorXd Grid2D::Discretize(std::function<double(double x, double y)> &f) const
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

//
Grid2D Grid2D::Coarsen() const
{
    return Grid2D((GetNx() - 1) / 2, (GetNy() - 1) / 2, GetLx(), GetLy());
}
