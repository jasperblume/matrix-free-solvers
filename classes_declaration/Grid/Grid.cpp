#include "Grid.hpp"

#include <stdexcept>

// *******************
// *** Constructor ***
// *******************

// Specific constructor, rejects grids without interior points or with a non-positive length
Grid::Grid(int Nx, int Ny, double Lx, double Ly)
    : mNx(Nx), mNy(Ny), mLx(Lx), mLy(Ly),
      mHx(Lx / (Nx + 1)), mHy(Ly / (Ny + 1))
{
    if (Nx < 1 || Ny < 1)
    {
        throw std::invalid_argument("Grid: Nx and Ny must be at least 1");
    }
    // Written as !(L > 0) so that NaN is rejected too
    if (!(Lx > 0.0) || !(Ly > 0.0))
    {
        throw std::invalid_argument("Grid: Lx and Ly must be positive");
    }
}

// *******************
// ***** Methods *****
// *******************

// Get the private Nx variable
int Grid::GetNx() const
{
    return mNx;
}

// Get the private Ny variable
int Grid::GetNy() const
{
    return mNy;
}

// Get the private Lx variable
double Grid::GetLx() const
{
    return mLx;
}

// Get the private Ly variable
double Grid::GetLy() const
{
    return mLy;
}

// Get the private Hx variable
double Grid::GetHx() const
{
    return mHx;
}

// Get the private Hy variable
double Grid::GetHy() const
{
    return mHy;
}
