#include "Grid.hpp"

// *******************
// *** Constructor ***
// *******************

// Specific constructor
Grid::Grid(int Nx, int Ny, double Lx, double Ly)
    : mNx(Nx), mNy(Ny), mLx(Lx), mLy(Ly),
      mHx(Lx / (Nx + 1)), mHy(Ly / (Ny + 1))
{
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
