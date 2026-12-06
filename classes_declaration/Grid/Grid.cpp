#include "Grid.hpp"

Grid::Grid(int Nx, int Ny, double Lx, double Ly)
    : mNx(Nx), mNy(Ny), mLx(Lx), mLy(Ly),
      mHx(Lx / (Nx + 1)), mHy(Ly / (Ny + 1))
{
}

int Grid::GetNx() const { return mNx; }
int Grid::GetNy() const { return mNy; }
int Grid::GetNxTotal() const { return mNx + 2; }
int Grid::GetNyTotal() const { return mNy + 2; }
double Grid::GetLx() const { return mLx; }
double Grid::GetLy() const { return mLy; }
double Grid::GetHx() const { return mHx; }
double Grid::GetHy() const { return mHy; }