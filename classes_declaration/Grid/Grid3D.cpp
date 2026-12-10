#include "Grid3D.hpp"

// *******************
// *** Constructor ***
// *******************

// Specific constructor
Grid3D::Grid3D(int Nx, int Ny, int Nz, double Lx, double Ly, double Lz)
    : Grid(Nx, Ny, Lx, Ly), mNz(Nz), mLz(Lz), mHz(Lz / (Nz + 1))
{
}

// *******************
// ***** Methods *****
// *******************

// Get the private Nz variable
int Grid3D::GetNz() const
{
    return mNz;
}

// Get the private Lz variable
double Grid3D::GetLz() const
{
    return mLz;
}

// Get the private Hz variable
double Grid3D::GetHz() const
{
    return mHz;
}

// Compute the number of unknowns in the system
int Grid3D::GetNumberOfUnknowns() const
{
    return GetNx() * GetNy() * mNz;
}

// Extract the vector index out of the grid (See convention)
int Grid3D::GetIndex(int i, int j, int l) const
{
    return i + GetNx() * (j + GetNy() * l);
}

// Discretize a function over the interior points of our grid
Eigen::VectorXd Grid3D::Discretize(std::function<double(double x, double y, double z)> f) const
{
    Eigen::VectorXd v(GetNumberOfUnknowns());
    for (int l = 0; l < mNz; ++l)
    {
        const double z = (l + 1) * mHz;
        for (int j = 0; j < GetNy(); ++j)
        {
            const double y = (j + 1) * GetHy();
            for (int i = 0; i < GetNx(); ++i)
            {
                const double x = (i + 1) * GetHx();
                v(GetIndex(i, j, l)) = f(x, y, z);
            }
        }
    }
    return v;
}

// Build the next coarser grid, with twice the spacing
Grid3D Grid3D::Coarsen() const
{
    return Grid3D((GetNx() - 1) / 2, (GetNy() - 1) / 2, (mNz - 1) / 2,
                  GetLx(), GetLy(), mLz);
}
