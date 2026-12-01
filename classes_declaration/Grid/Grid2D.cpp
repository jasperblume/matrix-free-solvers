#include "Grid2D.hpp"

Grid2D::Grid2D(int Nx, int Ny, double Lx, double Ly)
    : Grid(Nx, Ny, Lx, Ly)
{
}

int Grid2D::GetNumberOfUnknowns() const
{
    return GetNx() * GetNy();
}

int Grid2D::GetIndex(int i, int j) const
{
    return i + j * GetNx();
}

Eigen::VectorXd Grid2D::Discretize(std::function<double(double x, double y)> &f) const
{
    Eigen::VectorXd v(GetNumberOfUnknowns());
    for (int j = 0; j < GetNy(); ++j)
    {
        const double y = (j + 1) * GetHy();
        for (int i = 0; i < GetNx(); ++i)
        {
            const double x = (i + 1) * GetHx();
            v(GetIndex(i, j)) = f(x, y);
        }
    }
    return v;
}

Grid2D Grid2D::Coarsen() const
{
    return Grid2D((GetNx() - 1) / 2, (GetNy() - 1) / 2, GetLx(), GetLy());
}
