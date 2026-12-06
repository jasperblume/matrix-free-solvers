#include "Grid2D.hpp"

Grid2D::Grid2D(int Nx, int Ny, double Lx, double Ly)
    : Grid(Nx, Ny, Lx, Ly)
{
}

int Grid2D::GetNumberOfUnknowns() const
{
    return GetNx() * GetNy();
}

int Grid2D::GetNumberOfPoints() const
{
    return GetNxTotal() * GetNyTotal();
}

int Grid2D::GetGridIndex(int i, int j) const
{
    return i + j * GetNxTotal();
}

int Grid2D::GetIndex(int i, int j) const
{
    return i + j * GetNx();
}

Eigen::VectorXd Grid2D::DiscretizeGrid(std::function<double(double x, double y)> &f) const
{
    double SpaceX = GetHx();
    double Spacey = GetHy();
    Eigen::VectorXd v(GetNumberOfPoints());
    for (int j = 0; j < GetNyTotal(); j++)
    {
        for (int i = 0; i < GetNxTotal(); i++)
        {

            v(GetGridIndex(i, j)) = f(i * SpaceX, j * Spacey);
        }
    }
    return v;
}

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

Grid2D Grid2D::Coarsen() const
{
    return Grid2D((GetNx() - 1) / 2, (GetNy() - 1) / 2, GetLx(), GetLy());
}
