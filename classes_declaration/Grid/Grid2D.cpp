#include "Grid2D.hpp"

#include <array>
#include <cassert>
#include <stdexcept>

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

// Compute the number of unknowns in the system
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
    double SpaceY = GetHy();
    Eigen::VectorXd v(GetNumberOfUnknowns());
    for (int j = 0; j < GetNy(); j++)
    {
        for (int i = 0; i < GetNx(); i++)
        {
            v(GetIndex(i, j)) = f((i + 1) * SpaceX, (j + 1) * SpaceY);
        }
    }
    return v;
}

// Check that coarsening lands on fine grid points and leaves at least one point per direction
bool Grid2D::CanCoarsen() const
{
    return GetNx() >= 3 && GetNy() >= 3 && GetNx() % 2 == 1 && GetNy() % 2 == 1;
}

// Build the next coarser grid, with twice the spacing
Grid2D Grid2D::Coarsen() const
{
    if (!CanCoarsen())
    {
        throw std::logic_error("Grid2D::Coarsen: Nx and Ny must be odd and at least 3");
    }
    return Grid2D((GetNx() - 1) / 2, (GetNy() - 1) / 2, GetLx(), GetLy());
}

// Full-weighting restriction to the coarse grid
Eigen::VectorXd Grid2D::Restrict(const Eigen::VectorXd &fine) const
{
    assert(fine.size() == GetNumberOfUnknowns());
    const Grid2D coarseGrid = Coarsen();
    Eigen::VectorXd coarse(coarseGrid.GetNumberOfUnknowns());

    for (int J = 0; J < coarseGrid.GetNy(); J++)
    {
        for (int I = 0; I < coarseGrid.GetNx(); I++)
        {
            // Fine point under the coarse point; its 8 neighbours are always interior points
            const int i = 2 * I + 1;
            const int j = 2 * J + 1;

            const double centre = fine(GetIndex(i, j));
            const double edges = fine(GetIndex(i - 1, j)) + fine(GetIndex(i + 1, j)) +
                                 fine(GetIndex(i, j - 1)) + fine(GetIndex(i, j + 1));
            const double corners = fine(GetIndex(i - 1, j - 1)) + fine(GetIndex(i + 1, j - 1)) +
                                   fine(GetIndex(i - 1, j + 1)) + fine(GetIndex(i + 1, j + 1));

            coarse(coarseGrid.GetIndex(I, J)) = (4.0 * centre + 2.0 * edges + corners) / 16.0;
        }
    }
    return coarse;
}

// Bilinear interpolation from the coarse grid, written as the transpose of Restrict
Eigen::VectorXd Grid2D::Prolongate(const Eigen::VectorXd &coarse) const
{
    const Grid2D coarseGrid = Coarsen();
    assert(coarse.size() == coarseGrid.GetNumberOfUnknowns());
    Eigen::VectorXd fine = Eigen::VectorXd::Zero(GetNumberOfUnknowns());

    // 1D interpolation weights for the offsets -1, 0, +1; the 2D weight is their product
    const std::array<double, 3> weight = {0.5, 1.0, 0.5};

    for (int J = 0; J < coarseGrid.GetNy(); J++)
    {
        for (int I = 0; I < coarseGrid.GetNx(); I++)
        {
            const double value = coarse(coarseGrid.GetIndex(I, J));
            for (int dj = -1; dj <= 1; dj++)
            {
                for (int di = -1; di <= 1; di++)
                {
                    fine(GetIndex(2 * I + 1 + di, 2 * J + 1 + dj)) += weight[di + 1] * weight[dj + 1] * value;
                }
            }
        }
    }
    return fine;
}
