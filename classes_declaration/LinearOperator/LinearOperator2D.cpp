#include "LinearOperator2D.hpp"
#include <cmath>

// *******************
// *** Constructor ***
// *******************

// Specific constructor
LinearOperator2D::LinearOperator2D(const Grid2D &grid)
    : mgrid(grid)
{
}

// *******************
// ***** Methods *****
// *******************

// Apply the 5-point stencil: A u approximates -Laplacian(u)
Eigen::VectorXd LinearOperator2D::ComputeMatVectProduct(const Eigen::VectorXd &u) const
{
    double Hx2 = pow(mgrid.GetHx(), 2);
    double Hy2 = pow(mgrid.GetHy(), 2);

    int Nx = mgrid.GetNx();
    int Ny = mgrid.GetNy();

    Eigen::VectorXd Approx(Nx * Ny);

    double u0, u1, u2, u3, u4;

    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            int k = mgrid.GetIndex(i, j);
            int k1 = mgrid.GetIndex(i - 1, j);
            int k2 = mgrid.GetIndex(i + 1, j);
            int k3 = mgrid.GetIndex(i, j - 1);
            int k4 = mgrid.GetIndex(i, j + 1);

            // Neighbours outside the grid are boundary points, where u = 0
            u0 = u[k];
            u1 = (i > 0) ? u[k1] : 0.0;
            u2 = (i < Nx - 1) ? u[k2] : 0.0;
            u3 = (j > 0) ? u[k3] : 0.0;
            u4 = (j < Ny - 1) ? u[k4] : 0.0;

            Approx[k] = ((-u1 + 2 * u0 - u2) / Hx2) + ((-u3 + 2 * u0 - u4) / Hy2);
        }
    }

    return Approx;
}

// Analytic diagonal of the 5-point stencil, the same at every point
Eigen::VectorXd LinearOperator2D::GetDiagonal() const
{
    double Hx2 = pow(mgrid.GetHx(), 2);
    double Hy2 = pow(mgrid.GetHy(), 2);
    return Eigen::VectorXd::Constant(mgrid.GetNumberOfUnknowns(), (2.0 / Hx2) + (2.0 / Hy2));
}
