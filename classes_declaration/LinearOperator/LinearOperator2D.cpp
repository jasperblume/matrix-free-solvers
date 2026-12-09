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

// Approximate v ≈ -Δx with a stencil
Eigen::VectorXd LinearOperator2D::ComputeMatVectProduct(const Eigen::VectorXd &u) const
{
    double Hx2 = pow(mgrid.GetHx(), 2);
    double Hy2 = pow(mgrid.GetHy(), 2);

    int Nx = mgrid.GetNx();
    int Ny = mgrid.GetNy();

    Eigen::VectorXd Approx(Nx * Ny);

    double u0, u1, u2, u3, u4;

    int idx = 0;

    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            int k = mgrid.GetIndex(i, j);
            int k1 = mgrid.GetIndex(i - 1, j);
            int k2 = mgrid.GetIndex(i + 1, j);
            int k3 = mgrid.GetIndex(i, j - 1);
            int k4 = mgrid.GetIndex(i, j + 1);

            u0 = u[k];
            if ((j == 0) && (i == 0))
            {
                u1 = 0;
                u2 = u[k2];
                u3 = 0;
                u4 = u[k4];
            }
            else if ((j == 0) && (i == (Nx - 1)))
            {
                u1 = u[k1];
                u2 = 0;
                u3 = 0;
                u4 = u[k4];
            }
            else if ((j == (Ny - 1)) && (i == 0))
            {
                u1 = 0;
                u2 = u[k2];
                u3 = u[k3];
                u4 = 0;
            }
            else if ((j == (Ny - 1)) && (i == (Nx - 1)))
            {
                u1 = u[k1];
                u2 = 0;
                u3 = u[k3];
                u4 = 0;
            }
            else if (j == 0)
            {
                u1 = u[k1];
                u2 = u[k2];
                u3 = 0;
                u4 = u[k4];
            }
            else if (j == (Ny - 1))
            {
                u1 = u[k1];
                u2 = u[k2];
                u3 = u[k3];
                u4 = 0;
            }
            else if (i == 0)
            {
                u1 = 0;
                u2 = u[k2];
                u3 = u[k3];
                u4 = u[k4];
            }
            else if (i == (Nx - 1))
            {
                u1 = u[k1];
                u2 = 0;
                u3 = u[k3];
                u4 = u[k4];
            }
            else
            {
                u1 = u[k1];
                u2 = u[k2];
                u3 = u[k3];
                u4 = u[k4];
            }

            Approx[k] = ((-u1 + 2 * u0 - u2) / Hx2) + ((-u3 + 2 * u0 - u4) / Hy2);
            idx++;
        }
    }

    return Approx;
}