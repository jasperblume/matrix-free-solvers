#include "MultiGrid2D.hpp"

#include <Eigen/Cholesky>

#include <iostream>

// *******************
// *** Constructor ***
// *******************

// Specific constructor
MultiGrid2D::MultiGrid2D(int lev, int minSize, int smoothIter, Smoother &smooth, Grid2D &grid, LinearOperator2D &A)
    : mLevels(lev),
      mMinSize(minSize),
      mSmoothingIter(smoothIter),
      mSmoother(smooth),
      mGrid(grid),
      mA(A)
{
}

// *******************
// ***** Methods *****
// *******************

// Apply the preconditioner to the residual
Eigen::VectorXd MultiGrid2D::ApplyPrecond(const Eigen::VectorXd &r) const
{
    int CurrentNx = mGrid.GetNx();
    int CurrentNy = mGrid.GetNy();
    double Lx = mGrid.GetLx();
    double Ly = mGrid.GetLy();

    Eigen::VectorXd CurrentR = r;

    int i = 0;

    std::vector<Eigen::VectorXd> Z_levels;
    std::vector<Eigen::VectorXd> R_levels;

    std::vector<int> Nx_levels;
    std::vector<int> Ny_levels;

    while ((i < mLevels) && (CurrentNx > mMinSize) && (CurrentNy > mMinSize))
    {

        Grid2D CurrentGrid(CurrentNx, CurrentNy, Lx, Ly);
        LinearOperator2D CurrentA(CurrentGrid);

        int newNx = (CurrentGrid.GetNx() - 1) / 2;
        int newNy = (CurrentGrid.GetNy() - 1) / 2;

        Grid2D NewGrid(newNx, newNy, Lx, Ly);

        Eigen::VectorXd z = Eigen::VectorXd::Zero(CurrentGrid.GetNumberOfUnknowns());

        Eigen::VectorXd new_r = Descent(z, CurrentR, CurrentGrid, NewGrid, CurrentA);

        Z_levels.push_back(z);
        R_levels.push_back(CurrentR);

        Nx_levels.push_back(CurrentNx);
        Ny_levels.push_back(CurrentNy);

        CurrentNx = newNx;
        CurrentNy = newNy;
        CurrentR = new_r;

        i++;
    }

    Grid2D CoarseGrid(CurrentNx, CurrentNy, Lx, Ly);
    LinearOperator2D CoarseA(CoarseGrid);
    int N = CoarseGrid.GetNumberOfUnknowns();

    Eigen::VectorXd z = DirectSolve(CoarseA, CurrentR, N);

    Z_levels.push_back(z);
    R_levels.push_back(CurrentR);

    Nx_levels.push_back(CurrentNx);
    Ny_levels.push_back(CurrentNy);

    for (int j = 0; j < i; j++)
    {
        CurrentNx = Nx_levels[i - j];
        CurrentNy = Ny_levels[i - j];

        int NewNx = Nx_levels[i - j - 1];
        int NewNy = Ny_levels[i - j - 1];

        Grid2D CurrentGrid(CurrentNx, CurrentNy, Lx, Ly);
        Grid2D NewGrid(NewNx, NewNy, Lx, Ly);

        Eigen::VectorXd &CurrentZ = Z_levels[i - j];
        Eigen::VectorXd &NewZ = Z_levels[i - j - 1];

        Eigen::VectorXd &NewR = R_levels[i - j - 1];

        NewZ = Ascent(NewR, CurrentZ, NewZ, CurrentGrid, NewGrid);
    }

    return Z_levels[0];
}

Eigen::VectorXd MultiGrid2D::Descent(Eigen::VectorXd &z, const Eigen::VectorXd &r, Grid2D &CurrentGrid, Grid2D &NewGrid, LinearOperator2D &CurrentGridOperator) const
{
    z = mSmoother.Smooth(CurrentGrid, CurrentGridOperator, r, z);
    Eigen::VectorXd res = r - CurrentGridOperator.ComputeMatVectProduct(z);
    Eigen::VectorXd new_res = Restriction(res, CurrentGrid, NewGrid);
    return new_res;
}

Eigen::VectorXd MultiGrid2D::Restriction(Eigen::VectorXd &res, Grid2D &CurrentGrid, Grid2D &NewGrid) const
{
    Eigen::VectorXd res_new = Eigen::VectorXd::Zero(NewGrid.GetNumberOfUnknowns());
    for (int j = 0; j < NewGrid.GetNy(); j++)
    {
        int j_old = 2 * j + 1;
        for (int i = 0; i < NewGrid.GetNx(); i++)
        {
            int i_old = 2 * i + 1;
            double v0 = res[CurrentGrid.GetIndex(i_old, j_old)];

            double v_t_l = res[CurrentGrid.GetIndex(i_old - 1, j_old - 1)];
            double v_t = res[CurrentGrid.GetIndex(i_old, j_old - 1)];
            double v_t_r = res[CurrentGrid.GetIndex(i_old + 1, j_old - 1)];

            double v_l = res[CurrentGrid.GetIndex(i_old - 1, j_old)];
            double v_r = res[CurrentGrid.GetIndex(i_old + 1, j_old)];

            double v_b_l = res[CurrentGrid.GetIndex(i_old - 1, j_old + 1)];
            double v_b = res[CurrentGrid.GetIndex(i_old, j_old + 1)];
            double v_b_r = res[CurrentGrid.GetIndex(i_old + 1, j_old + 1)];

            res_new[NewGrid.GetIndex(i, j)] = 1.0 / 16.0 * (4 * v0 + 2 * (v_t + v_l + v_r + v_b) + (v_t_l + v_t_r + v_b_l + v_b_r));
        }
    }

    return res_new;
}

Eigen::VectorXd MultiGrid2D::DirectSolve(LinearOperator2D &CoarseA, const Eigen::VectorXd &CoarseR, int N) const
{
    Eigen::MatrixXd MatA(N, N);

    for (int i = 0; i < N; i++)
    {
        Eigen::VectorXd e = Eigen::VectorXd::Zero(N);
        e[i] = 1.0;

        MatA.col(i) = CoarseA.ComputeMatVectProduct(e);
    }

    Eigen::LDLT<Eigen::MatrixXd> solver(MatA);
    Eigen::VectorXd z = solver.solve(CoarseR);

    return z;
}

Eigen::VectorXd MultiGrid2D::Ascent(Eigen::VectorXd &NewR, Eigen::VectorXd &CurrentZ, Eigen::VectorXd &NewZ, Grid2D &CurrentGrid, Grid2D &NewGrid) const
{
    Eigen::VectorXd Z_interp = Prolongation(CurrentZ, CurrentGrid, NewGrid);

    NewZ = NewZ + Z_interp;

    LinearOperator2D NewA(NewGrid);
    NewZ = mSmoother.Smooth(NewGrid, NewA, NewR, NewZ);
    return NewZ;
}

Eigen::VectorXd MultiGrid2D::Prolongation(Eigen::VectorXd &z, Grid2D &CurrentGrid, Grid2D &NewGrid) const
{
    Eigen::VectorXd z_new = Eigen::VectorXd::Zero(NewGrid.GetNumberOfUnknowns());
    double v0;
    double v1;
    double v2;
    double v3;
    double v4;

    int Nx = NewGrid.GetNx();
    int Ny = NewGrid.GetNy();

    for (int j = 0; j < NewGrid.GetNy(); j++)
    {
        int old_j = (j - 1) / 2;
        for (int i = 0; i < NewGrid.GetNx(); i++)
        {
            int old_i = (i - 1) / 2;
            int k = NewGrid.GetIndex(i, j);

            if (((i == 0) && (j == 0)) || ((i == (Nx - 1)) && (j == 0)) || ((i == 0) && (j == (Ny - 1))) || ((i == (Nx - 1)) && (j == (Ny - 1))))
            {
                v1 = z[CurrentGrid.GetIndex(old_i, old_j)];
                z_new[k] = v1 / 4.0;
            }
            else if ((j == 0) || (j == (Ny - 1)))
            {
                if (i % 2 != 0)
                {
                    v1 = z[CurrentGrid.GetIndex(old_i, old_j)];
                    z_new[k] = v1 / 2.0;
                }
                else
                {
                    v1 = z[CurrentGrid.GetIndex(old_i, old_j)];
                    v2 = z[CurrentGrid.GetIndex(old_i + 1, old_j)];
                    z_new[k] = (v1 + v2) / 4.0;
                }
            }
            else if ((i == 0) || (i == (Nx - 1)))
            {
                if (j % 2 != 0)
                {
                    v1 = z[CurrentGrid.GetIndex(old_i, old_j)];
                    z_new[k] = v1 / 2.0;
                }
                else
                {
                    v1 = z[CurrentGrid.GetIndex(old_i, old_j)];
                    v2 = z[CurrentGrid.GetIndex(old_i, old_j + 1)];
                    z_new[k] = (v1 + v2) / 4.0;
                }
            }
            else
            {
                if ((i % 2 != 0) && (j % 2 != 0))
                {
                    v0 = z[CurrentGrid.GetIndex(old_i, old_j)];
                    z_new[k] = v0;
                }
                else if ((i % 2 == 0) && (j % 2 == 0))
                {
                    v1 = z[CurrentGrid.GetIndex(old_i, old_j)];
                    v2 = z[CurrentGrid.GetIndex(old_i + 1, old_j)];
                    v3 = z[CurrentGrid.GetIndex(old_i, old_j + 1)];
                    v4 = z[CurrentGrid.GetIndex(old_i + 1, old_j + 1)];
                    z_new[k] = (v1 + v2 + v3 + v4) / 4.0;
                }
                else if ((i % 2 == 0) && (j % 2 != 0))
                {
                    v1 = z[CurrentGrid.GetIndex(old_i, old_j)];
                    v2 = z[CurrentGrid.GetIndex(old_i + 1, old_j)];
                    z_new[k] = (v1 + v2) / 2.0;
                }
                else if ((i % 2 != 0) && (j % 2 == 0))
                {
                    v1 = z[CurrentGrid.GetIndex(old_i, old_j)];
                    v2 = z[CurrentGrid.GetIndex(old_i, old_j + 1)];
                    z_new[k] = (v1 + v2) / 2.0;
                }
            }
        }
    }

    return z_new;
}