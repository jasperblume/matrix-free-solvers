#include "JacobiSmoother.hpp"

// *******************
// *** Constructor ***
// *******************

// Specific constructor
JacobiSmoother::JacobiSmoother(const double omega, const int iter)
    : mOmega(omega)
{
    SetIter(iter);
}

// *******************
// ***** Methods *****
// *******************

// Smooth function
Eigen::VectorXd JacobiSmoother::Smooth(const Grid &Grid,
                                       const LinearOperator &A,
                                       const Eigen::VectorXd &f,
                                       const Eigen::VectorXd &u) const
{
    int n = u.size();

    Eigen::VectorXd u_smooth_old = u;
    Eigen::VectorXd u_smooth_new(n);

    Eigen::VectorXd res(n);

    double hx = Grid.GetHx();
    double hy = Grid.GetHy();
    int unknows = Grid.GetNx() * Grid.GetNy();
    double A_inv = 1 / ((2. / pow(hx, 2)) + (2. / pow(hy, 2)));
    Eigen::VectorXd InvA = Eigen::VectorXd::Constant(unknows, A_inv);

    for (int i = 0; i < GetIter(); i++)
    {
        res = f - A.ComputeMatVectProduct(u_smooth_old);
        u_smooth_new = u_smooth_old + mOmega * InvA.cwiseProduct(res);

        u_smooth_old = u_smooth_new;
    }

    return u_smooth_old;
}