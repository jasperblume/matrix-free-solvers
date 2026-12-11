#ifndef MultiGrid2D_HPP
#define MultiGrid2D_HPP

#include "Preconditioner.hpp"
#include "../Smoother/Smoother.hpp"
#include "../Grid/Grid2D.hpp"
#include "../LinearOperator/LinearOperator2D.hpp"

class MultiGrid2D : public Preconditioner
{
private:
    // Variables
    int mLevels;
    int mMinSize;
    int mSmoothingIter;
    Smoother &mSmoother;
    Grid2D &mGrid;
    LinearOperator2D &mA;

    // Methods
    Eigen::VectorXd Descent(Eigen::VectorXd &z, const Eigen::VectorXd &r, Grid2D &CurrentGrid, Grid2D &NewGrid, LinearOperator2D &CurrentGridOperator) const;
    Eigen::VectorXd Ascent(Eigen::VectorXd &NewR, Eigen::VectorXd &CurrentZ, Eigen::VectorXd &NewZ, Grid2D &CurrentGrid, Grid2D &NewGrid) const;
    Eigen::VectorXd Restriction(Eigen::VectorXd &res, Grid2D &CurrentGrid, Grid2D &NewGrid) const;
    Eigen::VectorXd Prolongation(Eigen::VectorXd &res, Grid2D &CurrentGrid, Grid2D &NewGrid) const;
    Eigen::VectorXd DirectSolve(LinearOperator2D &CoarseA, const Eigen::VectorXd &CoarseR, int N) const;

public:
    // Constructor
    MultiGrid2D(
        int lev,
        int minSize,
        int mSmoothingIter,
        Smoother &smooth,
        Grid2D &grid,
        LinearOperator2D &A);

    // Methods
    Eigen::VectorXd ApplyPrecond(const Eigen::VectorXd &r) const override;
};

#endif