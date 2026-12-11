#ifndef SMOOTHER_HPP
#define SMOOTHER_HPP

#include "../LinearOperator/LinearOperator.hpp"
#include "../Grid/Grid.hpp"
#include <Eigen/Dense>

class Smoother
{
private:
    int mIter;

public:
    // Destructror
    virtual ~Smoother() = default;

    // Methods
    void SetIter(int iter);
    int GetIter() const;
    virtual Eigen::VectorXd Smooth(
        const Grid &Grid,
        const LinearOperator &A,
        const Eigen::VectorXd &f,
        const Eigen::VectorXd &u) const = 0;
};

#endif