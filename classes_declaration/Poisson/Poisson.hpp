#ifndef POISSON_HPP
#define POISSON_HPP

#include <Eigen/Dense>

class Poisson
{
private:
    // Variables
    Eigen::VectorXd mExactSolution;
    Eigen::VectorXd mF;

protected:
    // Constructor
    Poisson() = default;

    // Methods
    void SetExactSolution(const Eigen::VectorXd &v);
    void SetRightHandSide(const Eigen::VectorXd &v);

public:
    // Destructor
    virtual ~Poisson() = default;

    // Methods
    const Eigen::VectorXd &GetExactSolution() const;
    const Eigen::VectorXd &GetRightHandSide() const;
};

#endif