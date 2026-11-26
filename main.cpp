#include <iostream>
#include <Eigen/Dense>

int main()
{
    Eigen::VectorXd x(3);
    std::cout << "x :\n"
              << x << std::endl;
    return 0;
}