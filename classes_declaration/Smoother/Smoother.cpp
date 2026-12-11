#include "Smoother.hpp"

// *******************
// ***** Methods *****
// *******************

// Set the number of iteration private variable
void Smoother::SetIter(int iter)
{
    mIter = iter;
}

// Get the number of iteration private variable
int Smoother::GetIter() const
{
    return mIter;
}