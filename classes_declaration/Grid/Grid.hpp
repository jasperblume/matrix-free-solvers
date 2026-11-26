#ifndef GRID_HPP
#define GRID_HPP

class Grid
{
private:
    // Variables
    int mNx;
    int mNy;
    double mLx;
    double mLy;
    double mHx;
    double mHy;

public:
    // Methods
    int GetNx() const;
    int GetNy() const;
    double GetLx() const;
    double GetLy() const;
    double GetHx() const;
    double GetHy() const;

protected:
    // Methods
    void SetHx() const;
    void SetHy() const;
};

#endif