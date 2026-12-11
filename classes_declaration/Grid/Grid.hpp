#ifndef GRID_HPP
#define GRID_HPP

/**
 * @brief Uniform grid of interior points on [0, Lx] x [0, Ly].
 *
 * Nx, Ny count interior points only; boundary values (u = 0) are not stored.
 * Spacing is hx = Lx / (Nx + 1), hy = Ly / (Ny + 1).
 */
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

protected:
    // Constructor
    Grid(int Nx, int Ny, double Lx, double Ly);

public:
    // Destructor
    virtual ~Grid() = default;

    // Methods
    int GetNx() const;
    int GetNy() const;
    double GetLx() const;
    double GetLy() const;
    double GetHx() const;
    double GetHy() const;

    virtual int GetMaxDim() const = 0;
};

#endif
