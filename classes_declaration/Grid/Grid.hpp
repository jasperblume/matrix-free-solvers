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
    int mNx;
    int mNy;
    double mLx;
    double mLy;
    double mHx;
    double mHy;

protected:
    // Only derived classes (Grid2D, Grid3D) may construct a Grid.
    Grid(int Nx, int Ny, double Lx, double Ly);

public:
    virtual ~Grid() = default;

    int GetNx() const;
    int GetNy() const;
    int GetNxTotal() const;
    int GetNyTotal() const;
    double GetLx() const;
    double GetLy() const;
    double GetHx() const;
    double GetHy() const;
};

#endif
