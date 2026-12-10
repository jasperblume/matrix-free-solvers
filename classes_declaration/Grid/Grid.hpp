#ifndef GRID_HPP
#define GRID_HPP

/**
 * \brief Uniform grid of interior points on [0, Lx] x [0, Ly] (x [0, Lz] in 3D).
 *
 * Base class of Grid2D and Grid3D. It stores what every dimension shares:
 * the number of interior points and the spacing in x and y.
 *
 * Nx, Ny count interior points only; boundary values (u = 0) are not stored.
 * Spacing is \f$h_x = L_x / (N_x + 1)\f$, \f$h_y = L_y / (N_y + 1)\f$.
 */
class Grid
{
private:
    // Variables
    int mNx;    ///< Number of interior points in x.
    int mNy;    ///< Number of interior points in y.
    double mLx; ///< Length of the domain in x.
    double mLy; ///< Length of the domain in y.
    double mHx; ///< Grid spacing in x, Lx / (Nx + 1).
    double mHy; ///< Grid spacing in y, Ly / (Ny + 1).

protected:
    // Constructor
    /**
     * \brief Only derived classes (Grid2D, Grid3D) may construct a Grid.
     * \param Nx Number of interior points in x, at least 1.
     * \param Ny Number of interior points in y, at least 1.
     * \param Lx Length of the domain in x, positive.
     * \param Ly Length of the domain in y, positive.
     * \throws std::invalid_argument if a size or a length is out of range.
     */
    Grid(int Nx, int Ny, double Lx, double Ly);

public:
    // Destructor
    virtual ~Grid() = default;

    // Methods
    /// Number of interior points in x.
    int GetNx() const;
    /// Number of interior points in y.
    int GetNy() const;
    /// Length of the domain in x.
    double GetLx() const;
    /// Length of the domain in y.
    double GetLy() const;
    /// Grid spacing in x.
    double GetHx() const;
    /// Grid spacing in y.
    double GetHy() const;
};

#endif
