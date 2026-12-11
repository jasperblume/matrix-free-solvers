#include "Input/InputReader.hpp"
#include "Poisson/ManufacturedSolution.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <stdexcept>
#include <utility>

namespace
{
// Write text to a file in the temporary directory and return its path
std::string WriteInputFile(const std::string &name, const std::string &content)
{
    const std::filesystem::path path = std::filesystem::temp_directory_path() / ("mfs_test_" + name + ".txt");
    std::ofstream(path) << content;
    return path.string();
}
} // namespace

TEST(InputReaderTest, ReadsTypedValuesAndSkipsComments)
{
    const InputReader reader(WriteInputFile("typed", "# comment\n\nNx = 127\nLx=2.5   # trailing comment\n"
                                                     "solver = pcg\nsizes = 15 31 63\r\n"));
    EXPECT_EQ(reader.GetInt("Nx", 0), 127);
    EXPECT_DOUBLE_EQ(reader.GetDouble("Lx", 0.0), 2.5);
    EXPECT_EQ(reader.GetString("solver", ""), "pcg");
    EXPECT_EQ(reader.GetIntList("sizes", {}), (std::vector<int>{15, 31, 63}));
}

TEST(InputReaderTest, ReturnsDefaultsForMissingKeys)
{
    const InputReader reader(WriteInputFile("defaults", "Nx = 3\n"));
    EXPECT_FALSE(reader.Has("Ny"));
    EXPECT_EQ(reader.GetInt("Ny", 7), 7);
    EXPECT_DOUBLE_EQ(reader.GetDouble("tolerance", 1e-8), 1e-8);
    EXPECT_EQ(reader.GetString("solver", "cg"), "cg");
}

TEST(InputReaderTest, RejectsMalformedFiles)
{
    EXPECT_THROW(InputReader("does/not/exist.txt"), std::runtime_error);
    EXPECT_THROW(InputReader(WriteInputFile("no_equals", "Nx 127\n")), std::runtime_error);
    EXPECT_THROW(InputReader(WriteInputFile("no_key", "= 127\n")), std::runtime_error);
    EXPECT_THROW(InputReader(WriteInputFile("twice", "Nx = 1\nNx = 2\n")), std::runtime_error);
}

TEST(InputReaderTest, RejectsValuesOfTheWrongType)
{
    const InputReader reader(WriteInputFile("types", "Nx = 12x\nLx = abc\nsizes = 15 x\n"));
    EXPECT_THROW(reader.GetInt("Nx", 0), std::runtime_error);
    EXPECT_THROW(reader.GetDouble("Lx", 0.0), std::runtime_error);
    EXPECT_THROW(reader.GetIntList("sizes", {}), std::runtime_error);
}

// A misspelt key would otherwise be ignored silently and its default used
TEST(InputReaderTest, RejectsUnknownKeys)
{
    const InputReader reader(WriteInputFile("unknown", "Nx = 3\ntolerence = 1e-8\n"));
    EXPECT_NO_THROW(reader.CheckKeys({"Nx", "tolerence"}));
    EXPECT_THROW(reader.CheckKeys({"Nx", "tolerance"}), std::runtime_error);
}

// f = -Laplacian(u), checked against a finite difference at a few points
TEST(ManufacturedSolutionTest, RightHandSideIsMinusLaplacian)
{
    const double Lx = 1.5;
    const double Ly = 0.75;
    const double h = 1e-4;
    for (const std::string &name : GetManufacturedSolutionNames())
    {
        const ManufacturedSolution2D s = MakeManufacturedSolution(name, Lx, Ly);
        for (const auto &[x, y] : {std::pair{0.3, 0.2}, std::pair{1.1, 0.6}, std::pair{0.75, 0.375}})
        {
            const double laplacian = (s.u(x + h, y) + s.u(x - h, y) - 2.0 * s.u(x, y)) / (h * h) +
                                     (s.u(x, y + h) + s.u(x, y - h) - 2.0 * s.u(x, y)) / (h * h);
            EXPECT_NEAR(s.f(x, y), -laplacian, 1e-4 * (1.0 + std::abs(s.f(x, y)))) << name;
        }
    }
}

// Every test problem satisfies the homogeneous Dirichlet condition
TEST(ManufacturedSolutionTest, VanishesOnTheBoundary)
{
    const double Lx = 1.5;
    const double Ly = 0.75;
    for (const std::string &name : GetManufacturedSolutionNames())
    {
        const ManufacturedSolution2D s = MakeManufacturedSolution(name, Lx, Ly);
        for (double t : {0.1, 0.5, 0.9})
        {
            EXPECT_NEAR(s.u(0.0, t * Ly), 0.0, 1e-12) << name;
            EXPECT_NEAR(s.u(Lx, t * Ly), 0.0, 1e-12) << name;
            EXPECT_NEAR(s.u(t * Lx, 0.0), 0.0, 1e-12) << name;
            EXPECT_NEAR(s.u(t * Lx, Ly), 0.0, 1e-12) << name;
        }
    }
}

TEST(ManufacturedSolutionTest, RejectsUnknownName)
{
    EXPECT_THROW(MakeManufacturedSolution("cosine", 1.0, 1.0), std::invalid_argument);
}
