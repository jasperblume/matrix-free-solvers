cmake_minimum_required(VERSION 3.20)
project(MatrixFreeSolvers
    VERSION 1.0
    DESCRIPTION "Matrix-free CG and PCG solvers for the 2D Poisson equation"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include(FetchContent)

# *************
# *** Eigen ***
# *************

# Use an installed Eigen if there is one, otherwise download 3.4.0 at
# configure time. Only the headers are needed: SOURCE_SUBDIR points to a
# folder without a CMakeLists.txt, so Eigen's own CMake project (and its
# test suite) is not added to the build.
find_package(Eigen3 3.3 QUIET NO_MODULE)
if(NOT TARGET Eigen3::Eigen)
    message(STATUS "Eigen not found on the system: downloading Eigen 3.4.0")
    FetchContent_Declare(
        Eigen
        GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
        GIT_TAG 3.4.0
        GIT_SHALLOW TRUE
        GIT_PROGRESS TRUE
        SOURCE_SUBDIR do-not-add-to-build)
    FetchContent_MakeAvailable(Eigen)
    add_library(Eigen3::Eigen INTERFACE IMPORTED)
    target_include_directories(Eigen3::Eigen INTERFACE ${eigen_SOURCE_DIR})
endif()

# ****************
# *** Warnings ***
# ****************

# Applied target by target to our own code, never to Eigen or GoogleTest.
if(MSVC)
    set(MFS_WARNINGS /W4)
else()
    set(MFS_WARNINGS -Wall -Wextra -Wpedantic)
endif()

# ***************
# *** Library ***
# ***************

# All classes, shared by the executable and the tests.
add_library(matrix_free_solvers STATIC
    classes_declaration/Grid/Grid.cpp
    classes_declaration/Grid/Grid2D.cpp
    classes_declaration/Grid/Grid3D.cpp

    classes_declaration/LinearOperator/LinearOperator2D.cpp

    classes_declaration/Preconditioner/Jacobi.cpp
    classes_declaration/Preconditioner/MultiGrid.cpp
    classes_declaration/Preconditioner/MultiGrid2D.cpp

    classes_declaration/Poisson/Poisson.cpp
    classes_declaration/Poisson/Poisson2D.cpp
    classes_declaration/Poisson/Poisson3D.cpp
    classes_declaration/Poisson/ManufacturedSolution.cpp

    classes_declaration/Solver/Solver.cpp
    classes_declaration/Solver/SolverCG.cpp
    classes_declaration/Solver/SolverPCG.cpp

    classes_declaration/Input/InputReader.cpp
)
target_include_directories(matrix_free_solvers PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/classes_declaration
)
target_link_libraries(matrix_free_solvers PUBLIC Eigen3::Eigen)
target_compile_options(matrix_free_solvers PRIVATE ${MFS_WARNINGS})

# ******************
# *** Executable ***
# ******************

add_executable(main main.cpp)
target_link_libraries(main PRIVATE matrix_free_solvers)
target_compile_options(main PRIVATE ${MFS_WARNINGS})
