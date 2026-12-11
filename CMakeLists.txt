
# Initialize project
cmake_minimum_required(VERSION 3.20)
project(Project_matrix_free)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Download Eigen without adding its CMake project
include(FetchContent)

# Allow legacy FetchContent_Populate usage
if(POLICY CMP0169)
    cmake_policy(SET CMP0169 OLD)
endif()

FetchContent_Declare(
    Eigen
    GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
    GIT_TAG 3.4.0
    GIT_SHALLOW TRUE
    GIT_PROGRESS TRUE
)

FetchContent_GetProperties(Eigen)

if(NOT eigen_POPULATED)
    FetchContent_Populate(Eigen)
endif()

# Create executable
add_executable(main
    main.cpp
    classes_declaration/Grid/Grid.cpp
    classes_declaration/Grid/Grid2D.cpp

    classes_declaration/LinearOperator/LinearOperator2D.cpp

    classes_declaration/Preconditioner/Jacobi.cpp
    classes_declaration/Preconditioner/Multigrip2D.cpp

    classes_declaration/Smoother/Smoother.cpp
    classes_declaration/Smoother/JacobiSmoother.cpp

    classes_declaration/Poisson/Poisson.cpp
    classes_declaration/Poisson/Poisson2D.cpp

    classes_declaration/Solver/Solver.cpp
    classes_declaration/Solver/SolverCG.cpp
    classes_declaration/Solver/SolverPCG.cpp
)

# Include directories
target_include_directories(main SYSTEM PRIVATE
    ${eigen_SOURCE_DIR}
)

target_include_directories(main PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/classes_declaration
)
