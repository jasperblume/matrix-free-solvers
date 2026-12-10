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

# One central executable, driven by an input file; without an argument it
# reads input/solve.txt of the source tree.
add_executable(main main.cpp)
target_link_libraries(main PRIVATE matrix_free_solvers)
target_compile_options(main PRIVATE ${MFS_WARNINGS})
target_compile_definitions(main PRIVATE MFS_DEFAULT_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/input/solve.txt")

# *************
# *** Tests ***
# *************

# BUILD_TESTING (ON by default) comes from CTest. GoogleTest is taken from
# the system when installed, otherwise downloaded at configure time.
include(CTest)
if(BUILD_TESTING)
    find_package(GTest QUIET)
    if(NOT TARGET GTest::gtest_main)
        message(STATUS "GoogleTest not found on the system: downloading GoogleTest 1.17.0")
        # Same C runtime as our targets on MSVC; nothing to install
        set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
        set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
        FetchContent_Declare(
            googletest
            GIT_REPOSITORY https://github.com/google/googletest.git
            GIT_TAG v1.17.0
            GIT_SHALLOW TRUE)
        FetchContent_MakeAvailable(googletest)
    endif()

    add_executable(unit_tests
        tests/GridTest.cpp
        tests/LinearOperatorTest.cpp
        tests/SolverTest.cpp
        tests/MultiGridTest.cpp
        tests/InputTest.cpp
    )
    target_link_libraries(unit_tests PRIVATE matrix_free_solvers GTest::gtest_main)
    target_compile_options(unit_tests PRIVATE ${MFS_WARNINGS})

    # One CTest test per TEST(). PRE_TEST lists them when ctest runs, so a
    # build never fails because the test executable cannot start.
    include(GoogleTest)
    gtest_discover_tests(unit_tests DISCOVERY_MODE PRE_TEST)

    # The executable itself, on small input files
    add_test(NAME main_solve COMMAND main ${CMAKE_CURRENT_SOURCE_DIR}/tests/input/solve_small.txt)
    set_tests_properties(main_solve PROPERTIES PASS_REGULAR_EXPRESSION "Converged in")
    add_test(NAME main_study COMMAND main ${CMAKE_CURRENT_SOURCE_DIR}/tests/input/study_small.txt)
    set_tests_properties(main_study PROPERTIES PASS_REGULAR_EXPRESSION "MG-PCG")
    add_test(NAME main_rejects_unknown_key COMMAND main ${CMAKE_CURRENT_SOURCE_DIR}/tests/input/unknown_key.txt)
    set_tests_properties(main_rejects_unknown_key PROPERTIES PASS_REGULAR_EXPRESSION "unknown key 'tolerence'")
endif()

# *********************
# *** Documentation ***
# *********************

# 'cmake --build <build dir> --target doc' writes <build dir>/doc/html/index.html.
# Formulas are rendered by MathJax in the browser, so LaTeX is not needed;
# class diagrams are drawn by Graphviz (dot) when it is installed.
find_package(Doxygen OPTIONAL_COMPONENTS dot)
if(DOXYGEN_FOUND)
    set(DOXYGEN_PROJECT_NAME "Matrix-free solvers")
    set(DOXYGEN_PROJECT_BRIEF "${PROJECT_DESCRIPTION}")
    set(DOXYGEN_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/doc)
    set(DOXYGEN_USE_MDFILE_AS_MAINPAGE ${CMAKE_CURRENT_SOURCE_DIR}/README.md)
    set(DOXYGEN_EXTRACT_ALL YES)
    set(DOXYGEN_EXTRACT_PRIVATE YES)
    set(DOXYGEN_EXTRACT_STATIC YES)
    set(DOXYGEN_USE_MATHJAX YES)
    set(DOXYGEN_GENERATE_TREEVIEW YES)
    set(DOXYGEN_UML_LOOK YES)
    doxygen_add_docs(doc
        ${CMAKE_CURRENT_SOURCE_DIR}/README.md
        ${CMAKE_CURRENT_SOURCE_DIR}/main.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/classes_declaration
        COMMENT "Generating API documentation with Doxygen")
else()
    message(STATUS "Doxygen not found: the 'doc' target is not available")
endif()
