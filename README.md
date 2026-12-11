# Matrix-Free Iterative Solvers for Elliptic Problems

**Programming Concepts in Scientific Computing – EPFL**  
**Project 8 – December 2026**

## 1. Project overview

The objective of this project is to solve elliptic partial differential equations using matrix-free iterative solvers.

We consider the linear system

\[
Ax=b,
\]

where the matrix \(A\) is never explicitly assembled or stored. Instead, matrix-vector products are computed directly from the discretized differential operator.

The problem used for validation is the two-dimensional Poisson equation:

\[
-\Delta u=f
\]

on a rectangular domain \(\Omega=[0,L_x]\times[0,L_y]\), with homogeneous Dirichlet boundary conditions.

The numerical solution is validated by comparing it with a manufactured analytical solution.

## 2. Implemented features

The project includes the following features:

- **2D Cartesian grid:** management of grid dimensions, spacings and unknowns.
- **Matrix-free Poisson operator:** application of the five-point finite-difference stencil without assembling the matrix.
- **Conjugate Gradient (CG):** iterative solver for symmetric positive definite systems.
- **Preconditioned Conjugate Gradient (PCG):** implementation supporting different preconditioners.
- **Jacobi preconditioner:** based on the analytical inverse diagonal of the discretized operator.
- **Geometric multigrid preconditioner:** V-cycle with rediscretized coarse operators, smoothing and a direct coarse-grid solve.
- **Weighted Jacobi smoother:** used in the multigrid V-cycle.
- **Manufactured solutions:** analytical solutions used to construct the right-hand side and validate the numerical results.
- **Input file:** grid, solver and multigrid parameters can be changed without recompiling the program.

## 3. Code architecture

The code is organized into classes with separate responsibilities.

| Component | Responsibility |
|---|---|
| `Grid` / `Grid2D` | Grid representation and grid operations |
| `Poisson` / `Poisson2D` | Poisson problem and solution data |
| `ManufacturedSolution` | Definition of analytical test cases |
| `LinearOperator2D` | Matrix-free application of the discretized operator |
| `Solver` | Common solver interface |
| `SolverCG` | Conjugate Gradient algorithm |
| `SolverPCG` | Preconditioned Conjugate Gradient algorithm |
| `Preconditioner` | Common preconditioner interface |
| `Jacobi` | Jacobi preconditioner |
| `MultiGrid2D` | Geometric multigrid V-cycle preconditioner |
| `Smoother` | Common smoother interface |
| `JacobiSmoother` | Weighted Jacobi smoothing |
| `InputReader` | Reading and checking simulation parameters |

The use of abstract base classes for solvers, preconditioners and smoothers allows different implementations to be used through common interfaces.

## 4. Compilation and execution

### Requirements

- C++ compiler supporting the required C++ standard.
- CMake.
- Eigen library.
- Doxygen (optional, for generating the documentation).
- Graphviz (optional, for Doxygen class diagrams).

### Compile the project

From the root directory of the project:

```bash
cmake -S . -B build
cmake --build build -j 8
```

### Run the program

The executable reads its parameters from an input file:

```bash
./build/main input.txt
```

The program computes the solution using:

1. Conjugate Gradient (CG).
2. PCG with Jacobi preconditioning.
3. PCG with multigrid preconditioning.

It then compares the numerical solutions with the analytical solution and reports the errors.

### Input file

The simulation parameters are defined in `input.txt`.

Example:

```ini
# Grid parameters
Nx = 255
Ny = 255
Lx = 1.0
Ly = 1.0

# Manufactured solution
solution = polynomial

# Solver parameters
tolerance = 1e-10
max_iter = 10000

# Multigrid parameters
V_levels = 4
MinSize = 7
smoothing_iterations = 3
smoother_omega = 0.6666666667
```

The parameters are:

| Parameter | Description |
|---|---|
| `Nx`, `Ny` | Number of interior grid points in each direction |
| `Lx`, `Ly` | Domain dimensions |
| `solution` | Manufactured solution to use |
| `tolerance` | Solver convergence tolerance |
| `max_iter` | Maximum number of solver iterations |
| `V_levels` | Number of multigrid levels |
| `MinSize` | Minimum grid size for coarsening |
| `smoothing_iterations` | Number of smoothing iterations |
| `smoother_omega` | Weighted Jacobi relaxation parameter |

The input file must use the exact parameter names expected by the program.

## 5. Tests

The project includes a unit test suite covering the main components and their expected behavior.

The tests cover:

- Grid construction and grid properties.
- Input reading, default values and invalid input.
- Matrix-free operator behavior.
- Preconditioner behavior.
- Smoother behavior.
- Solver behavior.
- Multigrid operations and V-cycle properties.

**Current test status:** 25 unit tests passed.

To compile and run the tests:

```bash
cmake --build build --target unit_tests -j 8
cd build
ctest --output-on-failure
cd ..
```

## 6. Benchmark results

The three solvers were compared using different grid sizes and manufactured solutions.

The reported execution times correspond to single runs and should therefore be interpreted as indicative measurements.

### 6.1 Number of iterations

| Solution | Grid | CG | PCG Jacobi | PCG Multigrid |
|---|---:|---:|---:|---:|
| Sine | 127 × 127 | 1 | 1 | 7 |
| Sine | 255 × 255 | 1 | 1 | 7 |
| Sine | 511 × 511 | 1 | 1 | 7 |
| Two modes | 63 × 63 | 4 | 4 | 7 |
| Two modes | 255 × 255 | 7 | 7 | 7 |
| Two modes | 511 × 511 | 14 | 14 | 7 |
| Polynomial | 127 × 127 | 242 | 242 | 8 |
| Polynomial | 255 × 255 | 488 | 488 | 8 |
| Polynomial | 511 × 511 | 958 | 958 | 8 |

### 6.2 Execution time (seconds)

| Solution | Grid | CG | PCG Jacobi | PCG Multigrid |
|---|---:|---:|---:|---:|
| Sine | 127 × 127 | 0.0144 | 0.0108 | 0.2407 |
| Sine | 255 × 255 | 0.0345 | 0.0265 | 1.0571 |
| Sine | 511 × 511 | 0.0953 | 0.0973 | 10.8734 |
| Two modes | 63 × 63 | 0.0261 | 0.0208 | 0.2326 |
| Two modes | 255 × 255 | 0.1182 | 0.1087 | 1.0877 |
| Two modes | 511 × 511 | 0.8051 | 0.8527 | 10.8916 |
| Polynomial | 127 × 127 | 0.8432 | 0.8886 | 0.2649 |
| Polynomial | 255 × 255 | 6.7867 | 7.0642 | 1.2137 |
| Polynomial | 511 × 511 | 53.9367 | 57.1282 | 12.3612 |

### 6.3 Absolute error

| Solution | Grid | CG | PCG Jacobi | PCG Multigrid |
|---|---:|---:|---:|---:|
| Sine | 127 × 127 | 3.21286e-3 | 3.21286e-3 | 3.21286e-3 |
| Sine | 255 × 255 | 1.60639e-3 | 1.60639e-3 | 1.60639e-3 |
| Sine | 511 × 511 | 8.03192e-4 | 8.03192e-4 | 8.03192e-4 |
| Two modes | 63 × 63 | 1.24116e-2 | 1.24116e-2 | 1.24116e-2 |
| Two modes | 255 × 255 | 6.20490e-3 | 6.20490e-3 | 6.20490e-3 |
| Two modes | 511 × 511 | 3.10233e-3 | 3.10233e-3 | 3.10233e-3 |
| Polynomial | 127 × 127 | 2.75893e-12 | 2.75893e-12 | 9.72097e-14 |
| Polynomial | 255 × 255 | 4.55050e-12 | 4.55050e-12 | 1.11013e-13 |
| Polynomial | 511 × 511 | 7.35086e-12 | 7.35086e-12 | 4.27249e-13 |

### 6.4 Relative error

| Solution | Grid | CG | PCG Jacobi | PCG Multigrid |
|---|---:|---:|---:|---:|
| Sine | 127 × 127 | 5.02009e-5 | 5.02009e-5 | 5.02009e-5 |
| Sine | 255 × 255 | 1.25499e-5 | 1.25499e-5 | 1.25499e-5 |
| Sine | 511 × 511 | 3.13747e-6 | 3.13747e-6 | 3.13747e-6 |
| Two modes | 63 × 63 | 1.73458e-4 | 1.73458e-4 | 1.73458e-4 |
| Two modes | 255 × 255 | 4.33580e-5 | 4.33580e-5 | 4.33580e-5 |
| Two modes | 511 × 511 | 1.08391e-5 | 1.08391e-5 | 1.08391e-5 |
| Polynomial | 127 × 127 | 6.46624e-13 | 6.46624e-13 | 2.27835e-14 |
| Polynomial | 255 × 255 | 5.33261e-13 | 5.33261e-13 | 1.30094e-14 |
| Polynomial | 511 × 511 | 4.30715e-13 | 4.30715e-13 | 2.50341e-14 |

### 6.5 Discussion

The results show that the multigrid preconditioner maintains a nearly constant number of iterations as the grid is refined, particularly for the polynomial test case.

For this test case, the number of CG and Jacobi-PCG iterations increases from 242 to 958, whereas PCG with multigrid requires only 8 iterations across the tested grid sizes.

The execution times also show the benefit of multigrid for the polynomial test case, especially on larger grids.

For the sine and two-mode cases, the multigrid setup and application costs are higher than the CG and Jacobi-PCG execution times in these measurements.

The sine results, where CG and Jacobi-PCG converge in one iteration for every grid size, should be interpreted with care and checked against the solver stopping criterion and the corresponding manufactured solution.

## 7. Doxygen documentation

The source code is documented using Doxygen-style comments.

To generate the documentation, first create a configuration file if one does not already exist:

```bash
doxygen -g Doxyfile
```

Configure the `Doxyfile` to include the source headers and generate HTML documentation. Then run:

```bash
doxygen Doxyfile
```

The generated documentation can be opened with:

```bash
open docs/html/index.html
```

## 8. Contributions and use of AI tools

Complete the following table to identify the contributions of each group member and the use of AI tools. Be precise about which parts were written, modified, reviewed or tested with AI assistance.

| Task / Component | Student 1 | Student 2 | AI assistance |
|---|---|---|---|
| Grid and grid operations | [To complete] | [To complete] | [Yes / No – details] |
| Poisson problem and manufactured solutions | [To complete] | [To complete] | [Yes / No – details] |
| Matrix-free linear operator | [To complete] | [To complete] | [Yes / No – details] |
| CG and PCG solvers | [To complete] | [To complete] | [Yes / No – details] |
| Jacobi preconditioner | [To complete] | [To complete] | [Yes / No – details] |
| Multigrid preconditioner | [To complete] | [To complete] | [Yes / No – details] |
| Smoother | [To complete] | [To complete] | [Yes / No – details] |
| Input reader and main program | [To complete] | [To complete] | [Yes / No – details] |
| Unit tests | [To complete] | [To complete] | [Yes – assistance with test design/review] |
| README and report | [To complete] | [To complete] | [Yes – drafting and editing assistance] |
| Doxygen documentation | [To complete] | [To complete] | [Yes – assistance with documentation comments and setup] |
| Benchmarking and analysis | [To complete] | [To complete] | [Yes / No – details] |

AI tools were used as an assistance tool for parts of the project, including README preparation, test-related work and Doxygen documentation. The final implementation and the exact extent of AI-generated or AI-assisted code should be identified by the group.

## 9. Limitations and perspectives

Possible improvements and extensions include:

- Repeat benchmark measurements and report average execution times.
- Investigate the unusually low iteration counts observed for the sine solution.
- Improve benchmark output and automatic result recording.
- Compare performance with an Eigen sparse direct solver.
- Extend the implementation to three-dimensional Poisson problems.
- Improve input validation and error reporting.
- Expand the unit test suite and documentation.

