# Matrix-Free Iterative Solvers for Elliptic Problems

**Programming Concepts in Scientific Computing – EPFL**  
**Project 8 – December 2026**

## 1. Use of AI tools

AI tools were used as assistance during the project for:
- Understanding the mathematical concepts behind the numerical methods.
- Assistance with manufactured solutions, input handling and the main program.
- Unit test design and review.
- Doxygen documentation and README preparation.

The classes implemented by Andrea were hand-coded. AI was used to support the understanding of the underlying mathematical concepts.

## 2. Contributions

| Task / Component | Contribution | AI assistance |
|---|---|---|
| Grid and grid operations | Andrea, Jasper | No |
| Poisson problem | Andrea | No |
| Manufactured solutions | Jasper | Yes |
| Matrix-free linear operator | Andrea | No |
| CG and PCG solvers | Andrea | No |
| Jacobi preconditioner | Andrea | No |
| Multigrid preconditioner | Andrea | No |
| Smoother | Andrea | No |
| Input reader and main program | Jasper | Yes |
| Unit tests | Jasper | Yes |
| README and report | Andrea | Yes |
| Doxygen documentation | Jasper | Yes |
| Benchmarking | Andrea | No |

## 3. Contents

| Section | Description |
|---|---|
| 1. Use of AI tools | Description of AI assistance |
| 2. Contributions | Work distribution |
| 4. Project overview | Problem definition and objectives |
| 5. Implemented features and architecture | Main features and class structure |
| 6. Compilation and execution | Dependencies, commands and input file |
| 7. Tests | Unit tests and validation |
| 8. Benchmark results | Iterations, execution times and errors |
| 9. Doxygen documentation | Documentation generation |
| 10. Limitations and perspectives | Possible improvements |

## 4. Project overview

The objective is to solve elliptic partial differential equations using matrix-free iterative solvers.

We solve the linear system

\[
Ax=b,
\]

without explicitly assembling or storing the matrix \(A\). Matrix-vector products are computed directly from the discretized operator.

The problem considered is the two-dimensional Poisson equation:

\[
-\Delta u=f
\]

on \(\Omega=[0,L_x]\times[0,L_y]\), with homogeneous Dirichlet boundary conditions.

Numerical results are validated by comparison with manufactured analytical solutions.

## 5. Implemented features and architecture

The project includes:

- A 2D Cartesian grid and a matrix-free five-point Poisson operator.
- Conjugate Gradient (CG) and Preconditioned Conjugate Gradient (PCG) solvers.
- An analytical Jacobi preconditioner.
- A geometric multigrid preconditioner using a V-cycle, rediscretized coarse operators, weighted Jacobi smoothing and a direct coarse-grid solve.
- Manufactured analytical solutions for validation.
- An input reader allowing simulation parameters to be changed without recompilation.

The main classes are:

| Component | Responsibility |
|---|---|
| `Grid` / `Grid2D` | Grid representation |
| `Poisson` / `Poisson2D` | Poisson problem |
| `ManufacturedSolution` | Analytical test cases |
| `LinearOperator2D` | Matrix-free operator |
| `Solver` / `SolverCG` / `SolverPCG` | Iterative solvers |
| `Preconditioner` / `Jacobi` / `MultiGrid2D` | Preconditioners |
| `Smoother` / `JacobiSmoother` | Multigrid smoothing |
| `InputReader` | Input parameter management |

Abstract base classes for solvers, preconditioners and smoothers allow different implementations to share common interfaces.

## 6. Compilation and execution

### Requirements

- C++ compiler
- CMake
- Eigen
- Doxygen (optional)
- Graphviz (optional, for class diagrams)

### Compile

From the project root directory:

```bash
cmake -S . -B build
cmake --build build -j 8
```

### Run

```bash
./build/main input.txt
```

The program runs:
1. CG.
2. PCG with Jacobi preconditioning.
3. PCG with multigrid preconditioning.

It then compares the numerical solutions with the analytical solution and reports the errors.

### Input file

Example of `input.txt`:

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

| Parameter | Description |
|---|---|
| `Nx`, `Ny` | Number of interior grid points |
| `Lx`, `Ly` | Domain dimensions |
| `solution` | Manufactured solution |
| `tolerance` | Convergence tolerance |
| `max_iter` | Maximum number of iterations |
| `V_levels` | Number of multigrid levels |
| `MinSize` | Minimum grid size for coarsening |
| `smoothing_iterations` | Number of smoothing iterations |
| `smoother_omega` | Weighted Jacobi relaxation parameter |

Use the exact parameter names expected by the program.

## 7. Tests

The unit test suite covers:

- Grid construction and properties.
- Input reading, default values and invalid inputs.
- Matrix-free operator behavior.
- Preconditioners and smoothers.
- Solver behavior.
- Multigrid operations and V-cycle properties.

**Test status: 25 unit tests passed.**

To compile and run the tests:

```bash
cmake --build build --target unit_tests -j 8
cd build
ctest --output-on-failure
cd ..
```

## 8. Benchmark results

The three solvers were compared using different grid sizes and manufactured solutions. Execution times correspond to single runs and are therefore indicative.

### 8.1 Number of iterations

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

### 8.2 Execution time (seconds)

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

### 8.3 Absolute error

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

### 8.4 Relative error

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

### 8.5 Discussion

For the polynomial solution, the number of CG and Jacobi-PCG iterations increases significantly with grid size, from 242 to 958. In contrast, multigrid PCG remains at 8 iterations.

The multigrid method is also faster for the polynomial test cases, particularly on larger grids. However, its setup and application costs make it slower for the sine and two-mode cases in these measurements.

The one-iteration convergence observed for the sine solution should be investigated further.

## 9. Doxygen documentation

The source code uses Doxygen-style comments.

Generate a configuration file if needed:

```bash
doxygen -g Doxyfile
```

Configure the source directories and HTML output in `Doxyfile`, then generate the documentation:

```bash
doxygen Doxyfile
open docs/html/index.html
```

## 10. Limitations and perspectives

- Repeat benchmark measurements and compute average execution times.
- Investigate the one-iteration convergence observed for the sine solution.
- Compare performance with an Eigen sparse direct solver.
- Extend the implementation to three-dimensional Poisson problems.
- Improve input validation and expand the unit test suite.