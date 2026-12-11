# Matrix-free solvers for the 2D Poisson equation

EPFL MATH-458 *Programming Concepts in Scientific Computing*, project 8, by Andrea Montoneri and Jasper Blume.

We solve −Δu = f on Ω = [0, Lx] × [0, Ly] with u = 0 on the boundary. The 5-point finite-difference stencil on a uniform grid turns the equation into a linear system A u = f, which is symmetric positive definite (SPD). The system is solved with conjugate gradients (CG) and preconditioned conjugate gradients (PCG) **without ever assembling A**: the solvers only call a function that applies the stencil to a vector.

There are two preconditioners: Jacobi, M = diag(A), and a geometric multigrid V-cycle. With multigrid, PCG needs the same number of iterations (8) on every grid. CG and Jacobi-PCG need about twice as many each time the grid spacing is halved.

The reading plan and meeting notes are in [Useful/PLAN.md](https://github.com/jasperblume/matrix-free-solvers/blob/main/Useful/PLAN.md), the project statement in `Useful/Project_description.pdf`.

## How to compile

Requirements:

- CMake 3.20 or newer and a C++20 compiler. Tested with GCC 13.3 and Clang 18 on Linux, warning-free with `-Wall -Wextra -Wpedantic`.
- Eigen 3.4 and GoogleTest. Both are taken from the system when installed. Otherwise CMake downloads them the first time it configures, which needs internet access.
- Optional: Doxygen for the documentation, and Graphviz for its class diagrams.

From the repository folder:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build              # 45 tests
cmake --build build --target doc    # documentation in build/doc/html/index.html
```

In CLion, open the repository folder and run the `main` configuration, which reads `input/solve.txt`. To use another input file, add it under *Run → Edit Configurations… → main → Program arguments*, e.g. `$ProjectFileDir$/input/study.txt`. The tests run from the `unit_tests` configuration. Timings are only meaningful in a Release profile (*Settings → Build, Execution, Deployment → CMake → +*).

## Usage

```bash
./build/main [input file]           # default: input/solve.txt of the source tree
```

Every option comes from the input file, so changing the solver, the grid or the problem never needs a recompile. A typical run:

```text
$ ./build/main input/solve.txt
Input file  : input/solve.txt
Grid        : 127 x 127 interior points on [0, 1] x [0, 1], hx = 0.0078125, hy = 0.0078125
Problem     : sine
Solver      : PCG, multigrid preconditioner (2 + 2 damped Jacobi sweeps, omega = 0.8)
Tolerance   : 1e-10 on ||f - A u|| / ||f||, at most 10000 iterations

Converged in 8 iterations, relative residual 8.96e-12, 0.017 s
Error against the exact solution: max 5.020e-05, relative 2-norm 5.020e-05
```

### Input files

The file has one `key = value` per line, and everything after `#` is a comment. A key that is left out takes its default. A misspelt key, an invalid value or a malformed line stops the program with a message giving the file, the line and the key.

| Key | Values | Default | Meaning |
|---|---|---|---|
| `mode` | `solve`, `study` | `solve` | one solve, or the solver comparison below |
| `Nx`, `Ny` | integers ≥ 1 | 127, `Nx` | interior grid points per direction (solve mode) |
| `Lx`, `Ly` | > 0 | 1, 1 | domain size |
| `problem` | `sine`, `two-modes`, `polynomial`, `random` | `sine` | test problem, see below |
| `solver` | `cg`, `pcg` | `pcg` | iterative method |
| `preconditioner` | `jacobi`, `multigrid` | `multigrid` | preconditioner of `pcg` |
| `tolerance` | > 0 | 1e-10 | stop when ‖f − A u‖₂ / ‖f‖₂ ≤ tolerance |
| `max_iterations` | ≥ 1 | 10000 | iteration limit |
| `smoothing_steps` | ≥ 1 | 2 | multigrid: damped Jacobi sweeps before and after each coarse-grid correction |
| `smoothing_weight` | (0, 1] | 0.8 | multigrid: damping factor ω |
| `study_sizes` | list of n | 15 31 63 127 255 | study mode: grids of n × n points |
| `output_file` | path | none | solve mode: write `x y u_h u_exact` lines for gnuplot |

Test problems, all zero on the boundary:

- `sine`: u = sin(πx/Lx) sin(πy/Ly), the validation case of the project statement. It is an eigenvector of A, so CG converges on it in one iteration.
- `two-modes`: u = sin(πx/Lx) sin(πy/Ly) + ½ sin(2πx/Lx) sin(3πy/Ly).
- `polynomial`: u = x(Lx − x) y(Ly − y). The 5-point stencil is exact on quadratics, so the discrete solution equals u at the grid points.
- `random`: a random right-hand side with a fixed seed, and no exact solution. It is the right input for comparing solvers.

Three example files are provided:

- `input/solve.txt`: one solve, with every key explained;
- `input/study.txt`: the grid-independence study;
- `input/validation.txt`: the second-order convergence check.

In `study` mode, the program solves the problem on every grid of `study_sizes` with CG, Jacobi-PCG and multigrid-PCG, and prints the iterations and times side by side.

### Program flow

1. `main` reads and checks the input file with `InputReader`.
2. It builds the grid (`Grid2D`) and the problem: `Poisson2D` samples the exact solution and f from `MakeManufacturedSolution`, or a random right-hand side is drawn. It also builds the matrix-free operator (`LinearOperator2D`).
3. It builds the preconditioner (`Jacobi` or `MultiGrid2D`) and the solver (`SolverCG` or `SolverPCG`) named in the file.
4. The solver runs from u = 0. The program then prints the number of iterations, the true relative residual, the time and the error against the exact solution, and writes the solution to a file if asked.

## Implementation

### Class hierarchy

```text
Grid                     interior points and spacing, hx = Lx / (Nx + 1)
├── Grid2D               index i + j*Nx, Discretize, Coarsen, Restrict, Prolongate
└── Grid3D               (3D extension)

LinearOperator           matrix-free A: ComputeMatVectProduct(u), GetDiagonal()
├── LinearOperator2D     5-point stencil on a Grid2D
└── LinearOperator3D     (3D extension, not implemented)

Poisson                  sampled right-hand side f and exact solution
├── Poisson2D
└── Poisson3D            (3D extension)

Preconditioner           ApplyPrecond(r) = M⁻¹ r
├── Jacobi               M = diag(A)
└── MultiGrid            V-cycle, independent of the dimension (abstract)
    └── MultiGrid2D      grid hierarchy, one LinearOperator2D per level, grid transfers

Solver                   tolerance, iteration limit, statistics of the last solve
├── SolverCG
└── SolverPCG            holds a Preconditioner

InputReader              key = value input files
ManufacturedSolution2D   test problems (u, f = −Δu) by name
```

Each family is an abstract base class with one concrete class per variant, so a new variant does not touch the code that uses the family. The main design points:

- **Matrix-free interface.** Solvers and preconditioners only see `LinearOperator`: the product A u, and the diagonal of A computed analytically (2/hx² + 2/hy² for the 5-point stencil). The coarsest multigrid level is the one place where a matrix is formed: it is assembled from the action of the operator on unit vectors.
- **One stopping test for every solver.** CG and PCG both stop on the relative residual ‖f − A u‖₂ / ‖f‖₂, so the iteration counts of different preconditioners are comparable. The solvers record their iterations and residual and leave printing to the caller.
- **Multigrid split by dimension.** `MultiGrid` holds the V-cycle, the smoother and the coarse solve. `MultiGrid2D` supplies the grids, the rediscretized operators and the transfers, and those transfers live in `Grid2D` next to the index convention they depend on. A 3D multigrid only needs the 3D grid transfers and a `MultiGrid3D`.
- **Errors.** Invalid input (grid sizes, lengths, tolerances, smoother parameters, unknown problem names) raises an exception, which `main` reports. Internal size mismatches are checked with `assert` in Debug builds.

### Multigrid preconditioner

`MultiGrid2D` coarsens the grid by a factor 2 per direction, coarse point I sitting on fine point 2I + 1. It continues while the coarser grid keeps at least 3 points per direction, so a grid of 2ᵏ − 1 points ends at 3 × 3. One V-cycle on level ℓ for A_ℓ x = b, starting from x = 0, does the following:

1. ν sweeps of damped Jacobi, x ← x + ω D⁻¹(b − A_ℓ x);
2. restriction of the residual by full weighting R (stencil ¹⁄₁₆ [1 2 1; 2 4 2; 1 2 1]), a recursive V-cycle on level ℓ + 1, then bilinear interpolation P of the correction;
3. ν more Jacobi sweeps.

On the coarsest grid the system is solved directly by a Cholesky factorization computed once. Each level uses its own 5-point operator (rediscretization), not the Galerkin product R A P.

PCG needs the preconditioner to be SPD. The V-cycle is SPD for four reasons:

- damped Jacobi is self-adjoint in the A inner product and is applied the same number of times before and after the correction;
- P = 4 Rᵀ exactly, since `Prolongate` is written as the transpose of `Restrict`;
- every level operator is SPD and the coarse solve is exact;
- 0 < ω ≤ 1 makes the smoother convergent, which keeps the V-cycle positive definite and not merely symmetric.

The tests check symmetry and positivity numerically. The default ω = 0.8 damps high frequencies best for the 2D Laplacian with hx = hy (smoothing factor 0.6).

## Features

- Matrix-free 5-point Laplacian on rectangles with homogeneous Dirichlet conditions.
- CG and PCG, with iteration count, relative residual and convergence status of every solve.
- Jacobi preconditioner with the analytic diagonal.
- Geometric multigrid V-cycle preconditioner: rediscretized coarse operators, symmetric damped Jacobi smoothing, full weighting and bilinear interpolation, direct coarse solve.
- Validation against exact solutions, including the sine solution of the statement.
- One executable driven by an input file, with a solve mode, a study mode comparing the three solvers over grid sizes, and gnuplot output.
- GoogleTest suite run by CTest, Doxygen documentation, `.clang-format` style file.

## Tests

`ctest --test-dir build` runs 42 GoogleTest cases (`tests/`) and 3 runs of the executable (`tests/input/`):

| Test file | What it checks |
|---|---|
| `GridTest.cpp` | spacing, the index convention, `Discretize`, input validation, `Coarsen`, bilinear `Prolongate`, `Restrict` preserving constants, P = 4 Rᵀ on random vectors |
| `LinearOperatorTest.cpp` | one column of the stencil, zero boundary values, grids one point wide, symmetry and positivity, exactness on the polynomial problem, the sine as an eigenvector with its analytic eigenvalue, the analytic diagonal against eᵢᵀ A eᵢ |
| `SolverTest.cpp` | CG recovers the polynomial solution exactly; the sine error is O(h²); CG converges in one iteration on the sine; the iteration limit is reported; zero right-hand side; Jacobi-PCG takes the same steps as CG and reaches the requested residual; multigrid-PCG iterations stay within 2 of each other for n = 15 to 127 while Jacobi-PCG grows by more than 1.7× per refinement |
| `MultiGridTest.cpp` | hierarchy depth, rejection of grids that do not coarsen and of bad smoother parameters, exact single-level solve, a symmetric positive definite V-cycle, a V-cycle contraction factor below 0.2 on every grid |
| `InputTest.cpp` | parsing, defaults, malformed files, wrong value types, unknown keys; f = −Δu and zero boundary values of every test problem |
| `main_*` (CTest) | the executable on a solve, a study, and a file with a misspelt key |

The suite passes in Release and in Debug, where Eigen also checks every index.

## Results

Measured in a Release build on a 2.3 GHz Intel Xeon (wall-clock seconds, one thread).

**Validation** (`input/validation.txt`): the sine solution on [0, 1] × [0, 2], n × n points, tolerance 10⁻¹². The maximum error falls by 4 each time h halves, which is second-order convergence.

| n | hx | max error | ratio |
|---:|---:|---:|---:|
| 15 | 1/16 | 3.219e-03 | |
| 31 | 1/32 | 8.036e-04 | 4.01 |
| 63 | 1/64 | 2.008e-04 | 4.00 |
| 127 | 1/128 | 5.020e-05 | 4.00 |
| 255 | 1/256 | 1.255e-05 | 4.00 |

**Grid independence** (`input/study.txt`, plus n = 511): random right-hand side on [0, 1]², tolerance 10⁻¹⁰. Multigrid times include building the hierarchy.

| n | unknowns | CG | time | Jacobi-PCG | time | MG-PCG | time |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 15 | 225 | 54 | 0.000 | 54 | 0.000 | 8 | 0.000 |
| 31 | 961 | 112 | 0.002 | 112 | 0.002 | 8 | 0.001 |
| 63 | 3 969 | 223 | 0.013 | 223 | 0.014 | 8 | 0.004 |
| 127 | 16 129 | 443 | 0.101 | 443 | 0.107 | 8 | 0.016 |
| 255 | 65 025 | 878 | 1.055 | 878 | 1.343 | 8 | 0.093 |
| 511 | 261 121 | 1733 | 10.306 | 1733 | 11.378 | 8 | 0.344 |

CG iterations double with each refinement, as √κ(A) = O(1/h) predicts. Jacobi-PCG takes exactly the same iterations as CG, because the diagonal of A is constant and the preconditioner only rescales the residual. Multigrid-PCG needs 8 iterations on every grid. Its time grows like the number of unknowns, 30 times less than CG's at n = 511.

## Limitations and problems

- Only rectangles, uniform grids and homogeneous Dirichlet conditions.
- Multigrid needs Nx and Ny that can be halved until the coarsest grid has at most 1024 unknowns; sizes 2ᵏ − 1 always work. Other sizes are rejected with a message.
- Point Jacobi is a weak smoother on stretched cells. On [0, 1] × [0, 2] with n × n points (hy = 2hx), multigrid-PCG needs 9, 12, 15, 17 and 17 iterations for n = 15 to 255. The count stays bounded but is higher than on square cells.
- `LinearOperator2D` keeps a reference to its grid and `SolverPCG` to its preconditioner, so both must outlive the object that uses them (stated in the documentation).
- The 3D classes are incomplete: `Grid3D` and `Poisson3D` exist, but `LinearOperator3D` has no stencil yet and is not built.
- `SolverCG` repeats the loop of `SolverPCG` with M = I.

Two problems we met:

- **The first PCG stopped on the preconditioned residual ‖z‖ / ‖f‖.** With Jacobi that ended it about 4/h² times too early: on 127 × 127 it stopped after 165 iterations, with relative error 3.7e-8, while CG ran 242 iterations to 6.5e-13.
- **The stencil read outside its input vector on grids one point wide.** This happened on every coarsest multigrid level of 1 × 1 points. A Release build gives no sign of it. Only a Debug build caught it, through Eigen's index check.

Both have regression tests.

## TODOs and perspectives

- 3D Poisson: the 7-point `LinearOperator3D`, grid transfers in `Grid3D`, and a `MultiGrid3D` reusing the `MultiGrid` V-cycle.
- Comparison with a sparse direct solver (`Eigen::SimplicialLLT` on the assembled matrix), in time and memory as n grows.
- Smoothers for anisotropic grids (line relaxation or semi-coarsening); symmetric Gauss–Seidel; W-cycles and full multigrid.
- Non-homogeneous Dirichlet conditions, moved to the right-hand side.
- Write `SolverCG` as `SolverPCG` with an identity preconditioner.
- Parallelize the stencil and the vector updates (OpenMP).

## Contributions and AI disclosure

Andrea Montoneri wrote the linear operator, Poisson and solver classes (`LinearOperator*`, `Poisson*`, `Solver`, `SolverCG`, `SolverPCG`), the Jacobi preconditioner and the first `main.cpp` pipeline with its test problems. Jasper Blume wrote the project plan, set up the repository and wrote the grid classes (`Grid`, `Grid2D`, `Grid3D`).

The following parts were **generated by an LLM**: Claude Opus 5.5 (Anthropic), on 10 December 2026, in a session run by Jasper Blume. Every commit containing them says so in its message (`LLM-generated: written by Claude Opus 5.5 …`, with a `Co-Authored-By: Claude` line).

- the multigrid preconditioner (`MultiGrid`, `MultiGrid2D`) and the grid transfers and input validation in `Grid2D`;
- `InputReader`, `ManufacturedSolution2D`, the input-driven `main.cpp` with its study mode, and the files in `input/`;
- the test suite in `tests/`;
- the CMake restructuring (library target, warnings, Eigen and GoogleTest found or downloaded, Doxygen target) and `.clang-format`;
- the Doxygen comments in all headers;
- in Andrea's classes: the fixes of the PCG stopping test, of the stencil on one-point-wide grids and of the missing virtual destructors; the solver statistics; the analytic `GetDiagonal`; the removal of an unused grid reference;
- this README.
