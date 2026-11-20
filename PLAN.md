# Project 8: Matrix-Free Iterative Solvers for Elliptic Problems

> [!NOTE]
> This is a draft plan and will change as we go. Edit it freely, tick boxes as things get done, and say in the commit message what changed.

## The project in brief

We are solving the two-dimensional Poisson equation, $-\Delta u = f$, on a rectangle $\Omega = [0, L_x] \times [0, L_y]$ with $u = 0$ on the boundary. Poisson's equation is the standard example of an elliptic partial differential equation (PDE). It describes steady-state heat flow, electrostatic potential, and pressure in incompressible flow.

To solve it on a computer, we lay a grid over the rectangle and replace derivatives with finite differences. Each grid point gets one equation linking its value to its four neighbours, called the 5-point stencil. The result is a linear system $Ax = b$ with one unknown per grid point. On a fine grid that can mean millions of unknowns, but each row of $A$ has at most five nonzero entries.

**Matrix-free.** We never build or store $A$. All we need is a function that takes a vector $x$ and returns $Ax$ by applying the stencil at every grid point. Vectors are stored as `Eigen::VectorXd` (see the [Eigen documentation: Quick reference guide](https://libeigen.gitlab.io/eigen/docs-5.0/group__QuickRefPage.html)).

**Conjugate gradient (CG).** An iterative method for systems whose matrix is symmetric positive definite (SPD), which ours is. Each iteration needs one product with $A$ plus a few vector operations, which is why it suits a matrix-free approach. Its weakness is that the iteration count grows with the condition number of $A$. For Poisson, the condition number grows as the grid is refined: halve the grid spacing and CG needs roughly twice as many iterations.

**Preconditioning.** A preconditioner $M$ is a rough approximation of $A$ whose inverse is cheap to apply. Preconditioned conjugate gradient (PCG) effectively solves $M^{-1}Ax = M^{-1}b$. It converges faster whenever $M^{-1}A$ is better conditioned than $A$. The simplest choice is the Jacobi preconditioner, $M = \mathrm{diag}(A)$. On our uniform grid that diagonal is constant, so Jacobi changes nothing. It serves as the baseline.

**Geometric multigrid.** This is the preconditioner that matters. Simple iterations like Jacobi quickly remove error that oscillates from point to point, but barely touch smooth error. Smooth error, however, can be represented on a coarser grid, where it is cheaper to remove. Multigrid alternates smoothing on the fine grid with corrections computed on a hierarchy of coarser grids; one pass down and back up is a V-cycle. Used as a preconditioner for CG, it should make the iteration count roughly independent of grid size. Showing that is the central result of the project.

**Validation.** We check correctness against the exact solution $u(x,y) = \sin(\pi x/L_x)\sin(\pi y/L_y)$, with $f = \pi^2(1/L_x^2 + 1/L_y^2)\,u$. That right-hand side is too special to compare solvers with (see Meeting 1), so solver comparisons use a random right-hand side instead.

**Extensions**, if time allows: compare against a sparse direct solver from the Eigen library ([Eigen documentation: Quick reference guide](https://libeigen.gitlab.io/eigen/docs-5.0/group__QuickRefPage.html)), and extend to 3D Poisson.

### Required deliverables

- [ ] CG and PCG with a Jacobi preconditioner, $M = \mathrm{diag}(A)$ computed analytically
- [ ] Matrix-free solve of 2D Poisson, with vectors as `Eigen::VectorXd` (see the [Eigen documentation: Quick reference guide](https://libeigen.gitlab.io/eigen/docs-5.0/group__QuickRefPage.html))
- [ ] Validation against the analytical solution
- [ ] Geometric multigrid preconditioner for PCG: rediscretized coarse operators, symmetric smoothing, an SPD V-cycle, and a direct solve on the coarsest grid
- [ ] Grid-independent iteration counts, compared against Jacobi-preconditioned CG

## How this plan works

Each meeting has reading to do beforehand and something to build. The reading prepares the build, and the build gives the next reading something concrete to attach to. The meetings build on each other. Meeting 1's eigenvalue analysis turns three later results into one idea: CG's convergence rate (Meeting 2), the smoothing argument (Meeting 3), and why Jacobi alone is slow.

Chapter and section numbers below were drafted from memory. Check them against each book's table of contents.

---

## Meeting 0: Orientation

**Goal:** everyone can describe the whole project in a few sentences, and the repository works for everyone.

**Before the meeting (Jasper)**

- [ ] Draft this plan
- [ ] Create the GitHub repository
- [ ] Publish this plan to the repository

**Before the meeting (everyone)**

- [ ] Reread the project slide slowly
- [ ] Read [Wikipedia: Discrete Poisson equation](https://en.wikipedia.org/wiki/Discrete_Poisson_equation), the whole page (it's short)
- [ ] Read [Wikipedia: Multigrid method](https://en.wikipedia.org/wiki/Multigrid_method), the introduction and algorithm overview only

**Checkpoints**

- [ ] Write out the pipeline in four sentences, in your own words. Roughly:
    1. The PDE becomes a large, sparse SPD linear system through the 5-point stencil.
    2. The system is too large and too badly conditioned for simple iteration.
    3. CG needs only matrix–vector products, so the matrix never has to exist.
    4. A good preconditioner stops the iteration count from growing as the grid gets finer, and multigrid is that preconditioner.
- [ ] Join the repository and try a push and a pull

Don't worry if the fourth point isn't clear yet. Meetings 3 to 5 explain it.

---

## Meeting 1: The model problem

**Goal:** a working matrix-free Laplacian, and an understanding of why the system is hard to solve.

**Before the meeting, read**

- [ ] [Randall J. LeVeque, *Finite Difference Methods for Ordinary and Partial Differential Equations: Steady-State and Time-Dependent Problems*](https://tevza.org/home/course/modelling-II_2016/books/Leveque%20-%20Finite%20Difference%20Methods.pdf), chapter 3 (elliptic equations). Focus on:
    - the 5-point stencil and the ordering of unknowns;
    - truncation error and global accuracy;
    - the eigenvalues of the discrete Laplacian. They give the condition number $\kappa(A) = \Theta(h^{-2})$, and the Fourier modes that multigrid's smoothing argument rests on.
- [ ] [John Burkardt, *poisson_2d*](https://people.sc.fsu.edu/~jburkardt/py_src/poisson_2d/poisson_2d.html). Read it as working code. Map each loop to the stencil formula, see how boundary values reach the right-hand side, and find where the Jacobi updates happen.
- [ ] [Randall J. LeVeque, *Finite Difference Methods for Ordinary and Partial Differential Equations: Steady-State and Time-Dependent Problems*](https://tevza.org/home/course/modelling-II_2016/books/Leveque%20-%20Finite%20Difference%20Methods.pdf), chapter 4: the Jacobi and Gauss–Seidel sections and their convergence analysis on the model problem. They explain why Jacobi needs $O(h^{-2})$ iterations, using the eigenvalues from chapter 3.

**Build**

- [ ] Write `apply_laplacian` (the matrix-free stencil) and a Jacobi solver, essentially the code from [John Burkardt, *poisson_2d*](https://people.sc.fsu.edu/~jburkardt/py_src/poisson_2d/poisson_2d.html) ported to C++ with `Eigen::VectorXd` (see the [Eigen documentation: Quick reference guide](https://libeigen.gitlab.io/eigen/docs-5.0/group__QuickRefPage.html))
- [ ] Check the discretization on the sine problem: the maximum error should drop about 4× each time the grid spacing halves
- [ ] Count Jacobi iterations for $n = 15, 31, 63$ interior points per side. Expect about 4× growth per refinement; this is the problem the rest of the project solves.
- [ ] Verify numerically that the sampled sine solution is an eigenvector of $A$. As a result, CG solves that right-hand side in a single step, so it says nothing about solver speed.

Suggested commit: `Add matrix-free Laplacian and Jacobi solver`

---

## Meeting 2: Conjugate gradient and preconditioning

**Goal:** working CG and Jacobi-preconditioned CG, with measured iteration counts that match the theory.

**Before the meeting, read**

- [ ] [Jonathan Richard Shewchuk, *An Introduction to the Conjugate Gradient Method Without the Agonizing Pain*](https://www.cs.cmu.edu/~quake-papers/painless-conjugate-gradient.pdf), the main source for this meeting:
    - §§1–3: the quadratic form; solving an SPD system is the same as minimizing it
    - §§4–6: steepest descent and why it fails, seen through eigenvectors (don't skip §5)
    - §§7–8: conjugate directions, then CG
    - §9: convergence in terms of $\sqrt{\kappa}$. Combined with $\kappa = \Theta(h^{-2})$ from Meeting 1, predict the $O(1/h)$ iteration growth before measuring it.
    - §11: when to stop iterating
    - §12: preconditioning
    - Appendices B2 and B3: the CG and PCG pseudocode we will implement
- [ ] Optional: [Lloyd N. Trefethen and David Bau III, *Numerical Linear Algebra*](https://www.stat.uchicago.edu/~lekheng/courses/309/books/Trefethen-Bau.pdf), Lectures 38 and 40, for a more rigorous view of CG convergence through polynomials

**Build**

- [ ] Matrix-free CG
- [ ] PCG that takes any preconditioner as a function, with Jacobi as the first one
- [ ] Confirm that CG converges in one iteration on the sine right-hand side, then use a random right-hand side for every solver comparison from here on
- [ ] Table of iterations against $n$ for CG and Jacobi-preconditioned CG. Expect identical counts that roughly double with each refinement.
- [ ] Cross-check: assemble the sparse matrix once and run `Eigen::ConjugateGradient` (see the [Eigen documentation: Quick reference guide](https://libeigen.gitlab.io/eigen/docs-5.0/group__QuickRefPage.html)). The counts should match ours to within one iteration. Keep the assembled matrix; the direct-solver extension reuses it.

Suggested commits: `Add matrix-free CG`, then `Add PCG with Jacobi preconditioner`

---

## Meeting 3: Smoothing and two-grid correction

**Goal:** understand why multigrid works, and get a two-grid method running.

**Before the meeting, read**

- [ ] [William L. Briggs, Van Emden Henson and Steve F. McCormick, *A Multigrid Tutorial*, 2nd edition](https://www.researchgate.net/publication/220690328_A_Multigrid_Tutorial_2nd_Edition), chapters 1 and 2:
    - Chapter 1: model problems. Quick after Meeting 1.
    - Chapter 2: weighted Jacobi analysed mode by mode. Jacobi damps high-frequency error quickly and smooth error slowly, and a smooth mode on a fine grid looks rough on a coarser one. Those two facts are the whole idea of multigrid.
- [ ] [William L. Briggs, Van Emden Henson and Steve F. McCormick, *A Multigrid Tutorial*, 2nd edition](https://www.researchgate.net/publication/220690328_A_Multigrid_Tutorial_2nd_Edition), the first half of chapter 3: two-grid correction, interpolation, and full-weighting restriction

[William L. Briggs, Van Emden Henson and Steve F. McCormick, *A Multigrid Tutorial*, 2nd edition](https://www.researchgate.net/publication/220690328_A_Multigrid_Tutorial_2nd_Edition) develops everything in 1D first. Follow that order; the 2D operators are built from the 1D ones.

**Build**

- [ ] The smoother alone: start from a random error, apply a few weighted-Jacobi sweeps, and watch the high frequencies disappear while the smooth part remains
- [ ] Two-grid correction, with an exact solve on the coarse grid

Use $n = 2^k - 1$ interior points per side so every coarsening lands exactly on grid points.

---

## Meeting 4: The V-cycle

**Goal:** a recursive V-cycle that converges at the same rate on every grid size and is symmetric.

**Before the meeting, read**

- [ ] [William L. Briggs, Van Emden Henson and Steve F. McCormick, *A Multigrid Tutorial*, 2nd edition](https://www.researchgate.net/publication/220690328_A_Multigrid_Tutorial_2nd_Edition), the rest of chapter 3 (V-cycles, and restriction as a scaled transpose of interpolation) and chapter 4 (implementation, cost, and the convergence rates to expect)
- [ ] Re-read [Wikipedia: Multigrid method](https://en.wikipedia.org/wiki/Multigrid_method): the V-cycle pseudocode and the section on multigrid as a preconditioner. Its warning that an SPD preconditioner needs matched pre- and post-smoothing leads into Meeting 5.

**Build**

- [ ] Recursive V-cycle used as a standalone solver. The residual should shrink by about the same factor per cycle for every $n$; this is our first sight of grid independence.
- [ ] Symmetry test: for random vectors $x$ and $y$, check that $\langle Bx, y\rangle \approx \langle x, By\rangle$, where $B$ applies one V-cycle

Commit after each stage that works.

---

## Meeting 5: Multigrid as the preconditioner

**Goal:** the main result, multigrid-preconditioned CG with iteration counts that don't grow with the grid.

**Before the meeting, read**

- [ ] [Yousef Saad, *Iterative Methods for Sparse Linear Systems*, 2nd edition](https://www-users.cse.umn.edu/~saad/IterMethBook_2ndEd.pdf), §9.2 on preconditioned CG. It shows exactly where the derivation needs $M$ to be SPD, and so what breaks if the V-cycle isn't symmetric.
- [ ] [Yousef Saad, *Iterative Methods for Sparse Linear Systems*, 2nd edition](https://www-users.cse.umn.edu/~saad/IterMethBook_2ndEd.pdf), chapter 13 on multigrid; skim it. It states the ideas from [William L. Briggs, Van Emden Henson and Steve F. McCormick, *A Multigrid Tutorial*, 2nd edition](https://www.researchgate.net/publication/220690328_A_Multigrid_Tutorial_2nd_Edition) as matrix identities, which is the form we need to argue that our V-cycle is SPD. The ingredients are a symmetric smoother, restriction proportional to the transpose of interpolation, SPD coarse operators, and an exact coarse solve.

**Build**

- [ ] Plug the V-cycle into the PCG from Meeting 2 as a preconditioner function; nothing else should need to change
- [ ] Final table: iterations against $n$ for CG, Jacobi-preconditioned CG, and multigrid-preconditioned CG, with a random right-hand side. The multigrid column should stay roughly flat.
- [ ] Measure wall-clock time too. One multigrid-preconditioned iteration costs several matrix–vector products, so fewer iterations isn't automatically faster on small grids. Report where it starts to win.

---

## Meeting 6: Wrap-up

**Goal:** the required parts are finished and published, and we've decided whether to take on extensions.

- [ ] Finish anything outstanding from Meetings 1 to 5
- [ ] Write up results: the validation error table, the iteration tables, and the timings
- [ ] Publish
- [ ] Decide which extensions, if any, to pursue

---

## Meetings 7 and 8 (optional): Extensions

- [ ] **Sparse direct solve.** `Eigen::SimplicialLLT` (see the [Eigen documentation: Quick reference guide](https://libeigen.gitlab.io/eigen/docs-5.0/group__QuickRefPage.html)) on the matrix assembled in Meeting 2. The interesting comparison is how time and memory grow with $n$, not raw speed at a single size.
- [ ] **3D Poisson.** The stencil grows from 5 to 7 points, and each coarsening reduces the grid by a factor of 8 instead of 4. With code that is generic in dimension, little else changes. The condition number is still $\Theta(h^{-2})$, but the number of unknowns grows much faster, so multigrid's advantage over a direct solver widens.

---

## Sources

### Core sources, in the order we meet them

1. [Wikipedia: Discrete Poisson equation](https://en.wikipedia.org/wiki/Discrete_Poisson_equation) (Meeting 0)
2. [Wikipedia: Multigrid method](https://en.wikipedia.org/wiki/Multigrid_method) (Meetings 0 and 4)
3. [Randall J. LeVeque, *Finite Difference Methods for Ordinary and Partial Differential Equations: Steady-State and Time-Dependent Problems*](https://tevza.org/home/course/modelling-II_2016/books/Leveque%20-%20Finite%20Difference%20Methods.pdf) (Meeting 1)
4. [John Burkardt, *poisson_2d*](https://people.sc.fsu.edu/~jburkardt/py_src/poisson_2d/poisson_2d.html) (Meeting 1)
5. [Eigen documentation: Quick reference guide](https://libeigen.gitlab.io/eigen/docs-5.0/group__QuickRefPage.html) (Meeting 1 onward)
6. [Jonathan Richard Shewchuk, *An Introduction to the Conjugate Gradient Method Without the Agonizing Pain*](https://www.cs.cmu.edu/~quake-papers/painless-conjugate-gradient.pdf) (Meeting 2)
7. [William L. Briggs, Van Emden Henson and Steve F. McCormick, *A Multigrid Tutorial*, 2nd edition](https://www.researchgate.net/publication/220690328_A_Multigrid_Tutorial_2nd_Edition) (Meetings 3 and 4)
8. [Yousef Saad, *Iterative Methods for Sparse Linear Systems*, 2nd edition](https://www-users.cse.umn.edu/~saad/IterMethBook_2ndEd.pdf) (Meeting 5)

### Additional references

- [Lloyd N. Trefethen and David Bau III, *Numerical Linear Algebra*](https://www.stat.uchicago.edu/~lekheng/courses/309/books/Trefethen-Bau.pdf) (rigorous CG convergence through polynomials; Lectures 38 and 40)
- [James W. Demmel, *Applied Numerical Linear Algebra*](https://www.stat.uchicago.edu/~lekheng/courses/309/books/Demmel.pdf) (chapter 6 solves the Poisson model problem with Jacobi, Gauss–Seidel, CG, fast Fourier transforms and multigrid side by side; an alternative to [Randall J. LeVeque, *Finite Difference Methods for Ordinary and Partial Differential Equations: Steady-State and Time-Dependent Problems*](https://tevza.org/home/course/modelling-II_2016/books/Leveque%20-%20Finite%20Difference%20Methods.pdf))
- [Ulrich Trottenberg, Cornelis W. Oosterlee and Anton Schüller, *Multigrid*](http://ftp.demec.ufpr.br/multigrid/Bibliografias/Trottenberg_et_al_Multigrid.pdf) (multigrid theory in depth, including the conditions for symmetric V-cycles; more than this project needs)
- [Yousef Saad, *Iterative Methods for Sparse Linear Systems*, 2nd edition](https://www-users.cse.umn.edu/~saad/IterMethBook_2ndEd.pdf), the rest of the book (general reference on iterative methods and preconditioners)
