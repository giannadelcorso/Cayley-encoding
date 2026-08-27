# Numerical experiments for *The Cayley transform as an access model for rational matrix functions*

MATLAB code reproducing the numerical experiments of

> G. M. Del Corso, *The Cayley transform as an access model for rational matrix
> functions*, Department of Computer Science, University of Pisa.

The code requires only the core language: no toolbox is used.

Put all files in one directory and run

```matlab
run_experiments
```

The run writes a progress log and the LaTeX rows of the tables to
`results.txt`, and saves the computed curves in `curves.mat`.

## What is computed

The experiments are approximation-theoretic. Given a function `f` and a
spectral set `S`, the code computes the best approximation of `f` on `S` in the
maximum norm within the class reachable by each access model, and converts the
degree into a cost. No quantum circuit is simulated and no angle sequence is
synthesised.

The three classes have the same dimension `p = 2d+1` and each is applied with
`2d` queries to its access model, so a comparison at equal `d` is a comparison
at equal cost in the query model.

| access model       | basis                              | reachable functions                  |
|--------------------|------------------------------------|--------------------------------------|
| Cayley             | `z(lambda)^k`, `k = -d..d`         | rational, poles at `sigma ± i gamma` |
| matrix exponential | `exp(i k tau lambda)`, `k = -d..d` | trigonometric polynomials            |
| block encoding     | `T_k(lambda/alpha)`, `k = 0..2d`   | polynomials                          |

Two experiments are run. The first computes the error curves of the three
classes on a set of test functions and the resulting cost at a prescribed
accuracy. The second measures, on the Dirichlet Laplacian, the balance of the
generators of the shifted resolvent and the subnormalisation of the structured
realisation.

## Files

| file                | role |
|---------------------|------|
| `run_experiments.m` | the script to run: performs both experiments and writes the tables |
| `make_target.m`     | the test functions, their spectral sets and the search grids for the free parameters |
| `model_basis.m`     | basis matrix of each reachable class |
| `lawson.m`          | linear Chebyshev approximation in the complex plane, by Lawson's iteration |
| `model_error_at.m`  | error at a given degree and parameter, and the rescaling needed for implementability |
| `best_error.m`      | the same, with the free parameter optimised |
| `error_curve.m`     | error as a function of the degree, the primary datum |
| `cost_structured.m` | generators of the shifted resolvent and the resulting subnormalisation |
| `write_latex.m`     | the table rows, in LaTeX |
| `write_figure.m`    | the error curves, as pgfplots coordinates |

## Three points worth knowing

**The reported cost is `2d*eta`, not `2d`.** The access models constrain the
approximant, `|P| <= 1` on the unit circle for GQSP and `|p| <= 1` on
`[-alpha,alpha]` for QSVT, on domains larger than the spectral set. Where the
bound is exceeded the approximant is divided by its supremum `eta`, which is
recovered by `eta` rounds of amplitude amplification. The minimum of `2d*eta`
need not be attained at the smallest degree reaching the tolerance: on
`1/lambda` the Cayley class reaches `1e-8` at `2d = 4` with `eta = 519`, and at
`2d = 32` with `eta = 2.5`.

**The polynomial basis has a parity option.** QSVT realises real polynomials of
definite parity, and the parity must match the symmetry of the function, the
best even approximation of an odd function being identically zero. Some of the
test functions have no symmetry, so `'full'` is used throughout, which
corresponds to combining the even and the odd part at the cost of one further
ancilla and a factor two in the subnormalisation.

**The error curve stops at the level of the arithmetic.** Once a class reaches
`1e-14` it contains the function and no larger degree can improve on it, so the
remaining degrees are filled in without being computed. Those entries are
flagged in `C.flat`. This is the curve and not an extrapolation: the classes
are nested, so the best error is nonincreasing.

## Numerical safeguards

The three bases are Vandermonde-like and severely ill conditioned at high
degree, so the weighted least squares step of `lawson.m` is solved by QR with
column pivoting on a column-equilibrated matrix, never through the normal
equations. Two further safeguards matter and are documented in that file: the
Lawson weights are bounded from below, since the update concentrates them and
makes the matrix rank deficient as soon as the function belongs to the class,
and the iteration stops once the residual reaches the level of the arithmetic.

The discretisation carries at least eight nodes per basis function, with a
floor of 800 per interval, and grows automatically with the degree; see the
note in `make_target.m`.

## Adding a function

Add a case to `make_target.m` supplying a function handle, the intervals whose
union is the spectral set, the centre `sigma` and the length `delta` over which
the function varies, then add its name to the list at the top of
`run_experiments.m`. The search grids for `gamma` and `tau` are derived from
`delta` and can be adjusted there.

## License

Released under the MIT License; see `LICENSE`.
