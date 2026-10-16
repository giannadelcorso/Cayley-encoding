# Numerical experiments for *The Cayley transform as an access model for rational matrix functions*

MATLAB code reproducing the numerical experiments of

> G. M. Del Corso, *The Cayley transform as an access model for rational matrix
> functions*, Department of Computer Science, University of Pisa.

The code requires only the core language. The sweeps over the free parameters
use `parfor`; without the Parallel Computing Toolbox MATLAB runs them serially
and the results are unchanged.

## How to run

Put all files in one directory and run the two scripts, which are independent.

```matlab
run_experiments     % error curves and effective cost of the three access models
run_experiments2    % structured realization on the Sturm-Liouville family
```

| script               | output                                   | in the paper |
|----------------------|------------------------------------------|--------------|
| `run_experiments.m`  | `results_new.txt`, `curves.mat`          | table of the effective cost in the query model, figure of the error curves |
| `run_experiments2.m` | `results_structured.txt`, `structured.mat` | table of the Sturm-Liouville family |

The text files collect the LaTeX rows of the tables and the pgfplots
coordinates of the figure. `multipole_test.m` is a function, called separately,
which supports the statement of the paper on the multipole encoding; see its
help text.

## What is computed

The experiments are approximation-theoretic. Given a function `f` and a
spectral set `S`, the code computes the best approximation of `f` on `S` in the
maximum norm within the class reachable by each access model, and converts the
degree into a cost. No quantum circuit is simulated and no angle sequence is
synthesised.

| access model       | basis                              | reachable functions                  |
|--------------------|------------------------------------|--------------------------------------|
| Cayley             | `z(lambda)^k`, `k = -d..d`         | rational, poles at `sigma ± i gamma`, each of order at most `d` |
| matrix exponential | `exp(i k t lambda)`, `k = -d..d`   | trigonometric polynomials            |
| block encoding     | `T_k(lambda/alpha)`                | polynomials                          |

An approximant of degree `d` is applied with `2d` queries to its access model,
by GQSP for the two unitary models and by QSVT for the polynomial one.

The structured experiment measures, for the three-point discretization of
`-(p(x)u')'` on `(0,1)` with Dirichlet conditions, the balance of the
generators of the shifted resolvent, the subnormalization of the encoding built
from them, and the degree of the polynomial reproducing a generator, which
governs the depth of its state preparation.

## Files

| file                  | role |
|-----------------------|------|
| `run_experiments.m`   | first experiment: error curves and effective cost |
| `run_experiments2.m`  | second experiment: structured realization |
| `make_target.m`       | the test functions, their spectral sets and the search grids for the free parameters |
| `model_basis.m`       | basis matrix of each reachable class |
| `lawson.m`            | linear Chebyshev approximation in the complex plane, by Lawson's iteration |
| `best_scaled.m`       | selection of the approximant along a family of constrained problems, minimizing the cost |
| `model_error_at.m`    | error at a given degree and parameter, and the rescaling needed for implementability |
| `best_error.m`        | the same, with the free parameter optimized |
| `error_curve.m`       | error as a function of the degree |
| `best_cost.m`         | smallest effective cost among the degrees reaching the tolerance |
| `write_latex.m`       | the table rows of the first experiment, in LaTeX |
| `write_figure.m`      | the error curves, as pgfplots coordinates |
| `sl_matrix.m`         | three-point discretization of a Sturm-Liouville operator |
| `cost_structured.m`   | generators of the shifted resolvent and the resulting subnormalization |
| `write_latex_struct.m`| the table rows of the second experiment, in LaTeX |
| `multipole_test.m`    | comparison of one and several pole pairs |
| `model_basis_multi.m` | basis of the class reachable by a product of Cayley factors |
| `model_basis_free.m`  | prescribed-pole rational functions with a free numerator, a reference class |
| `poles_for.m`         | pole configurations: single, geometrically clustered, Zolotarev |

## Points worth knowing

**The reported cost is `2d*eta`, not `2d`.** The access models constrain the
approximant, `|P| <= 1` on the unit circle for GQSP and `|p| <= 1` on
`[-alpha,alpha]` for QSVT, on domains larger than the spectral set. Where the
bound is exceeded the approximant is divided by its supremum `eta`, which is
recovered by `eta` rounds of amplitude amplification.

**The polynomial basis has a parity option.** QSVT realizes real polynomials of
definite parity. Each test function in `make_target.m` carries the parity used
for it; for the functions with no symmetry the even and the odd part are
combined, at the cost of one further ancilla and a factor two in the
subnormalization.

**The error curve stops at the level of the arithmetic.** Once a class reaches
`1e-14` it contains the function and no larger degree can improve on it, so the
remaining degrees are filled in without being computed. Those entries are
flagged in `C.flat`.

## Numerical safeguards

The three bases are Vandermonde-like and severely ill conditioned at high
degree, so the weighted least squares step of `lawson.m` is solved by QR with
column pivoting on a column-equilibrated matrix, never through the normal
equations. The Lawson weights are bounded from below, and the iteration stops
once the residual reaches the level of the arithmetic. The discretization
carries at least eight nodes per basis function, with a floor of 800 per
interval; see the note in `make_target.m`.

Parts of this code were written with the assistance of Claude (Anthropic) and
checked by the author.

## License

Released under the MIT License; see `LICENSE`.
