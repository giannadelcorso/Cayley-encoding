function [dg, og, ev] = sl_matrix(N, pfun)
%SL_MATRIX  Three-point discretization of a Sturm-Liouville operator.
%
%   [DG, OG, EV] = SL_MATRIX(N, PFUN) returns the diagonal and the
%   off-diagonal of the matrix of order N discretizing
%
%       -( p(x) u'(x) )'  on (0,1),  u(0) = u(1) = 0,
%
%   on the uniform grid x_i = i*h, h = 1/(N+1), by the standard three-point
%   formula
%
%       A(i,i) = p_{i-1/2} + p_{i+1/2},   A(i,i+1) = A(i+1,i) = -p_{i+1/2},
%
%   with p_{i+1/2} = PFUN((i+1/2)*h). The factor h^{-2} is omitted, the matrix
%   being normalized by its largest eigenvalue before use. EV returns the
%   eigenvalues, so that the normalization and the condition number are
%   available to the caller without a second decomposition.
%
%   With PFUN identically one the matrix is the Dirichlet Laplacian,
%   tridiag(-1,2,-1), which is a Toeplitz matrix and is therefore diagonalized
%   in closed form by the discrete sine transform. That is a convenience of
%   that particular coefficient and not of the family: as soon as p varies the
%   eigenvectors are no longer known, no fast transform diagonalizes A, and
%   the comparison between access models is the one intended.
%
%   The generators of the shifted resolvent stay smooth for every smooth p,
%   and the reason is visible here. For gamma small compared with the smallest
%   eigenvalue, the two generators of M^{-1} are the solutions of the
%   homogeneous problem satisfying the boundary condition at one end, that is
%   the discretizations of
%
%       u(x) = int_0^x dt/p(t),      v(x) = int_x^1 dt/p(t),
%
%   both of which are as smooth as 1/p. The state preparation is then
%   polylogarithmic for a reason, and not by assumption. RUN_EXPERIMENTS2
%   checks the two against the computed generators.

x  = ((0:N)' + 0.5) / (N+1);          % the midpoints x_{i+1/2}
pm = pfun(x);
if any(pm <= 0)
    error('sl_matrix:coefficient', 'p must be positive on (0,1)');
end

dg = pm(1:N) + pm(2:N+1);
og = -pm(2:N);

if nargout > 2
    ev = eig(diag(dg) + diag(og,1) + diag(og,-1));
end
end
