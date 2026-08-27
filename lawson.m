function [up, lo, c] = lawson(B, f, itmax, tol)
%LAWSON  Linear Chebyshev approximation in the complex plane.
%
%   [UP, LO, C] = LAWSON(B, F) computes an approximate solution of
%
%        min_c  max_j | (B*c)_j - F_j |,
%
%   by Lawson's iteration: a sequence of weighted least squares problems with
%   weights updated by w <- w.*|r|, normalized to unit sum.
%
%   UP is the uniform error of the computed approximant, an upper bound for
%   the optimal value.  LO is a certified lower bound: for weights w with unit
%   sum and c_w the weighted least squares solution with residual r,
%
%        sqrt( sum_j w_j |r_j|^2 )  <=  min_c max_j |(B*c)_j - F_j|.
%
%   The two bounds certify how far the computed approximant is from the best
%   one, which matters because the experiments compare best approximations in
%   three different classes.
%
%   Three safeguards keep the weighted least squares problem solvable.
%
%   1. The weights are bounded from below by WMIN.  The update w <- w.*|r|
%      concentrates the weight on the nodes carrying the largest residual, and
%      once fewer than p = size(B,2) nodes have appreciable weight the matrix
%      W^{1/2} B is rank deficient.  This happens immediately when the target
%      belongs to the class, since the residual is then roundoff and has no
%      structure to equalize.
%
%   2. The weighted least squares step is solved by the backslash operator,
%      which uses QR with column pivoting and discards dependent columns,
%      rather than by a triangular solve with a nearly singular factor.
%
%   3. The iteration stops once the residual reaches the level of the
%      arithmetic, where the minimax problem is already solved and further
%      steps only amplify roundoff.
%
%   Reference: C.L. Lawson (1961); S. Ellacott and J. Williams,
%   Math. Comp. 30 (1976).

if nargin < 3 || isempty(itmax), itmax = 250;  end
if nargin < 4 || isempty(tol),   tol   = 1e-4; end

f = f(:);
m = size(B,1);
w = ones(m,1)/m;

floor_level = 8 * eps * max(norm(f, inf), 1);
wmin = 1e-10 / m;

up = inf;  lo = 0;  c = [];

ws = warning('off', 'MATLAB:rankDeficientMatrix');
cleaner = onCleanup(@() warning(ws));

for it = 1:itmax
    % Weighted least squares step. Scaling the rows by sqrt(w) turns the
    % weighted problem into an ordinary one; the columns are then normalised
    % so that the matrix passed to the solver has columns of unit length,
    % which is essential because the three bases are Vandermonde-like and
    % their columns differ in norm by many orders of magnitude at high
    % degree. The backslash operator solves by QR with column pivoting and
    % discards dependent columns, and the scaling of the columns is undone in
    % the coefficients.
    s  = sqrt(w);
    Bw = B .* s;
    nrm = sqrt(sum(abs(Bw).^2, 1));
    nrm(nrm == 0) = 1;
    ck = ((Bw ./ nrm) \ (s .* f)) ./ nrm(:);

    r  = B*ck - f;
    ar = abs(r);
    upk = max(ar);
    lok = sqrt(sum(w .* ar.^2));

    % UP is the best upper bound seen so far, LO the best lower bound. The
    % iterate is not monotone, so both are kept as running extrema.
    if upk < up,  up = upk;  c = ck;  end
    lo = max(lo, lok);

    if up <= floor_level,             break;  end
    if up > 0 && (up - lo)/up < tol,  break;  end

    w = max(w .* ar, wmin);
    tot = sum(w);
    if tot <= 0,  break;  end
    w = w / tot;
end
end
