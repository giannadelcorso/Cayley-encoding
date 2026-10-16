function out = cost_structured(diag_a, off_a, sigma, gamma, opts)
%COST_STRUCTURED  Cost of one query to the Cayley access model, realized
%   through the generators of the shifted resolvent.
%
%   OUT = COST_STRUCTURED(DIAG_A, OFF_A, SIGMA, GAMMA) takes the diagonal and
%   off-diagonal of a Hermitian tridiagonal matrix A of order N = 2^n and
%   returns the cost of applying Cay_{SIGMA,GAMMA}(A) when the shifted solve
%   is performed by the generator-based block encoding rather than by
%   polynomial inversion.
%
%   The route is the following. The shifted matrix M = A - SIGMA*I + i*GAMMA*I
%   is complex symmetric tridiagonal, so by the nullity theorem its inverse
%   R = M^{-1} is one-pair semiseparable, R(i,j) = u(i)*v(j) for i <= j, with
%   generators recovered from the last column and the first row. The
%   generator-based circuit encodes R with subnormalization
%
%       alpha_R = 2*sqrt(N)*norm(u)*norm(v),
%
%   using 2n+2 ancillas and depth O(log^3 N) beyond the two state
%   preparations. Composing with the affine step Cay = I - 2i*GAMMA*R gives an
%   encoding of the Cayley transform with subnormalization
%
%       beta = 1 + 2*GAMMA*alpha_R = 1 + 4*GAMMA*sqrt(N)*norm(u)*norm(v),
%
%   and since Cay is unitary, beta rounds of amplitude amplification recover
%   it. One query therefore costs O(beta*log^3 N), with no dependence on the
%   condition number of M: the factor alpha/gamma of the generic construction
%   is absent, and with it the cancellation that makes the generic route tie
%   with polynomial filtering.
%
%   Fields of OUT:
%     beta       subnormalization of the affine step, the number of rounds of
%                amplification, and the quantity that decides the comparison
%     alpha_R    subnormalization of the encoding of R
%     uv         norm(u)*norm(v), invariant under u -> s*u, v -> v/s, so no
%                rebalancing of the generators can reduce it
%     ratio      uv/norm(R), which must stay bounded for beta to be small
%     normR      spectral norm of R
%     check      relative error of the semiseparable reconstruction, a test
%                that the generators were extracted correctly
%     u, v       the generators themselves, returned so that the caller can
%                compare them with the solutions of the homogeneous problem;
%                they are defined only up to u -> s*u, v -> v/s
%     smooth     degree of the Chebyshev polynomial in the normalized index
%                that reproduces u to OPTS.SP_TOL, an indicator of whether the
%                state preparation has polylogarithmic depth; Inf when no
%                degree below OPTS.SP_MAXDEG suffices
%
%   OPTS has fields SP_TOL (default 1e-12) and SP_MAXDEG (default 64).
%
%   The routine forms R explicitly and therefore costs O(N^3); it is a
%   diagnostic on moderate sizes, not part of the encoding. For large N the
%   generators follow from the forward and backward three-term recurrences
%   without forming R.

if nargin < 5 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'sp_tol'),    opts.sp_tol    = 1e-12; end
if ~isfield(opts, 'sp_maxdeg'), opts.sp_maxdeg = 64;    end

diag_a = diag_a(:);
off_a  = off_a(:);
N = numel(diag_a);

M = diag(diag_a - sigma + 1i*gamma) + diag(off_a, 1) + diag(off_a, -1);
R = inv(M);                                          %#ok<MINV>

% Recover the generators. A one-pair matrix satisfies R(i,j) = u(i)*v(j) for
% i <= j, so the first row gives v up to a constant and the last column gives
% u up to the reciprocal constant: R(1,j) = u(1)*v(j) and R(i,N) = u(i)*v(N),
% with u(1)*v(N) = R(1,N). Dividing both by sqrt(R(1,N)) fixes the splitting
% symmetrically. The scaling is arbitrary, but the product norm(u)*norm(v) is
% not, being invariant under u -> s*u, v -> v/s.
sq = sqrt(R(1,N));
u  = R(:,N) / sq;
v  = R(1,:).' / sq;

% Rebuild R from the generators and compare, as a check that the extraction
% was correct and that R is indeed one-pair.
W   = triu(u*v.');
W   = W + W.' - diag(diag(W));
out.check = max(max(abs(W - R))) / max(max(abs(R)));

out.u       = u;
out.v       = v;
out.uv      = norm(u) * norm(v);
out.normR   = norm(R);
out.ratio   = out.uv / out.normR;
out.alpha_R = 2 * sqrt(N) * out.uv;
out.beta    = 1 + 2 * gamma * out.alpha_R;

% smoothness of the generators, which decides the depth of the loading
un = u / norm(u);
t  = linspace(-1, 1, N).';
th = acos(t);
out.smooth = Inf;
for deg = 4:4:opts.sp_maxdeg
    V = cos(th * (0:deg));
    if norm(V*(V\un) - un) / norm(un) <= opts.sp_tol
        out.smooth = deg;
        break
    end
end
end
