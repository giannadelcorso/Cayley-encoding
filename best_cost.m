function [cost, sup, d] = best_cost(C, model, ds, eps_tol)
%BEST_COST  Smallest effective cost 2*d*eta among the degrees reaching EPS_TOL.
%
%   [COST, SUP, D] = BEST_COST(C, MODEL, DS, EPS_TOL) reads the curve C
%   produced by ERROR_CURVE and returns the smallest value of 2*D*MAX(ETA,1)
%   over the degrees whose error is at most EPS_TOL, together with the
%   rescaling and the degree attaining it. COST is Inf when no degree reaches
%   the tolerance within DS.
%
%   Nothing is recomputed: ERROR_CURVE already stores, at each degree, the
%   error and the rescaling of the approximant selected there, so the table and
%   the curves report the same quantities by construction.
%
%   The degrees filled in by the early stop of ERROR_CURVE are skipped. They
%   repeat a value already attained at a smaller degree, so they can only give
%   a larger cost.

e = C.(model);
s = C.sup.(model);
f = C.flat.(model);
mixed = isfield(C, 'parity') && strcmpi(C.parity, 'full');   % parity recorded by ERROR_CURVE
fac = 1;
if strcmpi(model, 'polynomial') && mixed
    fac = 2;                              % ancilla and factor two of mixed parity
end

cost = inf;  sup = NaN;  d = NaN;
for i = 1:numel(ds)
    if f(i) || e(i) > eps_tol, continue; end
    c = fac*2*ds(i)*max(s(i), 1);
    if c < cost
        cost = c;  sup = s(i);  d = ds(i);
    end
end
end
