function [err, par, sup] = best_error(model, t, d, parity)
%BEST_ERROR  Maximum error at degree D, with the free parameter of the access
%   model chosen so as to minimize the effective cost.
%
%   [ERR, PAR, SUP] = BEST_ERROR(MODEL, T, D, PARITY) minimizes over the search
%   grid of T the product of the error and the rescaling SUP that makes the
%   approximant implementable, since SUP rounds of amplitude amplification
%   multiply the number of queries. Minimizing the error alone would select a
%   width that leaves most of the unit circle uncovered by the image of the
%   spectral set, where the approximant is unconstrained and may exceed the
%   bound by orders of magnitude.
%
%   The parameter is GAMMA for the Cayley model and TAU for the matrix
%   exponential; the polynomial model has none, and PARITY selects its
%   formulation, defaulting to 'even'. A local refinement around the best grid
%   value follows the search.
%
%   The two sweeps are independent across the values of the parameter and are
%   run in parallel. With no pool open MATLAB executes them serially, so the
%   routine behaves as before on a machine without the toolbox.

if nargin < 4 || isempty(parity), parity = 'even'; end

switch lower(model)
  case 'polynomial'
    [err, sup] = model_error_at(model, t, d, [], parity);
    par = [];
    return
  case 'cayley'
    grd = t.gammas;
  case 'exponential'
    grd = t.taus;
  otherwise
    error('best_error:model', 'unknown model %s', model);
end

% Sweep the search grid, recording error and rescaling at each value, and
% select the value minimising their product. MAX(SV,1) is used because a
% rescaling below one means the constraint is already satisfied and buys
% nothing: the cost cannot go below one query per application.
ng = numel(grd);
ev = inf(1, ng);  sv = ones(1, ng);
parfor j = 1:ng
    [ev(j), sv(j)] = model_error_at(model, t, d, grd(j), parity);
end
[c1, j1] = min(ev .* max(sv,1));

% Local refinement between the two neighbours of the best grid value. The
% grid is geometric, so this explores one factor in each direction.
lo  = grd(max(j1-1,1));
hi  = grd(min(j1+1,ng));
sub = linspace(lo, hi, 7);
ns  = numel(sub);
es  = inf(1, ns);  ss = ones(1, ns);
parfor j2 = 1:ns
    [es(j2), ss(j2)] = model_error_at(model, t, d, sub(j2), parity);
end
[c2, j3] = min(es .* max(ss,1));

if c2 < c1
    par = sub(j3);
else
    par = grd(j1);
end

[err, sup] = model_error_at(model, t, d, par, parity);
end
