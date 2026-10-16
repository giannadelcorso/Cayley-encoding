function [err, sup, c] = model_error_at(model, t, d, par, parity)
%MODEL_ERROR_AT  Maximum error at a given degree and a given value of the free
%   parameter, without optimizing it, and the supremum of the optimal
%   approximant over the domain on which the implementability constraint acts.
%
%   [ERR, SUP, C] = MODEL_ERROR_AT(MODEL, T, D, PAR, PARITY) returns
%     ERR     the maximum error on the nodes of T,
%     SUP     the supremum of the approximant over the unit circle for the two
%             unitary models and over [-ALPHA,ALPHA] for the polynomial one,
%     C       the coefficient vector.
%
%   SUP is the factor by which the approximant must be rescaled to satisfy the
%   implementability constraint, and is charged to the amplitude
%   amplification, whose cost multiplies the number of queries.
%
%   PARITY applies to the polynomial model only and defaults to 'even'; see
%   MODEL_BASIS.
%
%   For the Cayley model the discretization is enriched, at each value of PAR,
%   with nodes equispaced in the phase variable of that model, since a grid
%   equispaced in LAM under-resolves the encoding near SIGMA.
%
%   The approximant is chosen by BEST_SCALED, which minimizes the cost rather
%   than the error alone. Solving the minimax problem on the spectral set
%   alone determines ERR but leaves SUP to whatever comes out, and where the
%   image of the spectral set does not cover the domain of the constraint that
%   value is not determined by the problem. The two fields
%
%     T.EPS        target accuracy; when present, the approximant of smallest
%                  SUP among those meeting it is returned, which is the right
%                  choice for a table quoting the count at a prescribed
%                  accuracy. Without it the product ERR*MAX(SUP,1) is
%                  minimized, matching the criterion BEST_ERROR applies to the
%                  free parameter.
%     T.CONSTRAIN  set to FALSE to restore the previous behaviour, that is the
%                  unconstrained solve with SUP read off afterwards.
%
%   are read from the target, so no signature changes anywhere else.

if nargin < 5 || isempty(parity), parity = 'even'; end

% The number of nodes grows with the degree, so that the weighted least
% squares matrix stays well determined; see MAKE_TARGET.
lam = t.grid(2*d+1);

if strcmpi(model, 'cayley')
    % The Cayley model needs extra nodes. Its basis functions are powers of
    % z(lam), and z varies fast near SIGMA and slowly far from it, so a grid
    % that is uniform in LAM leaves the region around SIGMA under-resolved.
    % We therefore add the pullback of a grid that is uniform in the phase:
    % take PHI equispaced between the phases of the two ends of the spectral
    % set, and map it back by lam(phi) = SIGMA - PAR*cot(PHI/2), the inverse
    % of the angle map phi(lam) = -2*acot((lam-SIGMA)/PAR). The two endpoints
    % of PHI are dropped because the cotangent is singular there, and the
    % nodes falling in a gap of the spectral set are discarded.
    a = min(t.intervals(:));  b = max(t.intervals(:));
    phi_a = -2*acot((a - t.sigma)/par);
    phi_b = -2*acot((b - t.sigma)/par);
    phi   = linspace(min(phi_a,phi_b), max(phi_a,phi_b), numel(lam))';
    phi   = phi(2:end-1);
    extra = t.sigma - par*cot(phi/2);
    keep  = false(size(extra));
    for r = 1:size(t.intervals,1)
        keep = keep | (extra >= t.intervals(r,1) & extra <= t.intervals(r,2));
    end
    lam = unique([lam; extra(keep)]);
end

f = t.fh(lam);
B = model_basis(model, lam, d, par, t.alpha, t.sigma, parity);

% Basis on the domain where the implementability constraint acts, used inside
% BEST_SCALED. The grid is proportional to the degree, since a trigonometric
% polynomial of degree D is controlled in the maximum norm by O(D) of its
% values, and is coarser than the one used below to report SUP: it enters
% every weighted least squares solve of the sweep, whereas the fine grid is
% evaluated once.
if isfield(t, 'constrain') && ~t.constrain
    [err, ~, c] = lawson(B, f);
else
    ngc = max(512, 8*(2*d+1));
    if strcmpi(model, 'polynomial')
        thc = pi*(0:ngc-1)'/(ngc-1);
        Bc  = complex(cos(thc * parity_orders(d, parity)));
    else
        zc  = exp(2i*pi*(0:ngc-1)'/ngc);
        Bc  = zc .^ (-d:d);
    end
    o = struct();
    if isfield(t, 'eps'), o.eps = t.eps; end
    [err, ~, c] = best_scaled(B, f, Bc, o);
end

% SUP is computed on the domain where the implementability constraint acts,
% which is larger than the spectral set: the whole unit circle for the two
% unitary models, whose arc z(S) covers only part of it, and the whole of
% [-ALPHA,ALPHA] for the polynomial one. This is why SUP can exceed one even
% though the approximant is close to a function of modulus at most one on S.
if nargout > 1
    if strcmpi(model, 'polynomial')
        th  = pi*(0:4095)'/4095;
        sup = max(abs(cos(th*parity_orders(d, parity))*c));
    else
        z   = exp(2i*pi*(0:4095)'/4096);
        sup = max(abs((z .^ (-d:d))*c));
    end
end
end

function kp = parity_orders(d, parity)
%PARITY_ORDERS  Orders of the Chebyshev polynomials selected by PARITY.
switch lower(parity)
  case 'full', kp = 0:2*d;
  case 'even', kp = 0:2:2*d;
  case 'odd',  kp = 1:2:2*d;
  otherwise
    error('model_error_at:parity', 'unknown parity %s', parity);
end
end
