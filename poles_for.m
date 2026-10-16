function [poles, exc] = poles_for(kind, sigma, delta, hi, m, span)
%POLES_FOR  Pole configurations for the multipole encoding.
%
%   POLES = POLES_FOR(KIND, SIGMA, DELTA, HI, M) returns an M by 2 matrix of
%   centres and widths.
%
%   KIND = 'single'     one pair at width DELTA, the configuration of the rest
%                       of the paper, returned whatever M.
%   KIND = 'geometric'  widths geometrically spaced between DELTA and HI, all
%                       centred at SIGMA. The phase derivative of the
%                       resulting Blaschke product is the sum of M Lorentzians
%                       of widths in geometric progression, which is
%                       proportional to 1/|lam-SIGMA| over the range they
%                       cover: the accuracy density is then uniform in
%                       log|lam-SIGMA|, which is the distribution that
%                       Zolotarev's construction produces for a singularity at
%                       SIGMA.
%   KIND = 'zolotarev'  the poles of the Zolotarev approximant of the sign
%                       function on DELTA <= |lam| <= HI, which are purely
%                       imaginary and clustered towards the origin. SIGMA is
%                       ignored and taken to be zero, the construction being
%                       tied to an odd function with its jump there.
%
%   The Zolotarev poles are optimal for the class with a free numerator, not
%   for the multipole class, whose numerator is tied to the denominator. They
%   are used here as a pole configuration known to be good, so that the
%   experiment separates the quality of the placement from the restriction on
%   the numerator. Whether they remain a good choice once the numerator is
%   tied is one of the questions the experiment answers.

if nargin < 5 || isempty(m), m = 1; end

switch lower(kind)
  case 'single'
    poles = [sigma, delta];

  case 'geometric'
    if m == 1
        g = delta;
    else
        g = delta * (hi/delta) .^ ((0:m-1)/(m-1));
    end
    poles = [sigma*ones(m,1), g(:)];

  case 'zolotarev'
    % Zolotarev's third problem. With k' = DELTA/HI and K' the complete
    % elliptic integral of the first kind for the complementary modulus, the
    % type (2m-1,2m) best approximation of the sign function on
    % DELTA <= |x| <= HI has denominator prod_j (x^2 + c_{2j-1}) with
    %
    %     c_j = DELTA^2 * sn^2(u_j;kk) / cn^2(u_j;kk),   u_j = j*K/(2m),
    %
    % kk being the modulus of the complementary problem. The odd-indexed
    % constants give the poles, at x = +- i*sqrt(c_{2j-1}).
    kk = sqrt(max(0, 1 - (delta/hi)^2));
    K  = ellipke(kk^2);
    c  = zeros(1, 2*m-1);
    for j = 1:2*m-1
        [sn, cn] = ellipj(j*K/(2*m), kk^2);
        c(j) = delta^2 * sn^2 / max(cn^2, realmin);
    end
    g = sqrt(c(1:2:end));                       % the odd-indexed constants
    g = sort(g(:));
    if numel(g) > m, g = g(1:m); end
    while numel(g) < m, g = [g; hi]; end                                %#ok
    poles = [zeros(numel(g),1), g];

  otherwise
    error('poles_for:kind', 'unknown pole configuration %s', kind);
end

exc = NaN;
if nargin >= 6 && ~isempty(span)
    exc = excursion(poles, span);
    for it = 1:60                                                       %#ok<NASGU>
        if exc <= 0.98*2*pi, break; end
        poles(:,2) = poles(:,2) * 1.15;
        exc = excursion(poles, span);
    end
end
end

function e = excursion(poles, span)
%EXCURSION  Total increase of the phase of the Blaschke product over SPAN.
e = 0;
for j = 1:size(poles,1)
    e = e + 2*( atan((span(2)-poles(j,1))/poles(j,2)) ...
              - atan((span(1)-poles(j,1))/poles(j,2)) );
end
end
