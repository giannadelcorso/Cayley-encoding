function t = make_target(name, varargin)
%MAKE_TARGET  The test functions used in the numerical experiments.
%
%   T = MAKE_TARGET(NAME, ...) returns a structure describing a function, the
%   spectral set on which it is approximated, and the search ranges of the
%   free parameters of the two unitary access models. Every function is
%   normalised so that sup|f| = 1 on the spectral set, and every spectral set
%   is contained in [-1,1], so that ALPHA = 1.
%
%   Functions with a localised difficulty:
%     'resolvent'  f = GAMMA0/(lam - SIGMA0 + i*GAMMA0), rational of type
%                  (0,1) with a pole off the real axis, hence a member of the
%                  class reachable by the Cayley encoding centred on it.
%     'inverse'    f = (1/KAPPA)/lam on [-1,-1/KAPPA] and [1/KAPPA,1]; the
%                  pole is on the real axis and belongs to no reachable class.
%     'sign'       f = sign(lam) on [-1,-GAP] and [GAP,1]; a jump.
%     'sqrt'       f = sqrt(lam)/sqrt(HI) on [LO,HI]; a branch point outside
%                  the spectral set.
%     'sqrtabs'    f = sqrt(|lam|) on [-1,-GAP] and [GAP,1].
%     'window'     the spectral projector onto [TAU-W,TAU+W]; as for the sign
%                  function a transition region of half-width G is removed on
%                  each side, leaving three intervals.
%
%   Functions without a localised difficulty, used as controls:
%     'expdecay'   f = exp(-BETA*(lam+1)) on [-1,1], entire and varying over
%                  the whole spectral set.
%     'expimag'    f = exp(-i*TT*lam) on [-1,1], of modulus one everywhere and
%                  the natural function of the matrix-exponential model.
%
%   Fields of T:
%     name       identifier
%     fh         function handle giving the normalised function
%     intervals  rows [a b] whose union is the spectral set
%     grid       function handle: T.GRID(P) returns a discretisation with at
%                least eight nodes per basis function, so that the weighted
%                least squares problem stays well determined as the degree
%                grows; see the note below
%     lam        a default discretisation, T.GRID(257)
%     alpha      norm bound, equal to one
%     sigma      centre used by the Cayley encoding
%     delta      the length of the interval over which f varies
%     gammas     search grid for the width of the Cayley encoding
%     taus       search grid for the step of the matrix exponential
%
%   On the number of nodes. The minimax problem is solved on a finite grid, so
%   the grid must be fine enough that the error it measures is the error on
%   the whole spectral set. With P = 2*D+1 basis functions, fewer than about
%   five nodes per basis function leaves the least squares matrix nearly
%   square: the approximant then interpolates rather than approximates, the
%   measured error is optimistic, and any concentration of the Lawson weights
%   makes the matrix rank deficient. T.GRID uses eight nodes per basis
%   function, with a floor of 800, so the grid is cheap at low degrees and
%   grows only where it must.

switch lower(name)
  case 'resolvent'
    s0 = 0.3;  g0 = 0.05;
    if numel(varargin) >= 1 && ~isempty(varargin{1}), s0 = varargin{1}; end
    if numel(varargin) >= 2 && ~isempty(varargin{2}), g0 = varargin{2}; end
    t.fh        = @(x) g0 ./ (x - s0 + 1i*g0);
    t.intervals = [-1 1];
    t.sigma     = s0;
    t.delta     = g0;
    t.parity    = 'full';

  case 'inverse'
    kappa = 20;
    if numel(varargin) >= 1 && ~isempty(varargin{1}), kappa = varargin{1}; end
    t.fh        = @(x) (1/kappa) ./ x;
    t.intervals = [-1 -1/kappa; 1/kappa 1];
    t.sigma     = 0;
    t.delta     = 1/kappa;
    t.parity    = 'odd';


  case 'sign'
    gap = 0.05;
    if numel(varargin) >= 1 && ~isempty(varargin{1}), gap = varargin{1}; end
    t.fh        = @(x) complex(sign(x));
    t.intervals = [-1 -gap; gap 1];
    t.sigma     = 0;
    t.delta     = gap;
    t.parity    = 'odd';


  case 'sqrt'
    lo = 0.02;  hi = 1;
    if numel(varargin) >= 1 && ~isempty(varargin{1}), lo = varargin{1}; end
    if numel(varargin) >= 2 && ~isempty(varargin{2}), hi = varargin{2}; end
    t.fh        = @(x) complex(sqrt(x)/sqrt(hi));
    t.intervals = [lo hi];
    t.sigma     = lo;
    t.delta     = lo;
    t.parity    = 'full';


  case 'sqrtabs'
    gap = 0.02;
    if numel(varargin) >= 1 && ~isempty(varargin{1}), gap = varargin{1}; end
    t.fh        = @(x) complex(sqrt(abs(x)));
    t.intervals = [-1 -gap; gap 1];
    t.sigma     = 0;
    t.delta     = gap;
    t.parity = 'even';
    case 'expdecay'
    % f(lam) = exp(-beta*lam) on [-1,1], normalized to unit maximum, which is
    % attained at lam = -1. The function varies by a factor e over an interval
    % of length 1/beta, and most rapidly where it is largest, so sigma = -1.
    beta = 1;
    if numel(varargin) >= 1 && ~isempty(varargin{1}), beta = varargin{1}; end
    t.fh        = @(x) complex(exp(-beta*(x+1)));
    t.intervals = [-1 1];
    t.sigma     = -1;
    t.delta     = 1/beta;
    t.parity    = 'full';


  case 'expimag'
    % f(lam) = exp(-i*tt*lam) on [-1,1], of modulus one everywhere. The
    % difficulty is not localized: the function oscillates with period
    % 2*pi/tt over the whole spectrum, so no centre is preferred and
    % sigma = 0. This is the natural function of the matrix-exponential
    % model, which reaches it exactly when d*tau = tt.
    tt = 8;
    if numel(varargin) >= 1 && ~isempty(varargin{1}), tt = varargin{1}; end
    t.fh        = @(x) exp(-1i*tt*x);
    t.intervals = [-1 1];
    t.sigma     = 0;
    t.delta     = 1/tt;
    t.parity    = 'full';


  case 'window'
    % Spectral projector onto [tau-w, tau+w]: f is one inside and zero
    % outside. The indicator is discontinuous, so as for the sign function a
    % transition region of half-width g is removed from the spectral set on
    % each side, leaving three intervals. The centre goes at tau and the
    % length over which f varies is g.
    tau = 0.3;  w = 0.15;  g = 0.02;
    if numel(varargin) >= 1 && ~isempty(varargin{1}), tau = varargin{1}; end
    if numel(varargin) >= 2 && ~isempty(varargin{2}), w   = varargin{2}; end
    if numel(varargin) >= 3 && ~isempty(varargin{3}), g   = varargin{3}; end
    t.fh        = @(x) complex(double(abs(x-tau) <= w));
    t.intervals = [-1, tau-w-g; tau-w+g, tau+w-g; tau+w+g, 1];
    t.sigma     = tau;
    t.delta     = g;  
    t.parity    = 'full';

   case 'lowpass'
    % spectral projector onto lambda <= theta, spectral set [dlt,1]
    theta = varargin{1};  g = varargin{2};  dlt = varargin{3};
    t.fh        = @(x) complex(double(x <= theta));
    t.intervals = [dlt, theta-g; theta+g, 1];
    t.sigma     = theta;
    t.delta     = g;
    t.parity    = 'full'; 
    case 'invpos'
    % f = dlt/lambda on [dlt,1], the normalized inverse on a positive spectrum
    dlt = 1e-3;
    if numel(varargin) >= 1 && ~isempty(varargin{1}), dlt = varargin{1}; end
    t.fh        = @(x) complex(dlt ./ x);
    t.intervals = [dlt 1];
    t.sigma     = 0;
    t.delta     = dlt;
    t.parity    = 'full';

  case 'sqrtpos'
    % f = sqrt(lambda) on [dlt,1]; the branch point at the origin is outside
    % the spectral set but at distance dlt from it, so sigma = 0
    dlt = 1e-3;
    if numel(varargin) >= 1 && ~isempty(varargin{1}), dlt = varargin{1}; end
    t.fh        = @(x) complex(sqrt(x));
    t.intervals = [dlt 1];
    t.sigma     = 0;
    t.delta     = dlt;
    t.parity    = 'full';
  otherwise
    error('make_target:name', 'unknown target %s', name);
end

t.name  = lower(name);
t.alpha = 1;
t.grid  = @(p) nodes(t.intervals, max(800, 8*p));
t.lam   = t.grid(257);

t.gammas = unique([t.delta * logspace(-3, 1.6, 16), t.delta]);
t.taus   = linspace(1.6, pi, 9);

end


function lam = nodes(intervals, m)
lam = [];
for r = 1:size(intervals,1)
    a = intervals(r,1);  b = intervals(r,2);
    th = pi*(0:m-1)'/(m-1);
    lam = [lam; (a+b)/2 + (b-a)/2*cos(th)];  %#ok<AGROW>
end
lam = unique(lam);
end