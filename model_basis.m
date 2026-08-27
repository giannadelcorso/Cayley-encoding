function B = model_basis(model, lam, d, par, alpha, sigma, parity)
%MODEL_BASIS  Basis matrix of the class reachable by an access model.
%
%   B = MODEL_BASIS(MODEL, LAM, D, PAR, ALPHA, SIGMA) returns the m by p
%   matrix of the values of the p = 2*D+1 basis functions at the nodes LAM.
%
%   MODEL = 'cayley'       columns z(lam)^k, k = -D..D, with
%                          z(lam) = (lam-SIGMA-i*PAR)/(lam-SIGMA+i*PAR),
%                          PAR = gamma.  The class is Rat_{2d,2d} with poles
%                          at SIGMA +- i*gamma.
%   MODEL = 'exponential'  columns exp(i*k*PAR*lam), k = -D..D, PAR = tau.
%                          Trigonometric polynomials in tau*lam.
%   MODEL = 'polynomial'   columns T_k(lam/ALPHA), applied by QSVT.  The
%                          optional argument PARITY selects the formulation:
%                          'full' takes k = 0..2*D, a polynomial of mixed
%                          parity, which QSVT realizes by combining its even
%                          and odd parts at the cost of one further ancilla
%                          and a factor two in the subnormalization; 'even'
%                          takes k = 0,2,..,2*D and 'odd' takes k = 1,3,..,2*D-1,
%                          which are the polynomials QSVT realizes directly in
%                          its standard form.  The default is 'even', since a
%                          polynomial of mixed parity is unconstrained on the
%                          part of [-ALPHA,ALPHA] not covered by the spectral
%                          set and may there exceed the implementability
%                          bound by several orders of magnitude.
%
%   All three classes have the same dimension and are applied with 2*D
%   queries to the corresponding access model, so a comparison at fixed D is a
%   comparison at fixed cost in the query model.

if nargin < 5 || isempty(alpha),  alpha = 1;  end
if nargin < 6 || isempty(sigma),  sigma = 0;  end
if nargin < 7 || isempty(parity), parity = 'even'; end

lam = lam(:);
k   = -d:d;

switch lower(model)
  case 'cayley'
    gamma = par;
    z = (lam - sigma - 1i*gamma) ./ (lam - sigma + 1i*gamma);
    B = z .^ k;                       % implicit expansion
  case 'exponential'
    tau = par;
    B = exp(1i * (lam * (tau * k)));
  case 'polynomial'
    t  = max(-1, min(1, lam/alpha));
    th = acos(t);
    switch lower(parity)
      case 'full', kp = 0:2*d;
      case 'even', kp = 0:2:2*d;
      case 'odd',  kp = 1:2:2*d;
      otherwise
        error('model_basis:parity', 'unknown parity %s', parity);
    end
    B  = complex(cos(th * kp));
  otherwise
    error('model_basis:model', 'unknown model %s', model);
end
end
