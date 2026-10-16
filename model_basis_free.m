function B = model_basis_free(lam, d, poles, alpha)
%MODEL_BASIS_FREE  Basis of the prescribed-pole rational functions with a free
%   numerator, the reference class of classical rational approximation.
%
%   B = MODEL_BASIS_FREE(LAM, D, POLES, ALPHA) returns the values at LAM of
%
%       T_i(lam/ALPHA) / D(lam),   i = 0..2*M*D,
%       D(lam) = prod_j ( (lam-SIGMA_j)^2 + GAMMA_j^2 )^D,
%
%   spanning Rat_{2MD,2MD} with poles at SIGMA_j +- i*GAMMA_j, of dimension
%   2*M*D+1. This is what a linear combination of resolvents reaches, at the
%   price of ceil(log2 M) ancillas and an l1 subnormalization, and what
%   Zolotarev's approximants live in.
%
%   It is included in the experiments as a reference and not as a competitor:
%   it is not a GQSP class and no unitary encoding reaches it, by
%   Theorem 5.2. Comparing it with MODEL_BASIS_MULTI at the same poles
%   separates the two questions that the multipole encoding raises. The gap
%   between the polynomial class and this one measures what placing the poles
%   buys; the gap between this one and the multipole class measures what the
%   numerator tied to the denominator by unitarity costs.
%
%   The basis used is the partial fraction one, a constant together with
%   (lam - w)^{-p} for p = 1..D at each of the 2M poles, and not the Chebyshev
%   numerators over a common denominator. The two span the same space, but the
%   common denominator prod_j((lam-SIGMA_j)^2+GAMMA_j^2)^D varies over the
%   nodes by a factor (HI/GAMMA_min)^{2D}, which at D = 8 and GAMMA_min = 0.05
%   is already 1e20: the least squares problem would then be governed by the
%   nodes nearest the poles and the computed error would be meaningless. Each
%   partial fraction is instead of bounded variation over the nodes, and the
%   column scaling of LAWSON handles the remaining spread between columns.

if nargin < 4 || isempty(alpha), alpha = 1; end                         %#ok<INUSD>

lam = lam(:);
m   = size(poles,1);
B   = ones(numel(lam), 1 + 2*m*d);
col = 1;
for j = 1:m
    w = poles(j,1) + 1i*poles(j,2);
    for p = 1:d
        col = col + 1;  B(:,col) = (lam - w)      .^ (-p);
        col = col + 1;  B(:,col) = (lam - conj(w)).^ (-p);
    end
end
B = complex(B);
end
