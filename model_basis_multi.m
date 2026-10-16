function [B, b] = model_basis_multi(lam, d, poles)
%MODEL_BASIS_MULTI  Basis matrix of the class reachable by the multipole
%   encoding, that is by GQSP applied to a product of Cayley factors.
%
%   [B, BL] = MODEL_BASIS_MULTI(LAM, D, POLES) returns the m by 2*D+1 matrix of
%   the values at the nodes LAM of the functions BL(lam)^k, k = -D..D, where
%
%       BL(lam) = prod_j ( lam - SIGMA_j - i*GAMMA_j )
%                      / ( lam - SIGMA_j + i*GAMMA_j )
%
%   is the finite Blaschke product of the real line whose factors are the
%   Cayley encodings centred at the rows of POLES = [SIGMA_j, GAMMA_j].
%
%   The class is {P o BL : P Laurent of degree D, |P| <= 1 on the circle}. It
%   has dimension 2*D+1 whatever the number M of factors, and is applied with
%   2*D queries to the single unitary BL(A), each of which costs M shifted
%   solves in the generic realization. Two counts therefore have to be kept
%   apart: 2*D queries to the encoding, and 2*D*M applications of a Cayley
%   factor. The first is the query model, the second is what compares the
%   multipole route with the single pair when one factor costs the same in
%   both.
%
%   By Proposition 5.4 the class is a subspace of dimension 2*D+1 inside the
%   space Rat_{2MD,2MD} of dimension 2*M*D+1 with the same poles and a free
%   numerator, so the inclusion is strict as soon as M >= 2. What the poles
%   buy and what the tied numerator costs are separate questions, and the
%   second is answered by comparing with MODEL_BASIS_FREE.
%
%   Alongside B the routine returns the values of BL at the nodes, which are
%   used to inspect the accuracy density of the composite map: the phase of
%   BL has derivative equal to the sum of the M Lorentzian densities of the
%   individual factors.

lam = lam(:);
b   = ones(size(lam));
for j = 1:size(poles,1)
    s = poles(j,1);  g = poles(j,2);
    b = b .* (lam - s - 1i*g) ./ (lam - s + 1i*g);
end
B = b .^ (-d:d);                      % implicit expansion
end
