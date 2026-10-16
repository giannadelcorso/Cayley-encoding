function [err, sup, c, F] = best_scaled(B, f, Bc, opts)
%BEST_SCALED  Best approximant at a fixed degree and a fixed value of the free
%   parameter, chosen so as to minimize the cost rather than the error alone.
%
%   [ERR, SUP, C, F] = BEST_SCALED(B, F_, BC, OPTS) returns a coefficient
%   vector C together with
%
%       ERR = max_j |(B*c)_j - f_j|      on the nodes of the spectral set,
%       SUP = max_l |(BC*c)_l|           on the domain of the constraint.
%
%   BEST_ERROR already minimizes the product ERR*MAX(SUP,1) over GAMMA and
%   TAU. What is added here is the choice of the approximant itself at a fixed
%   value of the parameter: solving the minimax problem on the spectral set
%   alone determines ERR but leaves SUP to whatever comes out.
%
%   Why the two are not the same. SUP is undetermined by the problem on the
%   spectral set wherever the image of that set fails to cover the domain of
%   the constraint: at the two gaps of the window, at the gap of the sign
%   function, at the gap of 1/lam about the origin, on the negative half for
%   the square root, which is prescribed only on the positive one, and on the
%   whole complementary arc of the circle under the exponential encoding
%   whenever TAU < PI/ALPHA. On the uncovered part nothing constrains the
%   approximant, so the optimal set contains elements of very large supremum
%   there and the recorded value depends on the arithmetic rather than on the
%   model. It is also far from the smallest value compatible with the
%   accuracy: accepting a slightly larger error usually brings SUP back to one
%   and lowers the count by orders of magnitude.
%
%   Method. The constrained problem is solved through the family of ordinary
%   linear Chebyshev problems
%
%       c(mu) = argmin_c  max( max_S |B*c - f| , mu * max_C |BC*c| ),
%
%   each of which is a minimax problem on the stacked system [B; mu*BC]
%   against the target [f; 0], and is therefore solved by LAWSON exactly as
%   before, with the same safeguards. At MU = 0 the constraint is absent and
%   C(0) is the approximant returned today; as MU grows, ERR increases and SUP
%   decreases, so the family traces the whole error-rescaling frontier and the
%   pair wanted is read off it. Since MU = 0 belongs to the ladder, the result
%   is never worse than the value obtained without the sweep.
%
%   Two criteria. Without OPTS.EPS the pair minimizing ERR*MAX(SUP,1) is
%   returned, which is the criterion BEST_ERROR applies to the free parameter
%   and keeps the two consistent. With a target accuracy in OPTS.EPS the pair
%   of smallest MAX(SUP,1) among those meeting it is returned, which is the
%   criterion for a table quoting the count at a prescribed accuracy: accuracy
%   beyond the target is of no use and is better spent on lowering SUP. The
%   two differ when the degree overshoots the target, and on the square root
%   the difference is a factor of two in the count. When no point of the
%   ladder meets OPTS.EPS the product criterion is used and the returned ERR
%   exceeds the target, which the caller detects as it does now by comparing
%   ERR with the tolerance.
%
%   OPTS fields, all optional: EPS (target accuracy, default none), NMU
%   (length of the ladder, default 12), RATIO (ratio of the ladder, default
%   3), NBIS (bisections refining the target criterion, default 6).
%
%   F is the frontier itself, one row per multiplier, with columns
%   [MU, ERR, SUP, ERR*MAX(SUP,1)], for inspection and for plotting.

if nargin < 4 || isempty(opts), opts = struct(); end
epst  = getopt(opts, 'eps',   []);
nmu   = getopt(opts, 'nmu',   12);
ratio = getopt(opts, 'ratio', 3);
nbis  = getopt(opts, 'nbis',  6);

f  = f(:);
z0 = zeros(size(Bc,1), 1);

% The unconstrained solve. It is the first point of the frontier and it also
% sets the scale of the ladder: at the optimum of the constrained problem the
% two terms of the maximum are equal, so the multiplier that brings SUP to one
% is of the order of the error itself.
[e0, s0, c0] = solve_one(B, f, Bc, 0, z0);
F = [0, e0, s0, e0*max(s0,1)];
C = {c0};

mu = max(e0, realmin);
for k = 1:nmu                                                       %#ok<NASGU>
    [ek, sk, ck] = solve_one(B, f, Bc, mu, z0);
    F = [F; mu, ek, sk, ek*max(sk,1)];                              %#ok<AGROW>
    C{end+1} = ck;                                                  %#ok<AGROW>
    % Once the constraint holds with room to spare, larger multipliers only
    % trade accuracy for a rescaling below one, which buys nothing.
    if sk <= 1, break; end
    mu = mu * ratio;
end

jbest = [];
if ~isempty(epst)
    % ERR increases and SUP decreases with MU, so the cheapest feasible point
    % sits at the largest multiplier still meeting the target. The ladder
    % brackets it and a few bisections in the logarithm locate it, which
    % matters because one step of the ladder can carry the error from well
    % below the target to well above it.
    ok = find(F(:,2) <= epst);
    if ~isempty(ok)
        [~, jj] = max(F(ok,1));
        jbest = ok(jj);
        jhi = find(F(:,2) > epst & F(:,1) > F(jbest,1), 1, 'first');
        if ~isempty(jhi)
            mlo = F(jbest,1);  mhi = F(jhi,1);
            if mlo <= 0, mlo = mhi * 1e-8; end
            for it = 1:nbis                                          %#ok<NASGU>
                mm = sqrt(mlo*mhi);
                [em, sm, cm] = solve_one(B, f, Bc, mm, z0);
                if em <= epst
                    mlo = mm;
                    F = [F; mm, em, sm, em*max(sm,1)];               %#ok<AGROW>
                    C{end+1} = cm;                                   %#ok<AGROW>
                    jbest = size(F,1);
                else
                    mhi = mm;
                end
            end
        end
    end
end
if isempty(jbest)
    [~, jbest] = min(F(:,4));
end

err = F(jbest,2);  sup = F(jbest,3);  c = C{jbest};
end

% -------------------------------------------------------------------------

function [e, s, c] = solve_one(B, f, Bc, mu, z0)
%SOLVE_ONE  One member of the family, and the two quantities judging it.
%   LAWSON is called with its usual interface; only the system it is given
%   changes. The error is recomputed from C on the nodes of the spectral set
%   alone, since the value LAWSON returns refers to the stacked system.
if mu == 0
    [~, ~, c] = lawson(B, f);
else
    [~, ~, c] = lawson([B; mu*Bc], [f; z0]);
end
if isempty(c)
    c = zeros(size(B,2), 1);
end
e = max(abs(B*c - f));
s = max(abs(Bc*c));
end

function v = getopt(s, name, dflt)
if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = dflt; end
end
