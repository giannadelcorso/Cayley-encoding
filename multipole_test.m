function R = multipole_test(name, ms, ds, eps_tol, verbose)
%MULTIPOLE_TEST  Does placing several poles help, and what does the tied
%   numerator cost.
%
%   R = MULTIPOLE_TEST(NAME, MS, DS, EPS_TOL) compares, on the target NAME,
%   four classes at each degree in DS:
%
%     poly      polynomials of degree 2*D, the QSVT class;
%     cay1      one Cayley pair, width optimized, the class of the paper;
%     cayM      M Cayley pairs for each M in MS, poles clustered
%               geometrically towards the difficulty of the target;
%     free      Rat_{2MD,2MD} with the same poles and a free numerator, the
%               class of a linear combination of resolvents, included as a
%               reference and not as a competitor since Theorem 5.2 excludes
%               it from the unitary encodings.
%
%   Three readings come out of one table.
%
%   The gap between poly and free measures what placing the poles buys, and
%   is the classical statement: on the sign function and on 1/lam, poles
%   clustered geometrically towards the singularity give a root-exponential
%   rate where polynomials give a geometric one.
%
%   The gap between free and cayM measures what unitarity costs. By
%   Proposition 5.4 the multipole class has dimension 2*D+1 inside a space of
%   dimension 2*M*D+1, so most of that space is unreachable, and the question
%   is whether the reachable part retains the advantage.
%
%   The comparison between cay1 and cayM has to be read on two counts, both
%   reported. In the query model the encoding is an oracle and both cost 2*D
%   applications whatever M. In any realization the single unitary is a
%   product of M Cayley factors, so the count of factors is 2*D*M, and the
%   comparison at equal factor count is the one that decides whether several
%   poles are worth their price.
%
%   Every class is solved by BEST_SCALED, so the rescaling that makes the
%   approximant implementable is chosen rather than read off, on the unit
%   circle for the two unitary classes and on [-ALPHA,ALPHA] for the
%   polynomial one. The free class is not implementable by any of the three
%   models, and its error is reported without a rescaling.

if nargin < 1 || isempty(name),    name    = 'sign';        end
if nargin < 2 || isempty(ms),      ms      = [2 4];         end
if nargin < 3 || isempty(ds),      ds      = [4 8 16 32];   end
if nargin < 4 || isempty(eps_tol), eps_tol = 1e-6;          end
if nargin < 5 || isempty(verbose), verbose = true;          end

t = make_target(name);
t.eps = eps_tol;
opt = struct('eps', eps_tol);
hi  = 1;                       % the outermost width, of the order of ||A||

R.name = name;  R.ds = ds(:)';  R.ms = ms(:)';  R.eps = eps_tol;
R.poly = nan(1,numel(ds));  R.poly_sup = nan(1,numel(ds));
R.cay1 = nan(1,numel(ds));  R.cay1_sup = nan(1,numel(ds));
R.cayM = nan(numel(ms),numel(ds));  R.cayM_sup = nan(numel(ms),numel(ds));
R.free = nan(numel(ms),numel(ds));

if verbose
    fprintf('\n=== %s, delta = %.3g, target accuracy %.0e ===\n', ...
            name, t.delta, eps_tol);
    fprintf('%4s %10s %10s', '2d', 'poly', 'cay m=1');
    for i = 1:numel(ms), fprintf(' %10s %10s', sprintf('cay m=%d',ms(i)), ...
                                 sprintf('free m=%d',ms(i))); end
    fprintf('\n');
end

for jd = 1:numel(ds)
    d = ds(jd);

    % Polynomial and single-pair classes, through the existing routines so
    % that the numbers are the ones the rest of the code produces.
    [R.poly(jd), ~, R.poly_sup(jd)] = best_error('polynomial',  t, d, 'full');
    [R.cay1(jd), ~, R.cay1_sup(jd)] = best_error('cayley',      t, d, 'full');

    for jm = 1:numel(ms)
        m  = ms(jm);
        % Two pole configurations are needed, and keeping them apart is the
        % point of the experiment. The multipole encoding must not alias, so
        % its widths are inflated until the phase excursion over the spectral
        % set stays below 2*PI; the free-numerator class is not a unitary
        % encoding, has no phase to wrap, and is therefore given the ideal
        % clustering. The comparison between the two then shows what the
        % aliasing constraint costs, separately from what the tied numerator
        % costs.
        span = [min(t.intervals(:)), max(t.intervals(:))];
        pl_ideal  = poles_for('geometric', t.sigma, t.delta, hi, m);
        [pl, exc] = poles_for('geometric', t.sigma, t.delta, hi, m, span);
        R.exc(jm) = exc;  R.gmin(jm) = min(pl(:,2));
        R.gmin_ideal(jm) = min(pl_ideal(:,2));
        lam = t.grid(2*m*d+1);
        f   = t.fh(lam);

        % Multipole class. The constraint acts on the whole unit circle, as
        % for a single pair: the encoding is one unitary whatever M.
        Bm  = model_basis_multi(lam, d, pl);
        ngc = max(512, 8*(2*d+1));
        zc  = exp(2i*pi*(0:ngc-1)'/ngc);
        Bc  = zc .^ (-d:d);
        [R.cayM(jm,jd), R.cayM_sup(jm,jd)] = best_scaled(Bm, f, Bc, opt);

        % Free-numerator reference, unconstrained.
        Bf  = model_basis_free(lam, d, pl_ideal, t.alpha);
        R.free(jm,jd) = lawson(Bf, f);
    end

    if verbose
        fprintf('%4d %10.3e %10.3e', 2*d, R.poly(jd), R.cay1(jd));
        for jm = 1:numel(ms)
            fprintf(' %10.3e %10.3e', R.cayM(jm,jd), R.free(jm,jd));
        end
        fprintf('\n');
    end
end

if verbose, report_costs(R); end
end

% -------------------------------------------------------------------------

function report_costs(R)
%REPORT_COSTS  The same table read as a cost at the prescribed accuracy.
fprintf('\ncost at %.0e:  queries to the encoding (2d), and Cayley factors (2dm)\n', R.eps);
fprintf('%-14s %14s %14s\n', 'class', 'queries', 'factors');
fprintf('%-14s %14s %14s\n', 'polynomial', cnt(first(R.ds, R.poly, R.poly_sup, 1)), '--');
fprintf('%-14s %14s %14s\n', 'cayley m=1', cnt(first(R.ds, R.cay1, R.cay1_sup, 1)), ...
                             cnt(first(R.ds, R.cay1, R.cay1_sup, 1)));
for jm = 1:numel(R.ms)
    m = R.ms(jm);
    q = first(R.ds, R.cayM(jm,:), R.cayM_sup(jm,:), 1);
    fprintf('%-14s %14s %14s\n', sprintf('cayley m=%d',m), cnt(q), cnt(q*m));
end
for jm = 1:numel(R.ms)
    m = R.ms(jm);
    q = first(R.ds, R.free(jm,:), ones(size(R.ds)), 1);
    fprintf('%-14s %14s %14s   (reference, not implementable)\n', ...
            sprintf('free m=%d',m), cnt(q), cnt(q*m));
end

    function c = first(ds, e, s, ~)
    % Least count 2*d*max(sup,1) among the degrees reaching the accuracy.
    c = inf;
    for i = 1:numel(ds)
        if e(i) <= R.eps
            c = min(c, 2*ds(i)*max(s(i),1));
        end
    end
    end
end

function s = cnt(x)
if ~isfinite(x), s = 'beyond grid'; else, s = sprintf('%.0f', x); end
end
