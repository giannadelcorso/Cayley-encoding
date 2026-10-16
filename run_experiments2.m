%RUN_EXPERIMENTS2  The structured realization, on a family of Sturm-Liouville
%   operators.
%
%   This experiment is independent of the one in RUN_EXPERIMENTS: it shares no
%   data with the error curves and can be run on its own. It measures, for
%   A the three-point discretization of -(p(x)u')' on (0,1) with Dirichlet
%   conditions, the quantities that decide whether the Cayley encoding can be
%   realized without the factor alpha/gamma of the generic construction:
%
%     ratio    norm(u)*norm(v)/norm(R), which must stay bounded in N for the
%              subnormalization beta = 1 + 4*gamma*sqrt(N)*norm(u)*norm(v) of
%              the generator-based encoding to grow only as sqrt(N);
%     beta     that subnormalization, the number of rounds of amplitude
%              amplification recovering the unitary;
%     smooth   the degree of the Chebyshev polynomial in the normalized index
%              reproducing the generator to SP_TOL, which decides whether the
%              two state preparations have polylogarithmic depth;
%     gen      the agreement between the computed generator and the solution
%              int_0^x dt/p(t) of the homogeneous problem, which is what makes
%              the generator smooth and is checked rather than assumed.
%
%   Several coefficients are used, and the choice matters. With p identically
%   one the matrix is tridiag(-1,2,-1), which is Toeplitz and is therefore
%   diagonalized in closed form by the discrete sine transform: for that A the
%   function f(A)b can be computed in depth O(log^2 N) with no access model at
%   all, so a comparison of access models on it is not informative, however
%   favourable. It is kept as the first row, for continuity with the
%   literature and as a reference for the other coefficients. The rows that
%   carry the argument are those with p variable, where no fast transform
%   diagonalizes A and the alternatives are the three access models.
%
%   The routine forms the inverse explicitly, at a cost O(N^3), so the sizes
%   reached here are moderate. What is computed is the behaviour of the ratio
%   in N, which is what the argument needs; the counts quoted in the paper for
%   large N follow from that behaviour and are extrapolations, and are marked
%   as such.

pcases = { @(x) ones(size(x)),        'p \equiv 1',        '1'; ...
           @(x) exp(2*x),             'p = e^{2x}',        'exp(2*x)'; ...
           @(x) 1 + 9*x.^2,           'p = 1 + 9x^2',      '1+9*x^2'; ...
           @(x) 1 + 0.5*sin(2*pi*x),  'p = 1 + \sin(2\pi x)/2', '1+sin(2*pi*x)/2' };

ns    = 6:2:12;                 % N = 2^n
gfracs = [1e-6, 2e-3, 1e-1];                  % gamma = gfrac * smallest eigenvalue

S = struct('name', {}, 'gfrac', {}, 'N', {}, 'ratio', {}, 'beta', {}, ...
           'smooth', {}, 'gen', {}, 'kappa', {});

for gfrac = gfracs
    fprintf('\nstructured realization, gamma = %g*Delta\n\n', gfrac);
    fprintf('%-22s %6s %12s %8s %8s %10s %12s\n', ...
            'coefficient', 'N', '|u||v|/|R|', 'beta', 'smooth', 'gen', 'kappa');
    for c = 1:size(pcases,1)
        for n = ns
            N = 2^n;
            [dg, og, ev] = sl_matrix(N, pcases{c,1});
            s  = max(ev);
            o  = cost_structured(dg/s, og/s, 0, gfrac*min(ev)/s);

            h  = 1/(N+1);
            xg = (1:N)'*h;
            q  = 1 ./ pcases{c,1}(((0:N)'+0.5)*h);
            U  = h * cumsum(q(1:N));
            g  = 1 - abs(o.u' * U) / (norm(o.u)*norm(U));

            fprintf('%-22s %6d %12.3f %8.3f %8g %10.1e %12.3e\n', ...
                    pcases{c,2}, N, o.ratio, o.beta, o.smooth, g, max(ev)/min(ev));

            S(end+1) = struct('name', pcases{c,2}, 'gfrac', gfrac, 'N', N, ...
                              'ratio', o.ratio, 'beta', o.beta, ...
                              'smooth', o.smooth, 'gen', g, ...
                              'kappa', max(ev)/min(ev));            %#ok<SAGROW>
        end
        fprintf('\n');
    end
end

save('structured.mat', 'S', 'pcases', 'ns', 'gfracs');

fid = fopen('results_structured.txt', 'a');
try, ts = char(string(datetime)); catch, ts = datestr(now); end
fprintf(fid, '\n=== structured realization   %s\n', ts);
for gfrac = gfracs
    fprintf(fid, '\n%% gamma = %g * Delta\n', gfrac);
    write_latex_struct(fid, S([S.gfrac] == gfrac));
end
fclose(fid);