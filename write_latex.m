function write_latex(fid, names, curves, ds, eps_tol)
%WRITE_LATEX  Writes the two tables of the paper as LaTeX rows.
%
%   Only the rows are produced: the tabular environment and the column
%   headers stay in the LaTeX source, since they carry the names of the
%   functions in mathematical notation. For each function and each access
%   model the routine reports min(2*d*eta) over the degrees that reach
%   EPS_TOL, together with the eta attained there, and a dash when the
%   tolerance is not reached within the degrees computed.

models = {'cayley', 'exponential', 'polynomial'};

fprintf(fid, '\n%% effective cost 2 d eta at eps = %.0e\n', eps_tol);
for k = 1:numel(names)
    t = make_target(names{k});
    fprintf(fid, '%-12s', names{k});
    for j = 1:numel(models)
        e = curves{k}.(models{j});
        best = inf;  be = NaN;
        for i = 1:numel(ds)
            if e(i) > eps_tol, continue; end
            switch models{j}
              case 'cayley',      par = curves{k}.gamma(i);
              case 'exponential', par = curves{k}.tau(i);
              otherwise,          par = [];
            end
            [~, s] = model_error_at(models{j}, t, ds(i), par, 'full');
            c = 2*ds(i)*max(s,1);
            if c < best, best = c;  be = s;  end
        end
        if isinf(best)
            fprintf(fid, ' & --');
        else
            fprintf(fid, ' & $%s$ \\ ($%.2f$)', fmt(best), be);
        end
    end
    fprintf(fid, ' \\\\\n');
end

fprintf(fid, '\n%% generators of the shifted resolvent\n');
for n = 6:2:12
    N  = 2^n;
    k  = (1:N)';
    ev = 4*sin(k*pi/(2*(N+1))).^2;
    s  = max(ev);
    o  = cost_structured(2/s*ones(N,1), -1/s*ones(N-1,1), 0, 0.002*min(ev)/s);
    fprintf(fid, '$%d$ & $%.2f$ & $%.1e$ & $%.3f$ \\\\\n', ...
            N, o.ratio, o.check, o.beta);
end
end

function s = fmt(x)
if x < 1e4
    s = sprintf('%.0f', x);
else
    e = floor(log10(x));
    s = sprintf('%.1f\\cdot10^{%d}', x/10^e, e);
end
end