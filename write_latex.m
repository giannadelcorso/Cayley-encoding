function write_latex(fid, names, curves, ds, eps_tol, parities)

models = {'cayley', 'exponential', 'polynomial'};

for k = 1:numel(names)
    fprintf(fid, '%-12s', names{k});
    for j = 1:numel(models)
        [c, s] = best_cost(curves{k}, models{j}, ds, eps_tol);
        % the factor two of the mixed formulation is applied in BEST_COST
        if isinf(c)
            fprintf(fid, ' & --');
        else
            fprintf(fid, ' & $%s$ \\ ($%.2f$)', fmt(c), s);
        end
    end
    fprintf(fid, ' \\\\\n');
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