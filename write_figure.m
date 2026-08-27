function write_figure(fid, names, curves, ds)
%WRITE_FIGURE  Writes the error curves as pgfplots coordinate lists.
%
%   The strings produced are meant to be pasted into the \addplot commands of
%   the figure in the paper; the axis, the colours and the markers stay in the
%   LaTeX source. Degrees filled in by the early stop of ERROR_CURVE are left
%   out, since they repeat a value already plotted.

models = {'cayley', 'exponential', 'polynomial'};
q = 2*ds;

for k = 1:numel(names)
    fprintf(fid, '\n%% --- %s\n', names{k});
    for j = 1:numel(models)
        e = curves{k}.(models{j});
        keep = ~curves{k}.flat.(models{j});      % skip the entries not computed
        fprintf(fid, '%% %s\n', models{j});
        fprintf(fid, 'coordinates {');
        fprintf(fid, '(%d,%.2e) ', [q(keep); e(keep)]);
        fprintf(fid, '};\n');
    end
end
end