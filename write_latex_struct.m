function write_latex_struct(fid, S)
%WRITE_LATEX_STRUCT  Rows of the table of the structured realization.
%
%   Only the rows are produced, the tabular environment and the headers staying
%   in the LaTeX source. The coefficient is repeated on its first row only, so
%   that the table reads by block.
%
%   The columns are the coefficient, the dimension, the balance of the
%   generators norm(u)*norm(v)/norm(R), the subnormalization BETA of the affine
%   step, the degree of the Chebyshev polynomial in the normalized index that
%   reproduces a generator to SP_TOL, and the condition number.
%
%   The agreement between the computed generators and the discretizations of
%   int_0^x dt/p(t) is not tabulated: it is the same on every row, being of
%   order (gamma/Delta)^2 and hence independent of N and of p, and it is quoted
%   in the caption. Its range over the run is written as a comment after the
%   rows, so that the value in the caption can be checked against the data.

prev = '';
for k = 1:numel(S)
    if strcmp(S(k).name, prev)
        lead = '';
    else
        lead = ['$' S(k).name '$'];  prev = S(k).name;
        if k > 1, fprintf(fid, '\\hline\n'); end
    end
    fprintf(fid, '%s & $%d$ & $%.2f$ & $%s$ & $%d$ & $%s$ \\\\\n', ...
        lead, S(k).N, S(k).ratio, fmt(S(k).beta - 1), S(k).smooth, fmt(S(k).kappa));
end

fprintf(fid, '%% generators agree with int dt/p to within [%.0e, %.0e]\n', ...
        min([S.gen]), max([S.gen]));
end

function s = fmt(x)
%FMT  Scientific notation with one decimal, as used throughout the tables.
if x < 1e4
    s = sprintf('%.0f', x);
else
    e = floor(log10(x));
    s = sprintf('%.1f\\cdot10^{%d}', x/10^e, e);
end
end
