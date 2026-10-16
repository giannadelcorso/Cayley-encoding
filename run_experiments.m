%RUN_EXPERIMENTS  Reproduces the numerical experiments of the paper.
%
%   The error curves of the three access models on the eight test functions,
%   and the effective cost 2*d*eta at a prescribed accuracy. Everything is read
%   from the curves, which are computed once per mode and saved in curves.mat;
%   no quantity is recomputed when the tables are written.
%
%   Two modes are run.
%
%     constrained    the approximant is chosen by BEST_SCALED, which sweeps a
%                    family of constrained problems and returns the one of
%                    smallest ETA among those meeting EPS_TOL;
%     unconstrained  the minimax problem is solved on the spectral set alone
%                    and ETA is read afterwards.
%
%   The multiplier zero belongs to the family swept by BEST_SCALED, so the
%   constrained mode is never worse and the difference between the two tables
%   measures how much of the cost is due to the part of the constraint domain
%   that the image of the spectral set does not cover.
%
%   The sweeps over the free parameter run in parallel; with no pool open
%   MATLAB executes them serially and the results are unchanged.

names = { 'resolvent','inverse', 'sign', 'window', ...
         'sqrt', 'sqrtabs', 'expdecay', 'expimag'};

ds      = [1 2 3 4 6 8 12 16 24 32 48 64 96 128];
eps_tol = 1e-6;
%modes   = {'constrained', 'unconstrained'};
modes   = {'constrained'};

curves = cell(numel(modes), numel(names));
parities = cell(1, numel(names));
for m = 1:numel(modes)
    for k = 1:numel(names)
        fprintf('%-14s curve for %s ...\n', modes{m}, names{k});
        t     = make_target(names{k});
        parities{k} = t.parity;
        %t.eps = eps_tol;                     % criterion of the table
        if strcmp(modes{m}, 'unconstrained')
            t.constrain = false;
        end
        fid = fopen('results_new.txt', 'a');
        fprintf(fid, '\n=== %s / %s   %s\n', modes{m}, names{k}, string(datetime));
        fclose(fid);
        curves{m,k} = error_curve(t, ds, [], t.parity);
        save('curves.mat', 'curves', 'names', 'ds', 'eps_tol', 'modes', 'parities');
    end
end

% ------------------------------------------------------------------- tables

models = {'cayley', 'exponential', 'polynomial'};
fid = fopen('results_new.txt', 'a');
for m = 1:numel(modes)
    fprintf('\n%s, effective cost 2*d*eta at eps = %.0e\n\n', modes{m}, eps_tol);
    fprintf('%-10s %22s %22s %22s\n', 'function', models{:});
    fprintf(fid, '\n%% %s, effective cost 2 d eta at eps = %.0e\n', modes{m}, eps_tol);
    write_latex(fid, names, curves(m,:), ds, eps_tol, parities);
    for k = 1:numel(names)
        line = sprintf('%-10s', names{k});
        for j = 1:numel(models)
            [c, s] = best_cost(curves{m,k}, models{j}, ds, eps_tol);
            if isinf(c)
                line = [line sprintf('%22s', 'beyond grid')];       %#ok<AGROW>
            else
                line = [line sprintf('%14.1f (%5.2f)', c, s)];      %#ok<AGROW>
            end
        end
        fprintf('%s\n', line);
    end
end
fclose(fid);

% ------------------------------------------------------------------ figures

fid = fopen('results_new.txt', 'a');
fprintf(fid, '\n%% pgfplots coordinates, constrained mode\n');
write_figure(fid, names, curves(1,:), ds);
fclose(fid);
fprintf('\nrows and coordinates written to results_new.txt\n');
