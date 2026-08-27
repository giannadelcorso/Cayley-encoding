%RUN_EXPERIMENTS  Reproduces the numerical experiments of the paper.
%
%   Two experiments are run.
%
%   (1) Error curves of the three access models on four functions, and the
%       effective cost at a prescribed accuracy. The result is saved in
%       curves.mat and printed as a table.
%
%   (2) The structured realization on the Dirichlet Laplacian: balance of the
%       generators of the shifted resolvent, and the resulting subnormalization
%       beta.
%
%   Expect experiment (1) to take a few minutes; the cost of one evaluation
%   grows as M*P^2 with P = 2*D+1, so most of the time is spent at the largest
%   degrees.

% Every write to the log opens and closes the file, so that it stays readable
% while the computation runs and no handle is left open if it is interrupted.

names = {'resolvent', 'inverse', 'sign', 'sqrt', 'expdecay', 'expimag', 'window'};

ds      = [1 2 3 4 6 8 12 16 24 32 48 64 96 128];
eps_tol = 1e-6;

% ---------------------------------------------------------------- experiment 1

curves = cell(1, numel(names));
for k = 1:numel(names)
    fprintf('curve for %s ...\n', names{k});
    fid = fopen('results.txt', 'a');
    fprintf(fid, '\n=== %s   %s\n', names{k}, string(datetime));
    fclose(fid);
    curves{k} = error_curve(make_target(names{k}), ds, [], 'full');
end
save('curves.mat', 'curves', 'names', 'ds');
fid = fopen('results.txt', 'a');
write_latex(fid, names, curves, ds, eps_tol);
fclose(fid);
models = {'cayley', 'exponential', 'polynomial'};
fprintf('\neffective cost 2*d*eta at eps = %.0e\n\n', eps_tol);
fprintf('%-10s %22s %22s %22s\n', 'function', models{:});

for k = 1:numel(names)
    t = make_target(names{k});
    line = sprintf('%-10s', names{k});
    for j = 1:numel(models)
        e = curves{k}.(models{j});
        best = inf;  bn = NaN;  be = NaN;
        for i = 1:numel(ds)
            if e(i) > eps_tol, continue; end
            switch models{j}
              case 'cayley',      par = curves{k}.gamma(i);
              case 'exponential', par = curves{k}.tau(i);
              otherwise,          par = [];
            end
            [~, s] = model_error_at(models{j}, t, ds(i), par, 'full');
            c = 2*ds(i)*max(s,1);
            if c < best, best = c;  bn = 2*ds(i);  be = s;  end
        end
        if isinf(best)
            line = [line sprintf('%22s', 'beyond grid')];        %#ok<AGROW>
        else
            line = [line sprintf('%14.1f (%5.2f)', best, be)];   %#ok<AGROW>
        end
    end
    fprintf('%s\n', line);
end

% ---------------------------------------------------------------- experiment 2

fprintf('\nstructured realization, Dirichlet Laplacian, gamma = 0.002*Delta\n\n');
fprintf('%8s %12s %14s %10s\n', 'N', '|u||v|/|R|', 'check', 'beta');

for n = 6:2:12
    N  = 2^n;
    k  = (1:N)';
    ev = 4*sin(k*pi/(2*(N+1))).^2;
    s  = max(ev);
    o  = cost_structured(2/s*ones(N,1), -1/s*ones(N-1,1), 0, 0.002*min(ev)/s);
    fprintf('%8d %12.3f %14.1e %10.3f\n', N, o.ratio, o.check, o.beta);
end
