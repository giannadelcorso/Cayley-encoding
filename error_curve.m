function C = error_curve(t, ds, models, parity, floor_level)
%ERROR_CURVE  Maximum error as a function of the degree.
%
%   C = ERROR_CURVE(T, DS, MODELS, PARITY) computes, for each degree in DS and
%   each access model in MODELS, the best approximation of the target T in the
%   corresponding class, with the free parameter chosen at that degree so as to
%   minimize the error times the rescaling that makes the approximant
%   implementable.
%
%   The curve is the primary datum of the experiments: every reading is
%   extracted from it without recomputation, the table through BEST_COST and
%   the plot through WRITE_FIGURE.
%
%   Fields of C:
%     d                        the vector of degrees
%     cayley, exponential, polynomial   error at each degree
%     gamma, tau               the parameter selected at each degree
%     sup                      a structure with one field per model, giving the
%                              rescaling needed to satisfy the implementability
%                              constraint, which multiplies the query count
%     flat                     a structure with one field per model, true at
%                              the degrees that were not computed
%
%   PARITY applies to the polynomial model and defaults to 'even'.
%
%   Once a class reaches FLOOR_LEVEL, default 1e-14, its error is that of the
%   arithmetic and no larger degree can improve it, the class containing the
%   target. Two further degrees are then computed, so that the plotted curve
%   shows the plateau instead of ending abruptly, and the remaining entries are
%   filled with the value attained. This is the curve and not an extrapolation:
%   the classes are nested, an approximant of degree D being also one of every
%   larger degree, so the best error is nonincreasing and is already at the
%   floor. The entries filled this way are flagged in C.flat, and the free
%   parameter is carried over unchanged. Most of the cost of a curve lies in
%   its largest degrees, so on the targets that belong to the reachable class
%   this saves the greater part of the work.

if nargin < 2 || isempty(ds)
    ds = [1 2 3 4 6 8 12 16 24 32 48 64 96 128];
end
if nargin < 3 || isempty(models)
    models = {'cayley', 'exponential', 'polynomial'};
end
if nargin < 4 || isempty(parity),      parity      = 'even'; end
if nargin < 5 || isempty(floor_level), floor_level = 1e-14;  end

nextra = 2;                          % degrees computed past the floor

C.d      = ds(:)';
C.parity = parity;
for k = 1:numel(models)
    C.(models{k})      = nan(1, numel(ds));
    C.sup.(models{k})  = nan(1, numel(ds));
    C.flat.(models{k}) = false(1, numel(ds));
end
C.gamma = nan(1, numel(ds));
C.tau   = nan(1, numel(ds));

done  = false(1, numel(models));     % classes already past the floor
extra = zeros(1, numel(models));     % degrees computed since the floor

for j = 1:numel(ds)
    for k = 1:numel(models)
        if done(k)
            C.(models{k})(j)      = C.(models{k})(j-1);
            C.sup.(models{k})(j)  = C.sup.(models{k})(j-1);
            C.flat.(models{k})(j) = true;
            switch lower(models{k})
              case 'cayley',      C.gamma(j) = C.gamma(j-1);
              case 'exponential', C.tau(j)   = C.tau(j-1);
            end
            continue
        end

        [e, p, s] = best_error(models{k}, t, ds(j), parity);
        C.(models{k})(j)     = e;
        C.sup.(models{k})(j) = s;
        switch lower(models{k})
          case 'cayley',      C.gamma(j) = p;
          case 'exponential', C.tau(j)   = p;
        end
        % Progress log, appended so that the run can be followed while it
        % proceeds and the record survives an interruption.
        fid = fopen('results.txt', 'a');
        fprintf(fid, 'd = %4d  %-12s err = %.2e  eta = %.2f\n', ...
                ds(j), models{k}, e, s);
        fclose(fid);

        % Once the error is at the level of the arithmetic the class contains
        % the function and no larger degree can do better. Two more degrees
        % are computed, so that the curve is seen to stay flat, and the rest
        % are filled in without being computed.
        if e <= floor_level
            extra(k) = extra(k) + 1;
            if extra(k) > nextra
                done(k) = true;
            end
        end

    end
end
end
