function out = l1_l2_mz_const(w, point_set_name, m, varargin)
%L1_L2_MZ_CONST  Smooth Manopt estimate for the mixed L^1--L^2 MZ constant.
%
%   out = l1_l2_mz_const(w, point_set_name, m, 'Name', value, ...)
%
%   The target constant is
%
%       max_{||a||_2 <= 1} sum_i |w_i| |(Y' a)_i|.
%
%   The implementation replaces |x| by sqrt(x^2 + epsilon^2) and solves the
%   smoothed problem on the coefficient sphere with Manopt.
%
% Inputs
%   w              : N-by-1 quadrature weights.
%   point_set_name : name of the point set on the sphere.
%   m              : spherical-harmonic degree.
%
% Name-Value options
%   'MaxIter'          : maximum Manopt iterations per start (default 30).
%   'NumStarts'        : number of random restarts (default 8).
%   'ManoptSolver'     : 'conjugategradient' (default) | 'trustregions'.
%   'SmoothingEpsilon' : smoothing parameter epsilon (default 1e-6).
%   'Quiet'            : suppress Manopt output (default true).
%
% Outputs
%   out : struct with fields lower, status, manopt, coefficients, etc.

p = inputParser;
p.FunctionName = 'l1_l2_mz_const';
addParameter(p, 'MaxIter', 30, @(x) isscalar(x) && x >= 1);
addParameter(p, 'NumStarts', 8, @(x) isscalar(x) && x >= 1);
addParameter(p, 'ManoptSolver', 'conjugategradient', @(x) any(strcmpi(string(x), ["trustregions", "conjugategradient"])));
addParameter(p, 'SmoothingEpsilon', 1e-6, @(x) isscalar(x) && x > 0);
addParameter(p, 'Quiet', true, @(x) islogical(x) && isscalar(x));
parse(p, varargin{:});
opts = p.Results;

w_abs = abs(w(:));
Y = spharm(point_set_name, m);        % basis x nodes
n = numel(w_abs);

out = struct();
out.degree = m;
out.num_nodes = n;
out.dim = size(Y, 1);
out.lower = NaN;
out.status = "not_run";
out.method = "smooth_manopt";
out.manopt = struct('available', l12_manopt_available(opts.ManoptSolver), ...
    'status', "not_run", 'value', NaN, 'smooth_value', NaN, ...
    'true_abs_value', NaN, 'solver', string(opts.ManoptSolver));
out.coefficients = [];
out.options = opts;

if ~out.manopt.available
    out.status = "manopt_unavailable";
    out.manopt.status = "manopt_unavailable";
    return;
end

[smooth_val, true_abs_val, coeff, info] = l12_manopt_sphere(Y, w_abs, opts);
out.manopt.status = info.status;
out.manopt.value = smooth_val;
out.manopt.smooth_value = smooth_val;
out.manopt.true_abs_value = true_abs_val;
out.manopt.info = info;

if isfinite(smooth_val)
    out.lower = smooth_val;
    out.coefficients = coeff;
    out.status = "smooth_manopt_success";
else
    out.status = "smooth_manopt_failed";
end

end

function tf = l12_manopt_available(solver)
tf = exist('spherefactory', 'file') == 2;
switch lower(string(solver))
    case "trustregions"
        tf = tf && exist('trustregions', 'file') == 2;
    otherwise
        tf = tf && exist('conjugategradient', 'file') == 2;
end
end

function [best_smooth, best_abs, best_a, info_out] = l12_manopt_sphere(Y, w_abs, opts)
dim = size(Y, 1);
problem.M = spherefactory(dim);
eps_smooth = opts.SmoothingEpsilon;
problem.cost = @(a) -sum(w_abs .* sqrt((Y' * a).^2 + eps_smooth^2));
problem.egrad = @(a) -(Y * (w_abs .* ((Y' * a) ./ sqrt((Y' * a).^2 + eps_smooth^2))));

options.maxiter = opts.MaxIter;
if opts.Quiet
    options.verbosity = 0;
end

starts = l12_manopt_starts(dim, opts.NumStarts);
best_smooth = -Inf;
best_abs = NaN;
best_a = [];
solver_status = strings(size(starts, 2), 1);
smooth_values = NaN(size(starts, 2), 1);
true_abs_values = NaN(size(starts, 2), 1);

for k = 1:size(starts, 2)
    try
        switch lower(string(opts.ManoptSolver))
            case "trustregions"
                [a, ~, run_info] = trustregions(problem, starts(:, k), options);
            otherwise
                [a, ~, run_info] = conjugategradient(problem, starts(:, k), options);
        end
        smooth_val = sum(w_abs .* sqrt((Y' * a).^2 + eps_smooth^2));
        abs_val = sum(w_abs .* abs(Y' * a));
        smooth_values(k) = smooth_val;
        true_abs_values(k) = abs_val;
        solver_status(k) = "success";
        if smooth_val > best_smooth
            best_smooth = smooth_val;
            best_abs = abs_val;
            best_a = a;
        end
    catch ME
        solver_status(k) = "failed: " + string(ME.identifier);
        run_info = [];
    end
end

if ~isfinite(best_smooth)
    best_smooth = NaN;
    best_abs = NaN;
    best_a = [];
    status = "failed";
else
    status = "success";
end

info_out = struct();
info_out.status = status;
info_out.start_status = solver_status;
info_out.smooth_values = smooth_values;
info_out.true_abs_values = true_abs_values;
info_out.smoothing_epsilon = eps_smooth;
if exist('run_info', 'var')
    info_out.last_run_info = run_info;
end
end

function starts = l12_manopt_starts(dim, num_starts)
starts = zeros(dim, max(1, num_starts));
starts(1, 1) = 1;
rng_state = rng;
cleanup = onCleanup(@() rng(rng_state)); %#ok<NASGU>
rng(3, 'twister');
for k = 2:size(starts, 2)
    a = randn(dim, 1);
    starts(:, k) = a / norm(a);
end
end
