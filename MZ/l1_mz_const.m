function out = l1_mz_const(w, point_set_name, m, varargin)
%L1_MZ_CONST  Smooth Manopt estimate for the one-sided L^1 MZ constant.
%
%   out = l1_mz_const(w, point_set_name, m, 'Name', value, ...)
%
%   Replaces |x| by sqrt(x^2 + epsilon^2) in both the discrete numerator
%   and dense-reference L^1 denominator, then maximizes the smoothed ratio
%   over the coefficient sphere.
%
% Inputs
%   w              : N-by-1 quadrature weights.
%   point_set_name : name of the point set on the sphere.
%   m              : spherical-harmonic degree.
%
% Name-Value options
%   'ReferencePointCount' : dense reference grid size (default: auto).
%   'MaxIter'             : maximum Manopt iterations per start (default 80).
%   'NumStarts'           : number of random restarts (default 8).
%   'SmoothingEpsilon'    : smoothing parameter epsilon (default 1e-6).
%   'ManoptSolver'        : 'conjugategradient' (default) | 'trustregions'.
%   'Quiet'               : suppress Manopt output (default true).
%
% Outputs
%   out : struct with fields lower, true_abs_ratio, status, manopt, coefficients, etc.

p = inputParser;
p.FunctionName = 'l1_mz_const';
addParameter(p, 'ReferencePointCount', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'MaxIter', 80, @(x) isscalar(x) && x >= 1);
addParameter(p, 'NumStarts', 8, @(x) isscalar(x) && x >= 1);
addParameter(p, 'SmoothingEpsilon', 1e-6, @(x) isscalar(x) && x > 0);
addParameter(p, 'ManoptSolver', 'conjugategradient', @(x) any(strcmpi(string(x), ["trustregions", "conjugategradient"])));
addParameter(p, 'Quiet', true, @(x) islogical(x) && isscalar(x));
parse(p, varargin{:});
opts = p.Results;

w_abs = abs(w(:));
Yz = spharm(point_set_name, m);
[Yx, lambda, ref_info] = l1_smooth_reference_basis(m, opts.ReferencePointCount);

out = struct();
out.degree = m;
out.num_nodes = numel(w_abs);
out.dim = size(Yz, 1);
out.reference = ref_info;
out.options = opts;
out.lower = NaN;
out.true_abs_ratio = NaN;
out.status = "not_run";
out.method = "smooth_manopt";
out.coefficients = [];
out.manopt = struct('available', l1_smooth_manopt_available(opts.ManoptSolver), ...
    'status', "not_run", 'solver', string(opts.ManoptSolver), ...
    'value', NaN, 'smooth_value', NaN, 'true_abs_ratio', NaN);

if ~out.manopt.available
    out.status = "manopt_unavailable";
    out.manopt.status = "manopt_unavailable";
    return;
end

[best_smooth, best_abs, best_a, info] = l1_smooth_manopt_ratio(Yz, Yx, lambda, w_abs, opts);
out.manopt.status = info.status;
out.manopt.value = best_smooth;
out.manopt.smooth_value = best_smooth;
out.manopt.true_abs_ratio = best_abs;
out.manopt.info = info;

if isfinite(best_smooth)
    out.lower = best_smooth;
    out.true_abs_ratio = best_abs;
    out.coefficients = best_a;
    out.status = "smooth_manopt_success";
else
    out.status = "smooth_manopt_failed";
end

end

function [Yx, lambda, info] = l1_smooth_reference_basis(m, target_count)
if isempty(target_count)
    target_count = max(300, 8 * (m + 1)^2);
end
[x, y, z, lambda] = reference_lebedev_quadrature(target_count);
theta = acos(max(-1, min(1, z(:))));
phi = atan2(y(:), x(:));
phi(phi < 0) = phi(phi < 0) + 2 * pi;
Yx = spharm(theta, phi, m);
lambda = lambda(:);

info = struct();
info.type = "lebedev";
info.requested_points = target_count;
info.num_points = numel(lambda);
info.weight_sum = sum(lambda);
end

function tf = l1_smooth_manopt_available(solver)
tf = exist('spherefactory', 'file') == 2;
switch lower(string(solver))
    case "trustregions"
        tf = tf && exist('trustregions', 'file') == 2;
    otherwise
        tf = tf && exist('conjugategradient', 'file') == 2;
end
end

function [best_smooth, best_abs, best_a, info_out] = l1_smooth_manopt_ratio(Yz, Yx, lambda, w_abs, opts)
dim = size(Yz, 1);
eps_smooth = opts.SmoothingEpsilon;
problem.M = spherefactory(dim);
problem.cost = @(a) -l1_smooth_ratio_value(a, Yz, Yx, lambda, w_abs, eps_smooth);
problem.egrad = @(a) -l1_smooth_ratio_grad(a, Yz, Yx, lambda, w_abs, eps_smooth);

options.maxiter = opts.MaxIter;
if opts.Quiet
    options.verbosity = 0;
end

starts = l1_smooth_starts(dim, opts.NumStarts);
best_smooth = -Inf;
best_abs = NaN;
best_a = [];
start_status = strings(size(starts, 2), 1);
smooth_values = NaN(size(starts, 2), 1);
abs_values = NaN(size(starts, 2), 1);

for k = 1:size(starts, 2)
    try
        switch lower(string(opts.ManoptSolver))
            case "trustregions"
                [a, ~, run_info] = trustregions(problem, starts(:, k), options);
            otherwise
                [a, ~, run_info] = conjugategradient(problem, starts(:, k), options);
        end
        smooth_val = l1_smooth_ratio_value(a, Yz, Yx, lambda, w_abs, eps_smooth);
        abs_val = l1_true_abs_ratio(a, Yz, Yx, lambda, w_abs);
        start_status(k) = "success";
        smooth_values(k) = smooth_val;
        abs_values(k) = abs_val;
        if smooth_val > best_smooth
            best_smooth = smooth_val;
            best_abs = abs_val;
            best_a = a;
        end
    catch ME
        start_status(k) = "failed: " + string(ME.identifier);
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
info_out.start_status = start_status;
info_out.smooth_values = smooth_values;
info_out.true_abs_values = abs_values;
info_out.smoothing_epsilon = eps_smooth;
if exist('run_info', 'var')
    info_out.last_run_info = run_info;
end
end

function val = l1_smooth_ratio_value(a, Yz, Yx, lambda, w_abs, eps_smooth)
yz = Yz' * a;
yx = Yx' * a;
num = sum(w_abs .* sqrt(yz.^2 + eps_smooth^2));
den = sum(lambda .* sqrt(yx.^2 + eps_smooth^2));
val = num / den;
end

function grad = l1_smooth_ratio_grad(a, Yz, Yx, lambda, w_abs, eps_smooth)
yz = Yz' * a;
yx = Yx' * a;
sz = sqrt(yz.^2 + eps_smooth^2);
sx = sqrt(yx.^2 + eps_smooth^2);
num = sum(w_abs .* sz);
den = sum(lambda .* sx);
grad_num = Yz * (w_abs .* (yz ./ sz));
grad_den = Yx * (lambda .* (yx ./ sx));
grad = (grad_num * den - num * grad_den) / (den^2);
end

function val = l1_true_abs_ratio(a, Yz, Yx, lambda, w_abs)
den = sum(lambda .* abs(Yx' * a));
if den <= eps
    val = NaN;
else
    val = sum(w_abs .* abs(Yz' * a)) / den;
end
end

function starts = l1_smooth_starts(dim, num_starts)
starts = zeros(dim, max(1, num_starts));
starts(1, 1) = 1;
rng_state = rng;
cleanup = onCleanup(@() rng(rng_state)); %#ok<NASGU>
rng(4, 'twister');
for k = 2:size(starts, 2)
    a = randn(dim, 1);
    starts(:, k) = a / norm(a);
end
end
