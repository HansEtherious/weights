function [x, nu, info] = infeasible_newton(f_oracle, A, b, x0, nu0, opts)
%INFEASIBLE_NEWTON  Infeasible-start Newton method for equality constraints.
%
%   [x, nu, info] = infeasible_newton(f_oracle, A, b, x0, nu0)
%   [x, nu, info] = infeasible_newton(f_oracle, A, b, x0, [], opts)
%   [x, nu, info] = infeasible_newton(f_oracle, A, b, [], [], opts)
%
% Inputs
%   f_oracle : function handle [g, H] = f_oracle(x); returns g=[] outside domain.
%   A, b     : equality constraints A*x = b.
%   x0       : initial primal iterate; empty uses zeros(size(A,2),1).
%   nu0      : initial dual iterate; empty uses zeros(size(A,1),1).
%   opts     : options struct (see Notes); empty applies defaults.
%
% Outputs
%   x    : final primal iterate.
%   nu   : final dual iterate.
%   info : diagnostics struct.
%
% Cases
%   info.exit_flag:
%     1  converged
%     2  stagnated_near_optimum (line search failed, ||r|| <= stagnation_tol)
%     0  max_iter
%    -1  line_search_failed
%    -2  invalid_start
%    -3  hessian_not_pd
%
% Notes
%   opts fields (all optional): tol (default 1e-12), max_iter (100), alpha (0.01),
%   beta (0.5), min_step (1e-5), max_backtrack (60), verbose (2),
%   stagnation_tol (default 10*tol).
%
% See also
%   Boyd and Vandenberghe, Convex Optimization, Section 10.3.2.

if nargin < 6
    opts = struct();
end

opts = parse_infeasible_newton_opts(opts);
validate_infeasible_newton_inputs(f_oracle, A, b, x0, nu0);

t_start = tic;
n_eq = size(A, 1);
n_vars = size(A, 2);

if isempty(x0)
    x = zeros(n_vars, 1);
else
    x = x0(:);
end
if isempty(nu0)
    nu = zeros(n_eq, 1);
else
    nu = nu0(:);
end

info = init_infeasible_newton_info(opts.max_iter);
log_infeasible_newton_header(opts, n_vars, n_eq);

[g, H] = f_oracle(x);
if isempty(g)
    info = finalize_infeasible_newton_info(info, -2, toc(t_start), NaN, ...
        'Initial point x0 is outside the domain.');
    log_infeasible_newton_footer(info, opts);
    return;
end

for k = 1:opts.max_iter
    info.iterations = k;

    [nr, nr_pri, nr_dual] = kkt_residual_norms(g, A, b, x, nu);
    info.history.r_norm(k) = nr;
    info.history.r_pri_norm(k) = nr_pri;
    info.history.r_dual_norm(k) = nr_dual;
    info.r_norm = info.history.r_norm(1:k);
    info.r_pri_norm = nr_pri;
    info.r_dual_norm = nr_dual;

    if nr <= opts.tol
        info = finalize_infeasible_newton_info(info, 1, toc(t_start), NaN, ...
            sprintf('Converged at iter %d. Final ||r||_2 = %.2e.', k, nr));
        if opts.verbose == 2
            log_infeasible_newton_iter(k, nr, nr_pri, nr_dual, NaN);
            log_infeasible_newton_table_rule();
        end
        log_infeasible_newton_footer(info, opts);
        return;
    end

    [dx, dnu, step_ok, step_msg] = newton_step_equality(H, A, g + A' * nu, A * x - b);
    if ~step_ok
        info = finalize_infeasible_newton_info(info, -3, toc(t_start), NaN, step_msg);
        if opts.verbose == 2
            log_infeasible_newton_iter(k, nr, nr_pri, nr_dual, NaN);
            log_infeasible_newton_table_rule();
        end
        log_infeasible_newton_footer(info, opts);
        return;
    end

    [step_ok, t_step, x_new, nu_new, g_new, H_new, ls_msg] = backtracking_residual_search( ...
        f_oracle, A, b, x, nu, dx, dnu, nr, opts);

    if opts.verbose == 2
        log_infeasible_newton_iter(k, nr, nr_pri, nr_dual, t_step);
    end

    if ~step_ok
        if nr <= opts.stagnation_tol
            exit_flag = 2;
            msg = sprintf(['Line search exhausted but ||r||=%.2e <= stagnation_tol ', ...
                '(%.2e); accepting iterate. %s'], nr, opts.stagnation_tol, ls_msg);
        else
            exit_flag = -1;
            msg = sprintf('Line search failed with ||r||=%.2e > stagnation_tol (%.2e). %s', ...
                nr, opts.stagnation_tol, ls_msg);
        end
        info = finalize_infeasible_newton_info(info, exit_flag, toc(t_start), t_step, msg);
        if opts.verbose == 2
            log_infeasible_newton_table_rule();
        end
        log_infeasible_newton_footer(info, opts);
        return;
    end

    x = x_new;
    nu = nu_new;
    g = g_new;
    H = H_new;
    info.step_size = t_step;
end

info = finalize_infeasible_newton_info(info, 0, toc(t_start), info.step_size, ...
    sprintf('Max iterations (%d) reached.', opts.max_iter));
if opts.verbose == 2
    log_infeasible_newton_table_rule();
end
log_infeasible_newton_footer(info, opts);
end

function opts = parse_infeasible_newton_opts(opts)
defaults = struct( ...
    'tol', 1e-12, ...
    'max_iter', 100, ...
    'alpha', 0.01, ...
    'beta', 0.5, ...
    'min_step', 1e-5, ...
    'max_backtrack', 60, ...
    'verbose', 2);

if isempty(opts)
    opts = defaults;
else
    names = fieldnames(defaults);
    for i = 1:numel(names)
        if ~isfield(opts, names{i})
            opts.(names{i}) = defaults.(names{i});
        end
    end
end

if ~isfield(opts, 'stagnation_tol') || isempty(opts.stagnation_tol)
    opts.stagnation_tol = 10 * opts.tol;
end
end

function validate_infeasible_newton_inputs(f_oracle, A, b, x0, nu0)
if ~isa(f_oracle, 'function_handle')
    error('infeasible_newton:InvalidOracle', 'F_ORACLE must be a function handle.');
end
if ~ismatrix(A) || size(A, 1) ~= numel(b)
    error('infeasible_newton:InvalidConstraints', ...
        'A must be m-by-n and b must have length m = size(A,1).');
end
if ~isempty(x0) && numel(x0) ~= size(A, 2)
    error('infeasible_newton:InvalidX0', ...
        'x0 must be empty or have length n = size(A,2).');
end
if ~isempty(nu0) && numel(nu0) ~= size(A, 1)
    error('infeasible_newton:InvalidNu0', ...
        'nu0 must be empty or have length m = size(A,1).');
end
end

function info = init_infeasible_newton_info(max_iter)
info.r_norm = [];
info.r_pri_norm = NaN;
info.r_dual_norm = NaN;
info.exit_flag = 0;
info.iterations = 0;
info.step_size = NaN;
info.status = '';
info.message = '';
info.acceptable = false;
info.history = struct( ...
    'r_norm', nan(max_iter, 1), ...
    'r_pri_norm', nan(max_iter, 1), ...
    'r_dual_norm', nan(max_iter, 1));
end

function info = finalize_infeasible_newton_info(info, exit_flag, cpu_time, step_size, message)
info.exit_flag = exit_flag;
info.cpu_time = cpu_time;
info.message = message;
if ~isnan(step_size)
    info.step_size = step_size;
end

switch exit_flag
    case 1
        info.status = 'converged';
    case 2
        info.status = 'stagnated_near_optimum';
    case 0
        info.status = 'max_iter';
    case -1
        info.status = 'line_search_failed';
    case -2
        info.status = 'invalid_start';
    case -3
        info.status = 'hessian_not_pd';
    otherwise
        info.status = 'unknown';
end

info.acceptable = ismember(exit_flag, [1, 2]);

k = info.iterations;
if k > 0
    info.history.r_norm = info.history.r_norm(1:k);
    info.history.r_pri_norm = info.history.r_pri_norm(1:k);
    info.history.r_dual_norm = info.history.r_dual_norm(1:k);
    info.r_norm = info.history.r_norm;
end
end

function [nr, nr_pri, nr_dual] = kkt_residual_norms(g, A, b, x, nu)
r_dual = g + A' * nu;
r_pri = A * x - b;
nr_dual = norm(r_dual);
nr_pri = norm(r_pri);
nr = norm([r_dual; r_pri]);
end

function [dx, dnu, ok, message] = newton_step_equality(H, A, r_dual, r_pri)
H = (H + H') / 2;
[L, p] = chol(H, 'lower');
if p > 0
    dx = [];
    dnu = [];
    ok = false;
    message = 'Hessian is not positive definite.';
    return;
end

HinvA = L' \ (L \ A');
Hinvr_dual = L' \ (L \ r_dual);

S = -A * HinvA;
[L_S, pS] = chol(-S, 'lower');
if pS > 0
    dx = [];
    dnu = [];
    ok = false;
    message = 'Schur complement is not negative definite.';
    return;
end

dnu = -L_S' \ (L_S \ (A * Hinvr_dual - r_pri));
dx = L' \ (L \ (-A' * dnu - r_dual));
ok = true;
message = '';
end

function [ok, t, x_new, nu_new, g_new, H_new, message] = backtracking_residual_search( ...
        f_oracle, A, b, x, nu, dx, dnu, nr, opts)
t = 1;
ok = false;
x_new = x;
nu_new = nu;
g_new = [];
H_new = [];
message = '';

for bt = 1:opts.max_backtrack
    x_try = x + t * dx;
    nu_try = nu + t * dnu;
    [g_try, H_try] = f_oracle(x_try);
    if isempty(g_try)
        t = opts.beta * t;
        if t < opts.min_step
            message = sprintf('Step size fell below min_step (%.1e).', opts.min_step);
            return;
        end
        continue;
    end

    [nr_try, ~, ~] = kkt_residual_norms(g_try, A, b, x_try, nu_try);
    if nr_try <= (1 - opts.alpha * t) * nr
        ok = true;
        x_new = x_try;
        nu_new = nu_try;
        g_new = g_try;
        H_new = H_try;
        return;
    end

    t = opts.beta * t;
    if t < opts.min_step
        message = sprintf('Armijo condition not met; step size fell below min_step (%.1e).', opts.min_step);
        return;
    end
end

message = sprintf('Exceeded max_backtrack (%d).', opts.max_backtrack);
end

function log_infeasible_newton_header(opts, n_vars, n_eq)
if opts.verbose <= 0
    return;
end
fprintf('\n===============================================================\n');
fprintf('                INFEASIBLE START NEWTON METHOD                 \n');
fprintf('===============================================================\n');
fprintf('  Problem Summary:\n');
fprintf('    Variables     : %d\n', n_vars);
fprintf('    Constraints   : %d\n', n_eq);
fprintf('  Parameters:\n');
fprintf('    Tolerance     : %.1e\n', opts.tol);
fprintf('    Stagnation    : %.1e\n', opts.stagnation_tol);
fprintf('    Max Iter      : %d\n', opts.max_iter);
fprintf('    Armijo (α)    : %.1e\n', opts.alpha);
fprintf('    Backtrack (β) : %.2f\n', opts.beta);
fprintf('    Min Step      : %.1e\n', opts.min_step);
fprintf('---------------------------------------------------------------\n');
if opts.verbose == 2
    fprintf(' %-5s | %-12s | %-12s | %-12s | %-8s \n', ...
        'Iter', '||r||_2', '||r_pri||_2', '||r_dual||_2', 'Step (t)');
    log_infeasible_newton_table_rule();
end
end

function log_infeasible_newton_iter(k, nr, nr_pri, nr_dual, t_step)
if isnan(t_step)
    step_str = '--';
else
    step_str = sprintf('%.1e', t_step);
end
fprintf(' %5d | %12.4e | %12.4e | %12.4e | %8s \n', ...
    k, nr, nr_pri, nr_dual, step_str);
end

function log_infeasible_newton_table_rule()
fprintf('-------+--------------+--------------+--------------+----------\n');
end

function log_infeasible_newton_footer(info, opts)
if opts.verbose <= 0
    return;
end
fprintf('  >> %s\n', info.message);
if ~isempty(info.r_norm)
    fprintf('  >> status=%s, exit_flag=%d, acceptable=%d, iter=%d, ||r||=%.2e\n', ...
        info.status, info.exit_flag, info.acceptable, info.iterations, info.r_norm(end));
else
    fprintf('  >> status=%s, exit_flag=%d, acceptable=%d, iter=%d\n', ...
        info.status, info.exit_flag, info.acceptable, info.iterations);
end
fprintf('  >> CPU Time: %.4f s\n', info.cpu_time);
fprintf('===============================================================\n');
end
