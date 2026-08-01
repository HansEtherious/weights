function [w, out] = spectral(point_set_name, degrees, varargin)
%SPECTRAL  Spectral weight collocation on S^2.
%
%   [w, out] = spectral(point_set_name, degrees, 'Name', value, ...)
%   [w, out] = spectral(point_set_name, degrees, w0, 'Name', value, ...)
%
%   Optional initial weights w0 may be passed as the third positional argument.
%
% Inputs
%   point_set_name : name of the point set on the sphere.
%   degrees        : scalar hi (interpreted as [0, hi]) or [lo, hi].
%
% Name-Value options
%   'gamma'          : fixed-reduction parameter (default 100).
%   'tol_inner'      : inner Newton residual tolerance (default 1e-5).
%   'tol_outer'      : outer duality-gap tolerance (default 1e-5).
%   'max_iter_inner' : maximum inner Newton iterations (default 30).
%   'max_iter_outer' : maximum outer barrier iterations (default 200).
%   'mu0'            : initial barrier parameter (default 1).
%   'newton_alpha'   : Armijo parameter for inner Newton (default 1e-2).
%   'newton_beta'    : backtracking shrink factor (default 0.5).
%   'verbose'        : 0 silent | 1 summary | 2 iteration details (default 2).
%   'Regularizer'    : 'none' (default) | 'l2' | 'vorIII'.
%   'Lambda'         : regularization coefficient (default 0).
%   'd'              : reference weights for vorIII regularization (default: point-set weights).
%
% Outputs
%   w   : N-by-1 quadrature weights.
%   out : diagnostics struct.
%
% Notes
%   With G(w) = Y diag(w) Y', S1 = G + (t-1)I, S2 = (t+1)I - G, and low-degree
%   exactness Y_lo w = b_lo, the method follows a fixed-reduction path on
%
%       minimize    mu (t + lambda R(w)) - log det(S1) - log det(S2)
%       subject to  Y_lo w = b_lo,
%
%   decreasing mu until the duality gap 2m/mu falls below tol_outer. Here m is
%   the harmonic dimension and R(w) is optional l2 or vorIII regularization.

p = inputParser;
p.addRequired('point_set_name', @(x) ischar(x) || isstring(x));
p.addRequired('degrees', @(z) isnumeric(z) && (isscalar(z) || numel(z) == 2) && all(z >= 0) && all(floor(z) == z));
p.addParameter('gamma', 100, @(z) isnumeric(z) && isscalar(z) && z > 0);
p.addParameter('tol_inner', 1e-5, @(z) isnumeric(z) && isscalar(z) && z > 0);
p.addParameter('tol_outer', 1e-5, @(z) isnumeric(z) && isscalar(z) && z > 0);
p.addParameter('max_iter_inner', 30, @(z) isnumeric(z) && isscalar(z) && z > 0 && floor(z) == z);
p.addParameter('max_iter_outer', 200, @(z) isnumeric(z) && isscalar(z) && z > 0 && floor(z) == z);
p.addParameter('mu0', 1.0, @(z) isnumeric(z) && isscalar(z) && z > 0);
p.addParameter('newton_alpha', 1e-2, @(z) isnumeric(z) && isscalar(z) && z > 0 && z < 1);
p.addParameter('newton_beta', 0.5, @(z) isnumeric(z) && isscalar(z) && z > 0 && z < 1);
p.addParameter('verbose', 2, @(z) isnumeric(z) && isscalar(z) && ismember(z, [0, 1, 2]));
p.addParameter('Regularizer', 'none', @(s) ischar(s) || isstring(s));
p.addParameter('Lambda', 0, @(z) isnumeric(z) && isscalar(z) && z >= 0);
p.addParameter('d', [], @(z) isnumeric(z) && isvector(z));
[w0, parse_args] = pop_leading_weight_vector(varargin{:});
p.parse(point_set_name, degrees, parse_args{:});
opt = p.Results;

reg = string(opt.Regularizer);
lambda = opt.Lambda;
d = opt.d;
valid_regs = ["none", "l2", "vorIII"];
if ~ismember(reg, valid_regs)
    error('spectral:UnknownRegularizer', ...
        'Unknown regularizer "%s". Use none|l2|vorIII.', reg);
end

t_start = tic;

if isscalar(opt.degrees)
    opt.degrees = [0, opt.degrees];
end

lo = opt.degrees(1);
hi = opt.degrees(2);

Y = spharm(opt.point_set_name, hi);
[m, n] = size(Y);

Y_lo = spharm(opt.point_set_name, lo);
m_eq = size(Y_lo, 1);
A = [Y_lo, zeros(m_eq, 1)];
b = zeros(m_eq, 1);
b(1) = sqrt(4*pi);

if reg == "vorIII"
    if isempty(d)
        d = load_point_set(opt.point_set_name);
    end
    d = d(:);
    if numel(d) ~= n
        error('spectral:InvalidReferenceWeights', ...
            'Reference weights d must be a vector of length %d.', n);
    end
    if any(d <= 0)
        error('spectral:InvalidReferenceWeights', ...
            'Reference weights d must be positive for vorIII regularization.');
    end
else
    d = [];
end

if isempty(w0)
    w = (4*pi / n) * ones(n, 1);
else
    w = w0;
end
G = (Y .* w') * Y';
G = (G + G') / 2;
t = max(1e-2, 1.2 * norm(eye(m) - G, 2));
x = [w; t];
nu = zeros(m_eq, 1);

alpha = solve_alpha(m, opt.gamma);
mu = opt.mu0;

newton_opts = struct();
newton_opts.tol = opt.tol_inner;
newton_opts.max_iter = opt.max_iter_inner;
newton_opts.alpha = opt.newton_alpha;
newton_opts.beta = opt.newton_beta;
newton_opts.verbose = 0;

outer_iter = 0;
inner = cell(opt.max_iter_outer, 1);
gap = Inf;
r_norm = NaN;
r_pri_norm = NaN;
r_dual_norm = NaN;

status = 'max_iter_outer';
comment = 'Max outer iterations reached.';
sep_eq   = '===============================================================';
sep_dash = '---------------------------------------------------------------';
sep_tbl  = '-------+-------------+-------------+-------------+-------------+-------------+-------------+----------';

if opt.verbose > 0
    fprintf('\n%s\n', sep_eq);
    fprintf('                FIXED REDUCTION PATH-FOLLOWING METHOD          \n');
    fprintf('%s\n', sep_eq);
    fprintf('  Problem Summary:\n');
    fprintf('    Variables     : %d (w) + 1 (t)\n', n);
    fprintf('    Constraints   : %d\n', m_eq);
    fprintf('    Point set     : %s\n', string(opt.point_set_name));
    fprintf('    Degrees       : [%d, %d]\n', lo, hi);
    fprintf('  Parameters:\n');
    fprintf('    mu0           : %.3e\n', mu);
    fprintf('    alpha         : %.6f\n', alpha);
    fprintf('    Outer Tol     : %.1e\n', opt.tol_outer);
    fprintf('    Inner Tol     : %.1e\n', opt.tol_inner);
    fprintf('    Max Outer Iter: %d\n', opt.max_iter_outer);
    fprintf('    Max Inner Iter: %d\n', opt.max_iter_inner);
    fprintf('    Regularizer   : %s\n', char(reg));
    fprintf('    Lambda        : %.3e\n', lambda);
    fprintf('%s\n', sep_dash);
    if opt.verbose == 2
        fprintf(' %-5s | %-11s | %-11s | %-11s | %-11s | %-11s | %-11s | %-8s\n', ...
            'Iter', 'μ', 't', '2m/μ', '||r||_2', '||r_pri||_2', '||r_dual||_2', 'innerIts');
        fprintf('%s\n', sep_tbl);
    end
end

for k = 1:opt.max_iter_outer
    outer_iter = k;

    oracle = @(xk) barrier_objective_oracle(xk, mu, Y, reg, lambda, d);
    [x, nu, inner_info] = infeasible_newton(oracle, A, b, x, nu, newton_opts);
    inner{k} = inner_info.iterations;

    t = x(n+1);
    gap = 2 * m / mu;
    if isempty(inner_info.r_norm)
        r_norm = NaN;
    else
        r_norm = inner_info.r_norm(end);
    end
    r_pri_norm = inner_info.r_pri_norm;
    r_dual_norm = inner_info.r_dual_norm;

    if opt.verbose == 2
        fprintf(' %5d | %11.3e | %11.3e | %11.3e | %11.3e | %11.3e | %11.3e | %8d\n', ...
            k, mu, t, gap, r_norm, r_pri_norm, r_dual_norm, inner{k});
    end

    if ismember(inner_info.exit_flag, [-1, -3])
        if inner_info.exit_flag == -3
            status = 'inner_hessian_not_pd';
            comment = 'The algorithm stopped because the inner Hessian was not positive definite.';
        else
            status = 'inner_newton_stagnated';
            comment = 'The algorithm stopped because inner Newton line search failed.';
        end
        break;
    end

    if gap <= opt.tol_outer
        status = 'converged';
        comment = 'The algorithm converged.';
        break;
    end

    if ismember(inner_info.exit_flag, [1, 2])
        mu = alpha * mu;
    end
end

w = x(1:n);
G = (Y .* w') * Y';
G = (G + G') / 2;
e = eig(G);

out.status = status;
out.point_set_name = char(opt.point_set_name);
out.degrees = opt.degrees;
out.regularizer = char(reg);
out.lambda = lambda;
out.w = w;
out.iterations_outer = outer_iter;
out.mu = mu;
out.gap = gap;
out.r_norm = r_norm;
out.r_pri_norm = r_pri_norm;
out.r_dual_norm = r_dual_norm;
out.inner = inner(1:outer_iter);
out.min_eig = min(e);
out.max_eig = max(e);
out.eta = max(abs(1 - out.min_eig), abs(1 - out.max_eig));
out.res_eq = norm(Y_lo * w - b, inf);
out.cpu_time = toc(t_start);

if opt.verbose > 0
    if opt.verbose == 2
        fprintf('%s\n', sep_tbl);
    end
    fprintf('  >> %s\n', comment);
    fprintf('  >> CPU Time: %.4f s\n', out.cpu_time);
    fprintf('%s\n', sep_eq);
end
end

function alpha = solve_alpha(m, gamma)
alpha = 2.0;
for k = 1:100
    f = 2*m * (alpha - 1 - log(alpha)) - gamma;
    df = 2*m * (1 - 1 / alpha);
    step = f / df;
    alpha_new = alpha - step;
    if alpha_new <= 1
        alpha_new = 0.5 * (alpha + 1);
    end
    if abs(alpha_new - alpha) < 1e-14
        alpha = alpha_new;
        return;
    end
    alpha = alpha_new;
end
end

function [g, H] = barrier_objective_oracle(x, mu, Y, reg, lambda, d)
% Barrier oracle for min mu*(t + lambda*R(w)) - logdet(S1) - logdet(S2).
m = size(Y, 1);
n = size(Y, 2);

w = x(1:n);
t = x(n+1);

G = (Y .* w') * Y';
G = (G + G') / 2;

S1 = G + (t - 1) * eye(m);
S2 = (t + 1) * eye(m) - G;

[g1, H1, tr_invS1, tr_invS1_sq, V1] = barrier(S1, Y);
[g2, H2, tr_invS2, tr_invS2_sq, V2] = barrier(S2, Y);
if isempty(g1) || isempty(g2)
    g = [];
    H = [];
    return;
end

[g_reg, H_reg] = regularizer_grad_hess(w, reg, lambda, d);
grad_w = g1 - g2 + mu * g_reg;
grad_t = mu - tr_invS1 - tr_invS2;
g = [grad_w; grad_t];

H_ww = H1 + H2 + mu * H_reg;
H_tt = tr_invS1_sq + tr_invS2_sq;
H_wt = sum(V1.^2, 1)' - sum(V2.^2, 1)';
H = [H_ww, H_wt; H_wt', H_tt];
end
