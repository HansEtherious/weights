function [w, out] = d_optimal(point_set_name, degrees, varargin)
%D_OPTIMAL  D-optimal weight collocation on S^2.
%
%   [w, out] = d_optimal(point_set_name, degrees, 'Name', value, ...)
%   [w, out] = d_optimal(point_set_name, degrees, w0, 'Name', value, ...)
%
%   Optional initial weights w0 may be passed as the third positional argument.
%
% Inputs
%   point_set_name : name of the point set on the sphere.
%   degrees        : scalar hi (interpreted as [0, hi]) or [lo, hi].
%
% Name-Value options
%   'tol'         : infeasible Newton residual tolerance (default 1e-12).
%   'max_iter'    : maximum infeasible Newton iterations (default 100).
%   'verbose'     : 0 silent | 1 summary | 2 iteration details (default 2).
%   'Regularizer' : 'none' (default) | 'l2' | 'vorIII'.
%   'Lambda'      : regularization coefficient (default 0).
%   'd'           : reference weights for vorIII regularization (default: point-set weights).
%
% Outputs
%   w   : N-by-1 quadrature weights.
%   out : diagnostics struct.
%
% Notes
%   Let N be the number of nodes and [lo, hi] the degree range (scalar hi means
%   lo = 0). Write Y in R^{m x N} for the real spherical-harmonic basis through
%   degree hi (m = (hi+1)^2), Y_lo for the first (lo+1)^2 rows, and
%   b_lo = [sqrt(4*pi), 0, ..., 0]^T in R^{(lo+1)^2}. With the Gram matrix
%
%       G(w) = Y diag(w) Y',
%
%   the weights solve the equality-constrained D-optimal design problem
%
%       maximize    log det G(w) - lambda R(w)
%       subject to  Y_lo w = b_lo,
%
%   where lambda >= 0 and R(w) is
%       0                    (Regularizer = 'none'),
%       ||w||_2              (Regularizer = 'l2'),
%       sum((w-d).^2 ./ d)    (Regularizer = 'vorIII').
%
%   Equivalently, w minimizes -log det G(w) + lambda R(w) under the same
%   constraint. The solver applies a log-barrier Newton iteration (infeasible_newton)
%   while enforcing Y_lo w = b_lo; G(w) must remain positive definite along the path.

p = inputParser;
p.addRequired('point_set_name', @(x) ischar(x) || isstring(x));
p.addRequired('degrees', @(z) isnumeric(z) && (isscalar(z) || numel(z) == 2) && all(z >= 0) && all(floor(z) == z));
p.addParameter('tol', 1e-12, @(z) isnumeric(z) && isscalar(z) && z > 0);
p.addParameter('max_iter', 100, @(z) isnumeric(z) && isscalar(z) && z > 0 && floor(z) == z);
p.addParameter('verbose', 2, @(z) isnumeric(z) && isscalar(z) && ismember(z, [0, 1, 2]));
p.addParameter('Regularizer', 'none', @(s) ischar(s) || isstring(s));
p.addParameter('Lambda', 0, @(z) isnumeric(z) && isscalar(z) && z >= 0);
p.addParameter('d', [], @(z) isnumeric(z) && isvector(z));
[w0, parse_args] = pop_leading_weight_vector(varargin{:});
p.parse(point_set_name, degrees, parse_args{:});
opt = p.Results;

if isscalar(opt.degrees)
    opt.degrees = [0, opt.degrees];
end

lo = opt.degrees(1);
hi = opt.degrees(2);

Y = spharm(opt.point_set_name, hi);
n = size(Y, 2);
Y_lo = spharm(opt.point_set_name, lo);
b_lo = zeros(size(Y_lo, 1), 1);
b_lo(1) = sqrt(4*pi);

reg = string(opt.Regularizer);
lambda = opt.Lambda;
d = opt.d;
valid_regs = ["none", "l2", "vorIII"];
if ~ismember(reg, valid_regs)
    error('d_optimal:UnknownRegularizer', ...
        'Unknown regularizer "%s". Use none|l2|vorIII.', reg);
end
if reg == "vorIII"
    if isempty(d)
        d = load_point_set(opt.point_set_name);
    end
    d = d(:);
    if numel(d) ~= n
        error('d_optimal:InvalidReferenceWeights', ...
            'Reference weights d must be a vector of length %d.', n);
    end
    if any(d <= 0)
        error('d_optimal:InvalidReferenceWeights', ...
            'Reference weights d must be positive for vorIII regularization.');
    end
else
    d = [];
end

oracle = @(x) regularized_barrier(x, Y, reg, lambda, d);

if isempty(w0)
    w0 = ones(n, 1) * (4*pi / n);
end
[w, ~, out] = infeasible_newton(oracle, Y_lo, b_lo, w0, [], ...
    struct('tol', opt.tol, 'max_iter', opt.max_iter, 'verbose', opt.verbose, ...
    'alpha', 1e-3, 'beta', 0.75));

if out.exit_flag == 2
    out.status = 'converged_approx';
end

G = Y .* w' * Y';
out.degrees = opt.degrees;
out.regularizer = char(reg);
out.lambda = lambda;
out.min_eig = eigs(G, 1, 'smallestabs');
out.max_eig = eigs(G, 1);
out.eta = max(abs(1 - out.min_eig), abs(1 - out.max_eig));
end

function [g, H] = regularized_barrier(x, Y, reg, lambda, d)
G = Y .* x' * Y';
G = (G + G') / 2;
[g, H] = barrier(G, Y);
if isempty(g) || isempty(H)
    g = [];
    H = [];
    return;
end

[g_reg, H_reg] = regularizer_grad_hess(x, reg, lambda, d);
g = g + g_reg;
H = H + H_reg;
end
