function [w, out] = recovery(point_set_name, degree, varargin) %#ok<*STOUT>
%RECOVERY  Recovery-based weight collocation on S^2.
%
%   [w, out] = recovery(point_set_name, degree, 'Name', value, ...)
%
% Inputs
%   point_set_name : name of the point set on the sphere.
%   degree         : desired algebraic degree of exactness.
%
% Name-Value options
%   'Regularizer' : 'l1' (default) | 'l2' | 'linf' | 'elasticnet' | 'vorI' | 'vorII' | 'vorIII'.
%   'Alpha'       : elastic-net regularization coefficient (default 1e-1).
%   'd'           : reference weights (default: Voronoi weights).
%   'Nonnegative' : enforce w >= 0 (default false).
%   'Quiet'       : CVX quiet mode (default false).
%   'Solver'      : CVX solver string, e.g. 'mosek' (default '').
%
% Outputs
%   w   : N-by-1 quadrature weights.
%   out : diagnostics struct.
%
% Notes
%   Let Y_n in R^{(n+1)^2 x N} be the real spherical-harmonic basis up to degree n
%   and b = [sqrt(4*pi), 0, ...]^T. The weights solve
%
%       minimize    R(w)
%       subject to  Y_n w = b,
%                   w >= 0   (optional),
%
%   where R(w) is the chosen regularizer: ||w||_1, ||w||_2, ||w||_inf,
%   ||w||_1 + (alpha/2)||w||_2^2 (elastic net), ||w ./ d||_inf (vorI),
%   ||w - d||_1 (vorII), or sum((w-d).^2 ./ d) (vorIII).

p = inputParser;
p.addRequired('point_set_name', @(s) ischar(s) || isstring(s));
p.addRequired('degree', @(z) isnumeric(z) && isscalar(z) && z >= 0 && floor(z) == z);
p.addParameter('Regularizer', 'l1', @(s) ischar(s) || isstring(s));
p.addParameter('Alpha', 1e-1, @(z) isnumeric(z) && isscalar(z) && z >= 0);
p.addParameter('d', [], @(z) isnumeric(z) && isvector(z));
p.addParameter('Nonnegative', false, @(z) islogical(z) && isscalar(z));
p.addParameter('Quiet', false, @(z) islogical(z) && isscalar(z));
p.addParameter('Solver', '', @(s) ischar(s) || isstring(s));
p.parse(point_set_name, degree, varargin{:});
opt = p.Results;

reg = string(opt.Regularizer);
alpha = opt.Alpha;
nonneg = opt.Nonnegative;
d = opt.d;

% Build exactness system Yw = b
Y = spharm(opt.point_set_name, opt.degree);
[m, n] = size(Y);
b = zeros(m, 1); b(1) = sqrt(4*pi);
if reg == "vorI" || reg == "vorII" || reg == "vorIII"
    if isempty(d)
        d = load_point_set(opt.point_set_name);
    end
end

% Solve convex program with CVX
try
    cvx_begin
        if opt.Quiet, cvx_quiet(true); end
        if strlength(string(opt.Solver)) > 0
            setup_cvx_solver(char(opt.Solver));
        end
        variable w(n)

        switch reg
            case "l1"
                minimize(norm(w,1)) %#ok<*NODEF>
            case "l2"
                minimize(norm(w,2))
            case "linf"
                minimize(norm(w,inf))
            case "elasticnet"
                minimize(norm(w,1) + 0.5*alpha*sum_square(w))
            case "vorI"
                minimize(norm(w ./ d, inf))
            case "vorII"
                minimize(norm(w - d, 1))
            case "vorIII"
                minimize(sum_square((w - d) ./ sqrt(d)))
            otherwise
                error('recovery:UnknownRegularizer', ...
                    'Unknown regularizer "%s". Use l1|l2|linf|elasticnet|vorI|vorII|vorIII.', reg);
        end

        subject to
            Y * w == b %#ok<VUNUS,NOPRT>
            if nonneg
                w >= 0 %#ok<NOPRT>
            end
    cvx_end
catch ME
    error('recovery:CVXError', ...
        'CVX failed. Ensure CVX is installed and on path. Details: %s', ME.message);
end

% Diagnostics
out = struct();
out.status = cvx_status;
out.optval = cvx_optval;
out.degree = degree;
out.regularizer = char(reg);
out.alpha = alpha;
out.is_positive = all(w>=0);
out.n = n;
out.m = size(Y,1);
out.res = norm(Y*w - b, inf);
out.l1 = norm(w,1);
out.l2 = norm(w,2);
out.linf = norm(w,inf);
end