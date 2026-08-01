function [w, out] = bandlimited(point_set_name, degrees, varargin) %#ok<STOUT>
%BANDLIMITED  Bandlimited weight collocation on S^2.
%
%   [w, out] = bandlimited(point_set_name, degrees, 'Name', value, ...)
%
%   Minimizes a Sobolev-weighted high-degree residual subject to low-degree
%   exactness constraints, with optional regularization on the weights.
%
% Inputs
%   point_set_name : name of the point set on the sphere.
%   degrees        : two-element vector [lo, hi] with 0 <= lo < hi (integers).
%
% Name-Value options
%   'p'           : norm on the high-degree residual, Inf | 2 | 1 (default 2).
%   's'           : Sobolev exponent for the spectral weight (default 1.5).
%   'Lambda'      : regularization coefficient (default 1e-2).
%   'Regularizer' : 'l2' (default) | 'l1' | 'linf' | 'elasticnet' | 'vorI' | 'vorII'.
%   'Alpha'       : elastic-net coefficient (default 1e-1).
%   'd'           : reference weights for vorI/vorII (default: point-set weights).
%   'Nonnegative' : enforce w >= 0 (default false).
%   'Quiet'       : CVX quiet mode (default false).
%   'Solver'      : CVX solver string, e.g. 'mosek' (default '').
%
% Outputs
%   w   : N-by-1 quadrature weights.
%   out : diagnostics struct (status, residuals, norms, etc.).
%
% Notes
%   Partition Y = [Y_lo; Y_hi] with Y_lo the basis through degree lo and Y_hi
%   the remaining rows through degree hi. With b_lo = [sqrt(4*pi), 0, ...]^T and
%   Sobolev weights Gamma on the high-degree rows, the weights solve
%
%       minimize    ||Gamma (Y_hi w)||_p + lambda R(w)
%       subject to  Y_lo w = b_lo,
%                   w >= 0   (optional),
%
%   where R(w) is l1, l2, linf, elastic-net, vorI, or vorII regularization.

p = inputParser;
p.addRequired('point_set_name', @(x) ischar(x) || isstring(x));
p.addRequired('degrees', @(z) isnumeric(z) && numel(z) == 2 && all(z >= 0) && all(floor(z) == z));
p.addParameter('p', 2, @(z) isnumeric(z) && isscalar(z) && (z == Inf || z == 2 || z == 1));
p.addParameter('s', 1.5, @(z) isnumeric(z) && isscalar(z));
p.addParameter('Lambda', 1e-2, @(z) isnumeric(z) && isscalar(z) && z >= 0);
p.addParameter('Regularizer', 'l2', @(x) ischar(x) || isstring(x));
p.addParameter('Alpha', 1e-1, @(z) isnumeric(z) && isscalar(z) && z >= 0);
p.addParameter('d', [], @(z) isnumeric(z) && isvector(z));
p.addParameter('Nonnegative', false, @(z) islogical(z) && isscalar(z));
p.addParameter('Quiet', false, @(z) islogical(z) && isscalar(z));
p.addParameter('Solver', '', @(x) ischar(x) || isstring(x));
p.parse(point_set_name, degrees, varargin{:});
opt = p.Results;

nonneg = opt.Nonnegative;
s = opt.s;
pnorm = opt.p;
lambda = opt.Lambda;
reg = string(opt.Regularizer);
alpha = opt.Alpha;
d = opt.d;

lo = degrees(1); hi = degrees(2);
if lo >= hi
    error('bandlimited:InvalidDegrees', ...
        'Degrees should be a two-element vector of nonnegative integers with the first element smaller than the second.');
end

Y = spharm(opt.point_set_name, hi); n = size(Y, 2);
Y_lo = Y(1:(lo+1)^2, :); Y_hi = Y((lo+1)^2+1:end, :);
b_lo = zeros(size(Y_lo, 1), 1); b_lo(1) = sqrt(4*pi);
Gam = sobolev_weight(lo, hi, s);

if reg == "vorI" || reg == "vorII"
    if isempty(d)
        d = load_point_set(opt.point_set_name);
    end
    d = d(:);
    if numel(d) ~= n
        error('bandlimited:InvalidReferenceWeights', ...
            'Reference weights d must be a vector of length %d.', n);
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
                minimize( norm(Gam .* (Y_hi * w), pnorm) + lambda * norm(w,1) ) %#ok<*NODEF>
            case "l2"
                minimize( norm(Gam .* (Y_hi * w), pnorm) + lambda * norm(w,2) )
            case "linf"
                minimize( norm(Gam .* (Y_hi * w), pnorm) + lambda * norm(w,inf) )
            case "elasticnet"
                minimize( norm(Gam .* (Y_hi * w), pnorm) + lambda * (norm(w,1) + 0.5*alpha*sum_square(w)) )
            case "vorI"
                minimize( norm(Gam .* (Y_hi * w), pnorm) + lambda * norm(w ./ d, inf) )
            case "vorII"
                minimize( norm(Gam .* (Y_hi * w), pnorm) + lambda * norm(w - d, 1) )
            otherwise
                error('bandlimited:UnknownRegularizer', ...
                    'Unknown regularizer "%s". Use l2|l1|linf|elasticnet|vorI|vorII.', reg);
        end
        subject to
            Y_lo*w == b_lo %#ok<VUNUS,NOPRT>
            if nonneg
                w >= 0 %#ok<NOPRT>
            end
    cvx_end
catch ME
    error('bandlimited:CVXError', ...
        'CVX failed. Ensure CVX is installed and on path. Details: %s', ME.message);
end

out = struct();
out.status = cvx_status;
out.optval = cvx_optval;
out.degrees = degrees;
out.p = pnorm;
out.s = s;
out.lambda = lambda;
out.regularizer = char(reg);
out.alpha = alpha;
out.is_positive = all(w >= 0);
out.n = n;
out.res_lo = norm(Y_lo*w - b_lo, inf);
out.l1 = norm(w,1);
out.l2 = norm(w,2);
out.linf = norm(w,inf);

end

function Gam = sobolev_weight(lo, hi, s)
    Gam = zeros((hi+1)^2 - (lo+1)^2, 1);
    idx = 1;
    for l = (lo+1):hi
        Gam(idx:idx+2*l) = (l + 0.5).^(-s);
        idx = idx + 2*l + 1;
    end
end