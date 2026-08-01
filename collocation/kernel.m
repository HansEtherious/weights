function [w, out] = kernel(point_set_name, varargin) %#ok<STOUT>
%KERNEL  Kernel-based weight collocation on S^2.
%
%   [w, out] = kernel(point_set_name, 'Name', value, ...)
%
% Inputs
%   point_set_name : name of the point set on the sphere.
%
% Name-Value options
%   'Kernel'      : 'cf' (default) | 'wahba' | 'gd' | 'legendre'.
%   'Degree'      : desired algebraic degree of exactness (default 0).
%   's'           : Sobolev exponent for 'gd', must satisfy 1 < s < 2 (default 1.5).
%   'L'           : maximum Legendre degree for 'legendre' kernel (default 0).
%   'Nonnegative' : enforce w >= 0 (default false).
%   'Quiet'       : CVX quiet mode (default false).
%   'Solver'      : CVX solver string, e.g. 'mosek' (default '').
%
% Outputs
%   w   : N-by-1 quadrature weights.
%   out : diagnostics struct.
%
% Notes
%   Let Y_n and b be as in recovery, and let K in R^{N x N} be the chosen
%   reproducing-kernel matrix on the nodes (cf, Wahba, gd, or Legendre kernel).
%   The weights solve
%
%       minimize    w' K w
%       subject to  Y_n w = b,
%                   w >= 0   (optional).

p = inputParser;
p.addRequired('point_set_name', @(x) ischar(x) || isstring(x));
p.addParameter('Kernel', 'cf', @(x) ischar(x) || isstring(x));
p.addParameter('Degree', 0, @(z) isnumeric(z) && isscalar(z) && z >= 0 && floor(z) == z);
p.addParameter('s', 1.5, @(z) isnumeric(z) && isscalar(z));
p.addParameter('L', 0, @(z) isnumeric(z) && isscalar(z));
p.addParameter('Nonnegative', false, @(z) islogical(z) && isscalar(z));
p.addParameter('Quiet', false, @(z) islogical(z) && isscalar(z));
p.addParameter('Solver', '', @(x) ischar(x) || isstring(x));
p.parse(point_set_name, varargin{:});
opt = p.Results;

deg = opt.Degree;
ker = lower(string(opt.Kernel));
nonneg = opt.Nonnegative;
s = opt.s;
L = opt.L;

if ker ~= "cf" && ker ~= "wahba" && ker ~= "gd" && ker ~= "legendre"
	error('kernel:UnknownKernel', ...
		'Unknown kernel "%s". Use cf|wahba|gd|legendre.', ker);
end
if ker == "gd" && ~(s > 1 && s < 2)
	error('kernel:InvalidS', ...
		'For kernel "gd", s must satisfy 1 < s < 2.');
end

Y = spharm(opt.point_set_name, deg);
[m, n] = size(Y);
b = zeros(m, 1);
b(1) = sqrt(4*pi);

[x, y, z] = load_point_set(opt.point_set_name);
X = [x, y, z];
D = X*X'; D(D>1) = 1; D(D<-1) = -1; % ensure numerical stability

switch ker
    case "cf"
        K = 1 - 2 * log(1 + sqrt((1-D)/2));
    case "wahba"
        W = sqrt(2-2*D);
        mask = W > 1e-15;
        W(~mask) = 1e-15;
        K = 1 - W + (1 - D) .* log(1 + 2 ./ W);
        K = K - 0.5;
    case "gd"
        K = 2^(2*s-2)/s - (2 - 2*D).^(s-1);
    case "legendre"
		K = legendre_sum(X*X', L, ((0:L)+1/2).^(1-2*s)/(2*pi));
    otherwise
        error('kernel:UnknownKernel', ...
            'Unknown kernel "%s". Use cf|wahba|gd|legendre.', ker);
end

K = (K + K') / 2; % symmetrize to mitigate numerical issues

% Solve convex program with CVX
try
	cvx_begin
		if opt.Quiet
			cvx_quiet(true);
		end
		if strlength(string(opt.Solver)) > 0
			setup_cvx_solver(char(opt.Solver));
		end
		variable w(n)
        minimize ( quad_form(w, K) ) %#ok<NODEF>
		subject to
            Y * w == b %#ok<VUNUS,NOPRT>
			if nonneg
				w >= 0 %#ok<NOPRT>
			end
	cvx_end
catch ME
	error('kernel:CVXError', ...
		'CVX failed. Ensure CVX is installed and on path. Details: %s', ME.message);
end

out = struct();
out.status = cvx_status;
out.optval = cvx_optval;
out.degree = deg;
out.kernel = char(ker);
out.s = s;
out.is_positive = all(w >= 0);
out.n = n;
out.m = m;
out.res = norm(Y*w - b, inf);
out.l1 = norm(w,1);
out.l2 = norm(w,2);
out.linf = norm(w,inf);
end
