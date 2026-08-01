function [A, B, eta, G] = l2_mz_const(w, point_set_name, degree, varargin)
%L2_MZ_CONST  L2 MZ inequality constants.
%
%   [A, B, eta] = l2_mz_const(w, point_set_name, degree)
%   [A, B, eta, G] = l2_mz_const(...)
%   l2_mz_const(..., 'Basis', Y)
%
%   Paper naming (L2 MZ inequality):
%   G = Y_n diag(w) Y_n', A = lambda_min(G), B = lambda_max(G),
%   eta = max(|1 - A|, |1 - B|).
%
% Inputs
%   w              : N-by-1 quadrature weights.
%   point_set_name : name of the point set on the sphere.
%   degree         : spherical-harmonic degree n.
%
% Name-Value options
%   'Basis' : precomputed basis matrix Y (default: built via spharm).
%
% Outputs
%   A   : lambda_min(G), lower L2 MZ inequality constant.
%   B   : lambda_max(G), upper L2 MZ inequality constant.
%   eta : max(|1 - A|, |1 - B|).
%   G   : Gram matrix Y diag(w) Y' (optional fourth output).

p = inputParser;
p.FunctionName = 'l2_mz_const';
addParameter(p, 'Basis', [], @(x) isempty(x) || isnumeric(x));
parse(p, varargin{:});
opts = p.Results;

w = w(:);
if isempty(opts.Basis)
    Y = spharm(point_set_name, degree);
else
    Y = opts.Basis;
end

G = (Y .* w') * Y';
G = (G + G') / 2;
e = eig(G);
A = min(e);
B = max(e);
eta = max(abs(1 - A), abs(1 - B));

end
