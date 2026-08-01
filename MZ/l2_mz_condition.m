function c = l2_mz_condition(w, point_set_name, degree, varargin)
%L2_MZ_CONDITION  L2 MZ condition constant.
%
%   c = l2_mz_condition(w, point_set_name, degree)
%   c = l2_mz_condition(..., 'Basis', Y)
%
%   Paper naming (L2 MZ condition):
%   G = Y_n diag(|w|) Y_n', c = lambda_max(G).
%   The lower eigenvalue of G is discarded.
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
%   c : lambda_max(G), L2 MZ condition constant.

p = inputParser;
p.FunctionName = 'l2_mz_condition';
addParameter(p, 'Basis', [], @(x) isempty(x) || isnumeric(x));
parse(p, varargin{:});
opts = p.Results;

w = w(:);
if isempty(opts.Basis)
    Y = spharm(point_set_name, degree);
else
    Y = opts.Basis;
end

G_abs = (Y .* abs(w)') * Y';
G_abs = (G_abs + G_abs') / 2;
c = max(eig(G_abs));

end
