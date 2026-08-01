function [b1, b2] = legendre_sum2(x, t, c1, c2)
%LEGENDRE_SUM2  Two Legendre series at the same points.
%
%   [b1, b2] = legendre_sum2(x, t, c1, c2)
%
%   Evaluates sum_{k=0}^t c1_k P_k(x) and sum_{k=0}^t c2_k P_k(x) with shared
%   evaluation points x, using Clenshaw summation.
%
% Inputs
%   x  : evaluation points in [-1, 1]
%   t  : maximum Legendre degree
%   c1 : coefficient vector of length t+1 for the first series
%   c2 : coefficient vector of length t+1 for the second series
%
% Outputs
%   b1, b2 : Legendre sums at x (column vectors)

if ~isreal(x) || ischar(x) || max(abs(x(:))) > 1 + 1e-12
    error('legendre_sum2:InvalidInput', ...
        'Input must be a real array with values in [-1, 1].');
end
if numel(c1) ~= t + 1 || numel(c2) ~= t + 1
    error('legendre_sum2:CoefficientMismatch', ...
        'Coefficient vectors must have length t+1.');
end

sizex = size(x);
x = x(:);
n = numel(x);

bb1 = zeros(n, 1);
bb2 = zeros(n, 1);
b1 = c1(t + 1) * ones(n, 1);
b2 = c2(t + 1) * ones(n, 1);

for k = t-1:-1:0
    scale = (2*k+1) / (k+1) .* x;
    damp = (k+1) / (k+2);
    bb1 = scale .* b1 - damp .* bb1 + c1(k+1);
    bb2 = scale .* b2 - damp .* bb2 + c2(k+1);
    [b1, bb1] = swap_pair(b1, bb1);
    [b2, bb2] = swap_pair(b2, bb2);
end

b1 = reshape(b1, sizex);
b2 = reshape(b2, sizex);

end

function [a, b] = swap_pair(b, a)
end
