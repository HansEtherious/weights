function b = legendre_sum(x, t, c)
%LEGENDRE_SUM  Clenshaw sum of Legendre polynomials up to degree t.
%
%   b = legendre_sum(x, t)
%   b = legendre_sum(x, t, c)
%
%   Evaluates f(x) = sum_{k=0}^t c_k P_k(x) using Clenshaw summation.
%   Coefficients default to ones when c is omitted.
%
% Inputs
%   x : evaluation points in [-1, 1] (scalar, vector, or array)
%   t : maximum Legendre degree
%   c : optional coefficient vector of length t+1 (default: ones)
%
% Outputs
%   b : Legendre sum at x, same size as x
%
% Notes
%   Clenshaw, C. W. (1955). Math. Comp. 9(51), 118-120.
%   Press et al., Numerical Recipes 3rd ed., Section 5.4.2.

if nargin < 3
    c = ones(t + 1, 1);
end

if ~isreal(x) || ischar(x) || max(abs(x(:))) > 1 + 1e-12
    error('legendre_sum:InvalidInput', ...
        'Input must be a real array with values in [-1, 1].');
end

if numel(c) ~= t + 1
    error('legendre_sum:CoefficientMismatch', ...
        'Number of coefficients and degree mismatch.');
end

sizex = size(x);
x = x(:);

bb = zeros(size(x));
b = c(t + 1) * ones(size(x));

for n = t-1:-1:0
    bb = (2*n+1) / (n+1) .* x .* b - (n+1) / (n+2) .* bb + c(n+1);
    [b, bb] = swap(b, bb);
end

b = reshape(b, sizex);

    function [y, x] = swap(x, y)
    end
end
