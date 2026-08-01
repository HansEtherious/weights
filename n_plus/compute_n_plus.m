function [n_plus, w] = compute_n_plus(point_set_name)
%COMPUTE_N_PLUS  Critical degree n_+ via binary search and lsqr l2-recovery.
%
%   [n_plus, w] = compute_n_plus(point_set_name)
%
% Inputs
%   point_set_name : name of the point set on the sphere.
%
% Outputs
%   n_plus : largest n in [0, ceil(sqrt(N))-1] for which the minimum-l2
%            solution of Y_n w = b_n (via lsqr) is strictly positive with
%            ||w||_inf <= 1.
%   w      : corresponding weight vector at n_plus.

point_set_name = char(point_set_name);
[x, ~, ~] = load_point_set(point_set_name);
N = numel(x);
L_hi = max(0, ceil(sqrt(N)) - 1);
Y_hi = spharm(point_set_name, L_hi);
maxit = min(1000, max(10, 10 * N));

lo = 0;
hi = L_hi;
n_plus = NaN;
w = [];

while lo <= hi
    mid = floor((lo + hi) / 2);
    [ok, w_try] = l2plus_feasible(Y_hi, mid, maxit);
    if ok
        n_plus = mid;
        w = w_try;
        lo = mid + 1;
    else
        hi = mid - 1;
    end
end

if ~isfinite(n_plus)
    error('compute_n_plus:NoSolution', ...
        'No valid n_+ for %s (N=%d).', point_set_name, N);
end

end

function [ok, w] = l2plus_feasible(Y_hi, n, maxit)
ok = false;
w = [];
m = (n + 1)^2;
if m > size(Y_hi, 1)
    return;
end

Y = Y_hi(1:m, :);
b = zeros(m, 1);
b(1) = sqrt(4 * pi);

[w, flag, relres] = lsqr(Y, b, 1e-10, maxit);
if flag > 0 && relres > 1e-8
    return;
end
if norm(Y * w - b) > 1e-8 * max(1, norm(b))
    return;
end

ok = all(w > 0) && norm(w, inf) <= 1;
if ~ok
    w = [];
end
end
