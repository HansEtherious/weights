function [g, H, tr_invS, tr_invS2, V] = barrier(S, Y)
%BARRIER  Barrier oracle for phi(x,t) = -logdet(S(x,t)).
%
%   [g, H, tr_invS, tr_invS2, V] = barrier(S, Y)
%
%   Used when the barrier matrix has the form S(x,t) = G(x) + A(t), with
%   G(x) = Y' diag(x) Y and A(t) a symmetric matrix depending on t.
%
% Inputs
%   S : assembled symmetric positive-definite matrix S(x,t), n-by-n.
%   Y : spherical-harmonic matrix, m-by-n.
%
% Outputs
%   g        : n-by-1 gradient of phi(x,t) = diag(Y' inv(S) Y).
%   H        : n-by-n Hessian of phi(x,t) = (Y' inv(S) Y).^2.
%   tr_invS  : trace(inv(S)) (optional).
%   tr_invS2 : trace(inv(S)^2) (optional).
%   V        : inv(S) * Y (optional).
%
% Notes
%   When S is not positive definite, returns empty arrays.

S = (S + S') / 2; % Ensure symmetry
[L, p] = chol(S, 'lower');
if p > 0
    g = []; H = []; 
    if nargout > 2
        tr_invS = []; tr_invS2 = []; V = [];
    end
    return; 
end
W = L \ Y; M = W' * W;
g = -diag(M); H = M.^2;
if nargout > 2
    invL = L \ eye(size(S, 1));
    tr_invS = sum(invL(:).^2);
    invS = invL' * invL;
    tr_invS2 = sum(invS(:).^2);
    V = L' \ W;
end
end