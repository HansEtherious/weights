function [theta, phi] = gauss_legendre_grid(S)
%GAUSS_LEGENDRE_GRID  Gauss-Legendre tensor grid on the unit sphere.
%
%   [theta, phi] = gauss_legendre_grid(S)
%
% Inputs
%   S : number of Gauss-Legendre colatitude nodes
%
% Outputs
%   theta, phi : colatitude and longitude (column vectors)
    [theta, ~] = glwt(S, 0, pi); 
    phi = linspace(0, 2*pi, 2*S + 1);
    phi = phi(1:end-1);
    [theta, phi] = meshgrid(theta, phi);

    theta = theta(:);
    phi = phi(:);
end

% Compute Gauss-Legendre nodes/weights
function [x, w] = glwt(n, a, b)
    
    n = n-1;
    beta = 0.5 ./ sqrt(1 - (2*(1:n)).^(-2));
    T = diag(beta, 1) + diag(beta, -1);
    [V, D] = eig(T);
    x = diag(D);
    w = 2 * (V(1, :).^2)';
    x = (b-a)/2 * x + (a+b)/2;
    w = (b-a)/2 * w;
end