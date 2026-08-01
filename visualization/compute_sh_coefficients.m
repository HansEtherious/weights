function coeff = compute_sh_coefficients(func_handle, degree, L, theta_chunk_size)
%COMPUTE_SH_COEFFICIENTS  Spherical harmonic coefficients of a function on S^2.
%
%   coeff = compute_sh_coefficients(func_handle, degree)
%   coeff = compute_sh_coefficients(func_handle, degree, L)
%   coeff = compute_sh_coefficients(func_handle, degree, L, theta_chunk_size)
%
% Inputs
%   func_handle        : function handle for the scalar field on the sphere
%   degree             : maximum spherical-harmonic degree
%   L                  : longitude samples minus one (default: 200)
%   theta_chunk_size   : theta nodes per chunk (default: 2048)
%
% Outputs
%   coeff : vector of spherical harmonic coefficients

if nargin < 3 || isempty(L)
    L = 200;
end

if nargin < 4 || isempty(theta_chunk_size)
    theta_chunk_size = 2048;
end

m = floor(L/2) + 1;
[z_nodes, w_nodes] = glwt(m);

theta_nodes = acos(z_nodes);
sin_theta_nodes = sin(theta_nodes);

coeff = [];

% Stream over longitude and theta chunks to keep memory bounded for large L.
for l_idx = 0:L
    phi_val = 2*pi*l_idx/(L+1);
    cos_phi = cos(phi_val);
    sin_phi = sin(phi_val);

    for t_start = 1:theta_chunk_size:m
        t_end = min(t_start + theta_chunk_size - 1, m);
        idx = t_start:t_end;

        theta = theta_nodes(idx);
        phi = phi_val * ones(numel(idx), 1);
        w = w_nodes(idx);

        x = sin_theta_nodes(idx) * cos_phi;
        y = sin_theta_nodes(idx) * sin_phi;
        z = z_nodes(idx);

        Y = ylm([0 degree], [], theta, phi, 0, 1e-12, 0, 1);
        f = func_handle(x, y, z);
        f = f(:);

        if isempty(coeff)
            coeff = zeros(size(Y, 1), 1);
        end

        coeff = coeff + Y * (f .* w);
    end
end

coeff = (2*pi/(L+1)) * coeff;

% --- Helper ---
function [z, w] = glwt(m)
    n = m-1;
    beta = 0.5 ./ sqrt(1 - (2*(1:n)).^(-2));
    T = diag(beta, 1) + diag(beta, -1);
    [V, D] = eig(T);
    z = diag(D);
    w = 2 * (V(1, :).^2)';
end

end


