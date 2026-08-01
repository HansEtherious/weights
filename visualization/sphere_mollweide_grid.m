function [lam, phi, Xm, Ym, x, y, z] = sphere_mollweide_grid(n_lon, n_lat)
%SPHERE_MOLLWEIDE_GRID  Lat-lon sample grid and Mollweide coordinates on S^2.
%
%   [lam, phi, Xm, Ym, x, y, z] = sphere_mollweide_grid(n_lon, n_lat)
%
% Inputs
%   n_lon : number of longitude samples
%   n_lat : number of latitude samples
%
% Outputs
%   lam, phi : longitude / latitude meshes (rad), size n_lat-by-n_lon
%   Xm, Ym   : Mollweide plane coordinates
%   x, y, z  : unit-sphere Cartesian coordinates

n_lon = max(2, round(n_lon));
n_lat = max(2, round(n_lat));
lam_vec = linspace(-pi, pi, n_lon + 1);
lam_vec = lam_vec(1:end-1);
phi_vec = linspace(-pi/2, pi/2, n_lat);
[lam, phi] = meshgrid(lam_vec, phi_vec);
[Xm, Ym] = mollweide_forward(lam, phi);
x = cos(phi) .* cos(lam);
y = cos(phi) .* sin(lam);
z = sin(phi);

end

function [Xm, Ym] = mollweide_forward(lam, phi)
alpha = mollweide_alpha(phi);
Xm = (2 * sqrt(2) / pi) .* lam .* cos(alpha);
Ym = sqrt(2) .* sin(alpha);
end

function alpha = mollweide_alpha(phi)
target = pi .* sin(phi);
alpha = phi;
for k = 1:12
    g = 2 .* alpha + sin(2 .* alpha) - target;
    gp = 2 + 2 .* cos(2 .* alpha);
    alpha = alpha - g ./ gp;
end
end
