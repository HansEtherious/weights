function res = wave(k, x, y, z)
%WAVE  Cosine plane wave with wavenumber vector k on S^2.
%
%   res = wave(k, x, y, z)
%
% Inputs
%   k : wavenumber vector (3-by-1); magnitude sets frequency
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : cos(|k| * k_hat·x)
%
%   Exact integral: (4*pi)*sin(|k|)/|k|.

    amp = norm(k); k = k / amp;
    res = cos(amp*(x*k(1)+y*k(2)+z*k(3)));
end

% I = (4π) sin (amp) / amp
