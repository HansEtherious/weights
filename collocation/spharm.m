function Y = spharm(arg1, arg2, arg3)
%SPHARM  Real spherical-harmonic basis at nodes on S^2.
%
%   Y = spharm(point_set_name, degree)
%   Y = spharm(theta, phi, degree)
%
% Inputs
%   point_set_name : name of the point set on the sphere.
%   theta          : colatitude angles (radians), N-by-1.
%   phi            : azimuth angles (radians), N-by-1.
%   degree         : maximum spherical-harmonic degree (nonnegative integer).
%
% Outputs
%   Y : ((degree+1)^2)-by-N basis matrix; rows are harmonics, columns are points.

if isnumeric(arg1)
    if nargin < 3
        error('spharm:NotEnoughInputs', ...
            'Angle form requires spharm(theta, phi, degree).');
    end
    theta = arg1(:);
    phi = arg2(:);
    degree = arg3;
else
    [theta, phi] = load_point_set(arg1);
    degree = arg2;
end

if degree == 0
    Y = ylm(0, [], theta, phi, 0, 1e-12, 0, 1);
else
    Y = ylm([0 degree], [], theta, phi, 0, 1e-12, 0, 1);
end

end
