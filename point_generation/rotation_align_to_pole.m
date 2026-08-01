function R = rotation_align_to_pole(v)
%ROTATION_ALIGN_TO_POLE  Rotation mapping a unit vector to the north pole.
%
%   R = rotation_align_to_pole(v)
%
%   Returns a 3-by-3 rotation matrix R such that R*v = (0,0,1)^T (up to
%   numerical precision), using Rodrigues' formula about cross(v, e3).
%
% Inputs
%   v : nonzero 3-vector
%
% Outputs
%   R : rotation matrix; R*X rotates an N-column point set to the pole
%
% Notes
%   - v already aligned with +e3  -> R = I
%   - v anti-aligned with +e3     -> 180 deg rotation about the x-axis

v = v(:);
nrm = norm(v);
if nrm == 0
    error('rotation_align_to_pole:ZeroVector', 'Input vector must be nonzero.');
end
v = v / nrm;

e3 = [0; 0; 1];
c = dot(v, e3);

if c > 1 - 1e-12
    R = eye(3);
    return;
end
if c < -1 + 1e-12
    % 180 degree rotation about the x-axis maps -e3 to +e3.
    R = diag([1, -1, -1]);
    return;
end

k = cross(v, e3);
k = k / norm(k);
K = [   0,  -k(3),  k(2); ...
      k(3),     0, -k(1); ...
     -k(2),  k(1),     0];
theta = acos(max(-1, min(1, c)));
R = eye(3) + sin(theta) * K + (1 - cos(theta)) * (K * K);
end
