function h = mesh_norm(X)
%MESH_NORM  Spherical mesh norm (covering radius) for unit-sphere points.
%
%   h = mesh_norm(X)
%
%   X is 3-by-m or m-by-3. The output h is the maximum geodesic radius
%   of the smallest spherical caps centered at Delaunay vertices that cover
%   the point set.
%
% Inputs
%   X : point coordinates, 3-by-m or m-by-3
%
% Outputs
%   h : mesh norm (covering radius)

X = convert_points_matrix(X);

m = size(X, 2);
if m < 4
    error('mesh_norm requires at least 4 points.');
end

K = convhulln(X');
nK = size(K, 1);
ht = zeros(nK, 1);
for kk = 1:nK
    i = K(kk,1); j = K(kk,2); k = K(kk,3);
    xi = X(:,i); xj = X(:,j); xk = X(:,k);
    xijk = cross(xi - xj, xi - xk);
    xnrm = norm(xijk);
    if xnrm == 0
        ht(kk) = 1;
        continue;
    end
    ht(kk) = abs(xi' * cross(xj, xk)) / xnrm;
    ht(kk) = min(max(ht(kk), -1), 1);
end

htg = acos(ht);
h = max(htg);
end

function X = convert_points_matrix(X)
if size(X,1) == 3 && size(X,2) > 3
    % already 3-by-m
elseif size(X,2) == 3 && size(X,1) > 3
    X = X';
else
    error('Input must be a 3-by-m or m-by-3 matrix of points.');
end

norms = vecnorm(X);
X = X ./ norms;
end