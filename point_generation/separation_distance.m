function sep = separation_distance(X)
%SEPARATION_DISTANCE  Half the minimum chord distance for unit-sphere points.
%
%   sep = separation_distance(X)
%
%   X is 3-by-m or m-by-3. The result is half the minimum Euclidean chord
%   distance between distinct point pairs on the unit sphere.
%
% Inputs
%   X : point coordinates, 3-by-m or m-by-3
%
% Outputs
%   sep : separation distance

X = convert_points_matrix(X);
D = X' * X;
D = min(max(D, -1), 1);
D = sqrt(max(0, 2 - 2 * D));

n = size(D, 1);
D(1:n+1:end) = Inf;
sep = min(D(:)) / 2;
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