function [h, sep, ratio] = mesh_quality(X)
%MESH_QUALITY  Mesh norm, separation distance, and mesh ratio.
%
%   [h, sep, ratio] = mesh_quality(X)
%
% Inputs
%   X : point coordinates, 3-by-m or m-by-3
%
% Outputs
%   h     : mesh norm from mesh_norm
%   sep   : separation distance from separation_distance
%   ratio : h / sep

h = mesh_norm(X);
sep = separation_distance(X);
ratio = h / sep;
end