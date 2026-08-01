function [x, y, z, tri, ok] = load_sphere_validation_nodes(varargin)
%LOAD_SPHERE_VALIDATION_NODES  Equal-partition validation nodes on S^2.
%
%   [x, y, z] = load_sphere_validation_nodes()
%   [x, y, z, tri, ok] = load_sphere_validation_nodes(..., 'Name', Value)
%
%   Defaults to hyperinterpolation/validation.mat (~50,000 nodes).
%
% Name-Value options
%   'ValidationFile' : path to validation.mat (default: hyperinterpolation/validation.mat)
%   'ViewTiltDeg'    : rotate nodes about x before return (default 0)
%   'ViewAzimuthDeg' : rotate nodes about z before return (default 0)
%
% Outputs
%   x, y, z : unit-sphere Cartesian coordinates
%   tri     : Delaunay triangulation (when requested)
%   ok      : true if nodes were loaded successfully

p = inputParser;
root = fileparts(fileparts(mfilename('fullpath')));
default_file = fullfile(root, 'hyperinterpolation', 'validation.mat');
p.addParameter('ValidationFile', default_file, @(s) ischar(s) || isstring(s));
p.addParameter('ViewTiltDeg', 0, @(x) isnumeric(x) && isscalar(x));
p.addParameter('ViewAzimuthDeg', 0, @(x) isnumeric(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

x = [];
y = [];
z = [];
tri = [];
ok = false;

mat_path = char(opt.ValidationFile);
if ~isfile(mat_path)
    return;
end

v = load(mat_path, 'x', 'y', 'z', 'tri');
if ~isfield(v, 'x')
    return;
end

x = v.x(:);
y = v.y(:);
z = v.z(:);
if isfield(v, 'tri')
    tri = v.tri;
end
[x, y, z] = sphere_rotate_points(x, y, z, opt.ViewTiltDeg, opt.ViewAzimuthDeg);
ok = true;

end
