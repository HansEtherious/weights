function [res, err] = hyperinterpolation(func_handle, quadrature, degree, varargin)
%HYPERINTERPOLATION  Evaluate hyperinterpolant on a validation node set.
%
%   [res, err] = hyperinterpolation(func_handle, quadrature, degree)
%   [res, err] = hyperinterpolation(func_handle, quadrature, degree, 'Name', Value, ...)
%
% Inputs
%   func_handle : scalar function on S^2, called as func_handle(x, y, z)
%   quadrature  : Quadrature object with node-set identifier and weights
%   degree      : nonnegative integer truncation degree in the Legendre kernel
%
% Name-Value options
%   'ValidationFile' : path to MAT file with x, y, z (default: validation.mat
%                      in this folder; stores 50,000 equal-partition nodes)
%   'BlockSize'      : validation points processed per block (default: 256)
%
% Outputs
%   res : hyperinterpolant values at validation points (column vector)
%   err : pointwise absolute errors |res - func_handle(x, y, z)| (column vector)
%
% Notes
%   - If ValidationFile is not supplied, this function uses validation.mat
%     in the same folder as this file.
%   - Computation is blockwise to avoid forming the full N-by-M matrix
%     X*X_validate' when the validation set is large.
%
% See also
%   hyperinterpolation_error_norms

p = inputParser;
p.addRequired('func_handle', @(f) isa(f, 'function_handle'));
p.addRequired('quadrature', @(q) isa(q, 'Quadrature'));
p.addRequired('degree', @(d) isnumeric(d) && isscalar(d) && d >= 0 && floor(d) == d);
p.addParameter('ValidationFile', '', @(s) ischar(s) || isstring(s));
p.addParameter('BlockSize', 256, @(n) isempty(n) || (isnumeric(n) && isscalar(n) && n > 0 && floor(n) == n));
p.parse(func_handle, quadrature, degree, varargin{:});
opt = p.Results;

if strlength(string(opt.ValidationFile)) == 0
	validation_file = fullfile(fileparts(mfilename('fullpath')), 'validation.mat');
else
	validation_file = char(opt.ValidationFile);
end

if ~isfile(validation_file)
	error('hyperinterpolation:ValidationFileNotFound', ...
		'Validation file not found: %s', validation_file);
end

v = load(validation_file);
required_fields = {'x', 'y', 'z'};
for k = 1:numel(required_fields)
	if ~isfield(v, required_fields{k})
		error('hyperinterpolation:InvalidValidationFile', ...
			'Validation file must contain variable "%s".', required_fields{k});
	end
end
x_validate = v.x(:);
y_validate = v.y(:);
z_validate = v.z(:);

[x, y, z] = load_point_set(quadrature.point_set_name);
x = x(:);
y = y(:);
z = z(:);
X = [x, y, z];

w = quadrature.weights(:);

f = func_handle(x, y, z);
gt = func_handle(x_validate, y_validate, z_validate);


qf = w .* f;
m = numel(x_validate);

res = zeros(m, 1);
c = (2*(0:degree) + 1) / (4*pi);

% Shard the validation points into blocks for memory efficiency.
block_size = opt.BlockSize;

for j0 = 1:block_size:m
	j1 = min(j0 + block_size - 1, m);
	Xv = [x_validate(j0:j1), y_validate(j0:j1), z_validate(j0:j1)];
	K = legendre_sum(X * Xv', degree, c);
	res(j0:j1) = K' * qf;
end

err = abs(res - gt);
end