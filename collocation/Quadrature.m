%QUADRATURE  Spherical quadrature rule with optional point coordinates.
%
%   q = quadrature(weights)
%   q = quadrature(weights, 'Name', value, ...)
%
% Inputs
%   weights : N-by-1 vector of quadrature weights.
%
% Name-Value options
%   'Name'          : rule name (char/string, default '').
%   'PointSetName'  : identifier for a point set (default '').
%   'Degree'        : algebraic exactness degree (default NaN).
%   'Remark'        : free-text remark (default '').
%   'DateCreated'   : datetime stamp (default: current time).
%   'A', 'B', 'eta' : L2 MZ inequality diagnostics (optional).
%   'c'             : L2 MZ condition constant (optional).
%   'c1_lower', 'c1_status' : L^1 MZ diagnostics (optional).
%   'c12_lower', 'c12_status' : L^1--L^2 MZ diagnostics (optional).
%
% Dependent properties
%   min_weight, max_weight, variance, sum_abs_weights, num_points,
%   num_positive_weights.
%
% Notes
%   Points are optional to support multiple weight sets on the same nodes.
%   Methods like integrate and plot require a valid PointSetName.
classdef Quadrature < handle

	properties
		name = ''
		point_set_name = ''    % Identifier for node sets
		weights = []
		degree = NaN           % Quadrature exactness (optional)
		date_created
		remark = ''
		A
		B
		eta
		c
        c1_lower
        c1_status
        c12_lower
        c12_status
	end

	properties (Dependent)
		min_weight
		max_weight
        variance
		sum_abs_weights
		num_points
		num_positive_weights
	end

	methods
		function obj = Quadrature(weights, varargin)
			obj.date_created = datetime();

			if nargin == 0
                obj.weights = NaN;
				return;
			end

			obj.weights = weights(:);

			p = inputParser;
			p.FunctionName = 'Quadrature';
			addParameter(p, 'Name', obj.name);
			addParameter(p, 'PointSetName', obj.point_set_name);
			addParameter(p, 'Degree', obj.degree);
			addParameter(p, 'Remark', obj.remark);
			addParameter(p, 'DateCreated', obj.date_created);
			addParameter(p, 'A', obj.A);
			addParameter(p, 'B', obj.B);
			addParameter(p, 'eta', obj.eta);
			addParameter(p, 'c', obj.c);
            addParameter(p, 'c1_lower', obj.c1_lower);
            addParameter(p, 'c1_status', obj.c1_status);
            addParameter(p, 'c12_lower', obj.c12_lower);
            addParameter(p, 'c12_status', obj.c12_status);
			parse(p, varargin{:});

			obj.name = p.Results.Name;
			obj.point_set_name = p.Results.PointSetName;
			obj.degree = p.Results.Degree;
			obj.remark = p.Results.Remark;
			obj.date_created = p.Results.DateCreated;
			obj.A = p.Results.A;
			obj.B = p.Results.B;
			obj.eta = p.Results.eta;
			obj.c = p.Results.c;
            obj.c1_lower = p.Results.c1_lower;
            obj.c1_status = p.Results.c1_status;
            obj.c12_lower = p.Results.c12_lower;
            obj.c12_status = p.Results.c12_status;
		end

		function w = get.min_weight(obj)
			w = min(obj.weights);
		end

		function w = get.max_weight(obj)
			w = max(obj.weights);
        end

        function w = get.variance(obj)
			w = var(obj.weights);
		end

		function s = get.sum_abs_weights(obj)
			s = sum(abs(obj.weights));
		end

		function n = get.num_points(obj)
			n = numel(obj.weights);
		end

		function n = get.num_positive_weights(obj)
			n = nnz(obj.weights > 0);
		end

		function [x, y, z] = load_points(obj)
            [x, y, z] = load_point_set(obj.point_set_name);
		end

        function integral = integrate(obj, func_handle, func_args)
            if nargin < 3
                func_args = {};
            end

            [x, y, z] = obj.load_points();

            if nargin(func_handle) == 3
                vals = func_handle(x, y, z);
            else
                vals = func_handle(func_args{:}, x, y, z);
            end

            integral = sum(obj.weights .* vals);
        end

		function disp(obj)
			fprintf('Quadrature: %s\n', obj.name);
			if ~isempty(obj.point_set_name)
				fprintf('  Point set: %s\n', obj.point_set_name);
			end
			if ~isnan(obj.degree)
				fprintf('  Exactness:'); disp(obj.degree);
			end
			fprintf('  # of points: %d\n', obj.num_points);
			fprintf('  Positive weights: %d/%d\n', obj.num_positive_weights, obj.num_points);
			fprintf('  Min weight: %.4e\n', obj.min_weight);
			fprintf('  Max weight: %.4e\n', obj.max_weight);
            fprintf('  Variance: %.4e\n', obj.variance);
			fprintf('  ||w||_1: %.4f\n', obj.sum_abs_weights);
			fprintf('  A: %.4f\n', obj.A);
			fprintf('  B: %.4f\n', obj.B);
			fprintf('  eta: %.4f\n', obj.eta);
			fprintf('  c: %.4f\n', obj.c);
            if ~isempty(obj.c1_lower) && isfinite(obj.c1_lower)
                fprintf('  c1: %.4f\n', obj.c1_lower);
            end
            if ~isempty(obj.c12_lower) && isfinite(obj.c12_lower)
                fprintf('  c12: %.4f\n', obj.c12_lower);
            end
			if ~isempty(obj.remark)
				fprintf('  Remark: %s\n', obj.remark);
			end
		end

		function plot(obj)
			[x, y, z] = obj.load_points();

			theta = acos(z);
			phi = atan2(y, x);
			phi(phi < 0) = phi(phi < 0) + 2*pi;

			plot_on_sphere_weights_2d_3d(obj.weights, theta, phi, obj.name);
		end
	end
end
