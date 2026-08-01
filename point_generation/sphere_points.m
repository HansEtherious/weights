function [x, y, z, theta, phi, prefix, d, n, l_max] = sphere_points(type, varargin)
%SPHERE_POINTS  Generate node sets on the unit sphere.
%
%   [x, y, z, theta, phi, prefix, d, n, l_max] = sphere_points(type)
%   [x, y, z, theta, phi, prefix, d, n, l_max] = sphere_points(type, n)
%   [x, y, z, theta, phi, prefix, d, n, l_max] = sphere_points(type, 'Name', Value, ...)
%
%   Generates spherical node sets of various types, computes Voronoi weights,
%   and returns a naming prefix plus a suggested harmonic cutoff degree.
%
% Inputs
%   type : char | string, point-set family (case-insensitive):
%       'magsat'      - MAGSAT points (Alvise Sommariva)
%       'spiral'      - Spiral points
%       'eqp'         - Equal-partition points (Paul Leopardi)
%       'healpix'     - HEALPix grid
%       'reuter'      - Reuter grid points (Willi Freeden)
%       'eqd'         - Equidistribution points (Willi Freeden)
%       'me'          - Minimum-energy points
%       'md'          - Fekete points (Robert Womersley)
%       'std'         - Spherical t-design points (Robert Womersley)
%       'lebedev'     - Lebedev points
%       'gl'          - Gauss-Legendre grid
%       'icosahedral' - Icosahedral grid
%       'uniform'     - Uniform random points
%       'halton'      - Halton sequence points
%       'sobol'       - Sobol sequence points
%
% Name-Value options
%   'n'       (default 2000) target point count for magsat, eqp, lebedev,
%             uniform, halton, sobol
%   'a'       (default 1653) spiral loop parameter for 'spiral'
%   'S'       (default 13) grid resolution for healpix, reuter, eqd, gl,
%             icosahedral
%   't'       (default 44) degree/order for me, md, std
%   'seed'    (default 42) RNG seed for random and quasi-random generators
%   'sampling' (default 'round') magsat sampling: 'round' | 'sequential'
%   'verbose' (default 1, range 0-4) verbosity and optional visualization
%
% Outputs
%   x, y, z    : Cartesian coordinates on the unit sphere (column vectors)
%   theta, phi : spherical coordinates corresponding to (x, y, z)
%   prefix     : naming prefix encoding node-set type and parameters
%   d          : Voronoi weights associated with each node
%   n          : actual number of generated points
%   l_max      : suggested maximum SH degree, floor(sqrt(n)) - 1
%
% Notes
%   - For file-backed datasets, n and t may be adjusted to the nearest
%     supported configuration. Sources of point sets include:
%       https://web.maths.unsw.edu.au/~rsw/Sphere/ (md, me, sf)
%       https://people.sc.fsu.edu/~jburkardt/datasets/sphere_lebedev_rule/sphere_lebedev_rule.html (lebedev)
%   - MAGSAT points are supplied to us by Prof. Alvise Sommariva.
%   - Icosahedral points are generated using the icosphere function of 
%     Wil O.C. Ward.
%   - Equal-partition points require the eq_point_set function of Paul 
%     Leopardi, available at https://github.com/penguian/eq_sphere_partitions.


% Parse inputs
p = inputParser;
addRequired(p, 'type', @ischar);
addOptional(p, 'n', 2000, @isnumeric);
addParameter(p, 'a', 1653, @isnumeric);
addParameter(p, 'S', 13, @isnumeric);
addParameter(p, 't', 44, @isnumeric);
addParameter(p, 'seed', 42, @isnumeric);
addParameter(p, 'sampling', 'sequential', @(x) ischar(x) || isstring(x));
addParameter(p, 'verbose', 1, @(x) isnumeric(x) && x >= 0 && x <= 4);
parse(p, type, varargin{:});

type = lower(type);
n = p.Results.n;
a = p.Results.a;
S = p.Results.S;
t = p.Results.t;
seed = p.Results.seed;
sampling = lower(string(p.Results.sampling));
verbose = p.Results.verbose;

% Generate points based on type
switch type
    case 'magsat'
        X = importdata('magsat.txt');
        n_total = size(X, 1);
        if n < 1 || n > n_total
            error('For type "magsat", n must satisfy 1 <= n <= %d.', n_total);
        end

        switch sampling
            case 'sequential'
                idx = 1:n;
            otherwise
                idx = round(linspace(1, n_total, n));
        end

        X = X(idx, :);
        x = X(:, 1); y = X(:, 2); z = X(:, 3);
        prefix = sprintf('MAGSAT-n%d-%s-', n, sampling);
        
    case 'spiral'
        t_vals = linspace(0, pi, n);
        x = sin(t_vals) .* sin(a * t_vals); x = x(:);
        y = sin(t_vals) .* cos(a * t_vals); y = y(:);
        z = cos(t_vals); z = z(:);
        prefix = sprintf('SPIRAL-n%d-a%d-', n, a);
        
    case 'eqp'
        X = eq_point_set(2, n);
        x = X(1,:); y = X(2, :); z = X(3, :);
        x = x(:); y = y(:); z = z(:);
        prefix = sprintf('EQP-n%d-', n);
        
    case 'healpix'
        [theta, phi] = HEALPix(S);
        n = numel(theta);
        prefix = sprintf('HEALPix-n%d-S%d-', n, S);
        
    case 'reuter'
        [theta, phi] = reuter(S);
        n = numel(theta);
        prefix = sprintf('REUTER-n%d-S%d-', n, S);
        
    case 'eqd'
        [theta, phi] = equidistribute(S);
        n = numel(theta);
        prefix = sprintf('EQD-n%d-S%d-', n, S);     
       
    case 'me'
        n = (t+1)^2;
        X = importdata(sprintf('me%02d.%04d', t, n));
        x = X(:, 1); y = X(:, 2); z = X(:, 3);
        prefix = sprintf('ME-n%d-t%d-', n, t);

    case 'md'
        n = (t+1)^2;
        X = importdata(sprintf('md%03d.%05d', t, n));
        x = X(:, 1); y = X(:, 2); z = X(:, 3);
        prefix = sprintf('ME-n%d-t%d-', n, t);
        
    case 'std'
        std_n = [ ...
            3, 6, 8, 14, 18, 26, 32, 42, 50, 62, 72, 86, 98, 114, 128, ...
            146, 163, 182, 201, 222, 243, 266, 289, 314, 339, 366, 393, ...
            422, 451, 482, 513, 546, 579, 614, 649, 686, 723, 762, 801, ...
            842, 883, 926, 969, 1014, 1059, 1106, 1153, 1202, 1251, ...
            1302, 1353, 1406, 1459, 1514, 1569, 1626, 1683, 1742, 1801, ...
            1862, 1923, 1986, 2049, 2114, 2179, 2246, 2313, 2382, 2451, ...
            2522, 2593, 2666, 2739, 2814, 2889, 2966, 3043, 3122, 3201, ...
            3282, 3363, 3446, 3529, 3614, 3699, 3786, 3873, 3962, 4051, ...
            4142, 4233, 4326, 4419, 4514, 4609, 4706, 4803, 4902, 5001, ...
            5102, 5203, 5306, 5409, 5514, 5619, 5726, 5833, 5942, 6051, ...
            6162, 6273, 6386, 6499, 6614, 6729, 6846, 6963, 7082, 7201, ...
            7322, 7443, 7566, 7689, 7814, 7939, 8066, 8193, 8322, 8451, ...
            8582, 8713, 8846, 8979, 9114, 9249, 9386, 9523, 9662, 9801, ...
            9942, 10083, 10226, 10369, 10514, 10659, 10806, 10953, ...
            11102, 11251, 11402, 11553, 11706, 11859, 12014, 12169, ...
            12326, 12483, 12642, 12801, 12962, 13123, 13286, 13449, ...
            13614, 13779, 13946, 14113, 14282, 14451, 14622, 14793, ...
            14966, 15139, 15314, 15489, 15666, 15843, 16022, 16201, 16382];
        n = std_n(t);
        X = importdata(sprintf('sf%03d.%05d', t, n));
        x = X(:, 1); y = X(:, 2); z = X(:, 3);
        prefix = sprintf('STD-n%d-t%d-', n, t);
        
    case 'lebedev'
        le_t = [3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, ...
            35, 41, 47, 53, 59, 65, 71, 77, 83, 89, 95, 101, 107, 113, ...
            119, 125, 131];
        le_n = [6, 14, 26, 38, 50, 74, 86, 110, 146, 170, 194, 230, 266, ...
            302, 350, 434, 590, 770, 974, 1202, 1454, 1730, 2030, 2354, ...
            2702, 3074, 3470, 3890, 4334, 4802, 5294, 5810];
        [~, idx] = min(abs(le_n - n));
        t = le_t(idx); n = le_n(idx);
        X = importdata(sprintf('lebedev_%03d.txt', t));
        theta = X(:, 2) / 180 * pi; 
        phi = X(:, 1) / 180 * pi; phi(phi < 0) = phi(phi < 0) + 2 * pi;
        prefix = sprintf('LEBEDEV-n%d-t%d-', n, t);
        
    case 'gl'
        [theta, phi] = gauss_legendre_grid(S);
        n = numel(theta);
        prefix = sprintf('GL-%n-S%d-', n, S);
        
    case 'icosahedral'
        X = icosphere(S).Vertices;
        x = X(:, 1); y = X(:, 2); z = X(:, 3);
        n = numel(x);
        prefix = sprintf('ICOSAHEDRAL-n%d-S%d-', n, S);
        
    case 'uniform'
        rng(seed, 'twister');
        z = 2*rand(n, 1) - 1;
        phi = 2*pi*rand(n, 1);
        x = sqrt(1-z.^2) .* cos(phi);
        y = sqrt(1-z.^2) .* sin(phi);
        prefix = sprintf('UNIFORM-n%d-', n);
        
    case 'halton'
        rng(seed, 'twister');
        u = haltonset(2);
        u = net(u, n);
        theta = acos(2*u(:,1)-1);
        phi = 2*pi*u(:,2);
        [x, y, z] = s2c(theta, phi);
        prefix = sprintf('HALTON-n%d-', n);
        
    case 'sobol'
        rng(seed, 'twister');
        u = sobolset(2);
        u = net(u, n);
        theta = acos(2*u(:,1)-1);
        phi = 2*pi*u(:,2);
        [x, y, z] = s2c(theta, phi);
        prefix = sprintf('SOBOL-n%d-', n);
        
    otherwise
        error('Unknown point set type: %s', type);
end

% Convert to spherical or Cartesian coordinates if not already done
if ~exist('theta', 'var') || ~exist('phi', 'var')
    [theta, phi] = c2s(x, y, z);
end
if ~exist('x', 'var') || ~exist('y', 'var') || ~exist('z', 'var')
    [x, y, z] = s2c(theta, phi);
end

% Suggest harmonic cutoff degree
l_max = floor(sqrt(n)) - 1;

% Compute Voronoi weights
d = sphere_voronoi(x, y, z);

% Display information
if verbose >= 1
    fprintf('Generated %d points of type "%s".\n', n, type);
    fprintf('Suggested l_max = %d.\n', l_max);
end
if verbose >= 2
    plot_on_sphere(x, y, z);
end
if verbose >= 3
    plot_on_sphere_2d(theta, phi);
end
if verbose >= 4
    plot_on_sphere_voronoi(theta, phi, d);
end
end