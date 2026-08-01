function [point_set_name, w, N, info] = build_mz_tdesign_rule(rule, n, varargin)
%BUILD_MZ_TDESIGN_RULE  Construct a t-design-based quadrature rule for MZ tests.
%
%   [point_set_name, w, N, info] = build_mz_tdesign_rule(rule, n)
%   [...] = build_mz_tdesign_rule(rule, n, 'Overwrite', logical)
%
%   Builds one of three quadrature rules of MZ degree n on S^2 from a
%   Womersley spherical t-design ('sf' files in point_generation/sf), rotates
%   it so a node sits exactly at the north pole (0,0,1), forms the rule
%   weights, and saves the node set to point_set/<point_set_name>.mat so that
%   the MZ/ routines (which load nodes by name) can consume it.
%
% Inputs
%   rule : 'q1' | 'q2' | 'q3' (see Notes for t-design degree and weights).
%   n    : MZ degree.
%
% Name-Value options
%   'Overwrite' : logical scalar (default true); rewrite point_set .mat if present.
%
% Outputs
%   point_set_name : saved point-set identifier.
%   w              : quadrature weights.
%   N              : number of nodes.
%   info           : struct with rule, n, t_design, N, file, R.
%
% Notes
%   Rule weights:
%       q1  Spherical t-design quadratures      t = n,     w_j = 4*pi/N
%       q2  Dirac-like quadratures              t = n,     w   = e_1
%       q3  Perturbed quadratures               t = 2n+2,  w_j = (4*pi/N)(1 + Y_{n+1,0})
p = inputParser;
p.FunctionName = 'build_mz_tdesign_rule';
addParameter(p, 'Overwrite', true, @(x) islogical(x) && isscalar(x));
parse(p, varargin{:});
opts = p.Results;

rule = char(lower(string(rule)));
switch rule
    case 'q1'
        t = n;
        tag = 'q1';
    case 'q2'
        t = n;
        tag = 'q2';
    case 'q3'
        t = 2 * n + 2;
        tag = 'q3';
    otherwise
        error('build_mz_tdesign_rule:UnknownRule', ...
            'Unknown rule "%s" (expected q1|q2|q3).', rule);
end

root = fileparts(fileparts(mfilename('fullpath')));

% Locate the t-design data file sf<ttt>.<nnnnn> for the requested strength t.
sf_dir = fullfile(root, 'point_generation', 'sf');
matches = dir(fullfile(sf_dir, sprintf('sf%03d.*', t)));
if isempty(matches)
    error('build_mz_tdesign_rule:DesignMissing', ...
        'No spherical %d-design file (sf%03d.*) found in %s.', t, t, sf_dir);
end
design_file = fullfile(sf_dir, matches(1).name);
X = importdata(design_file);            % N x 3 unit vectors
if size(X, 2) ~= 3
    error('build_mz_tdesign_rule:BadDesign', ...
        'Design file %s does not have 3 columns.', design_file);
end

% Rotate so the first node lands on the north pole (identity if already there).
R = rotation_align_to_pole(X(1, :)');
Xr = (R * X')';
% Snap the pole node exactly onto (0,0,1) to kill round-off.
Xr(1, :) = [0, 0, 1];

x = Xr(:, 1);
y = Xr(:, 2);
z = Xr(:, 3);
N = size(Xr, 1);
[theta, phi] = c2s(x, y, z);

% Rule weights.
switch rule
    case 'q1'
        w = (4 * pi / N) * ones(N, 1);
    case 'q2'
        w = zeros(N, 1);
        w(1) = 1;                       % Dirac mass at the north pole
    case 'q3'
        v = 4 * pi / N;
        Yz = Y_lk(n + 1, 0, x, y, z);   % zonal harmonic Y_{n+1,0} at nodes
        w = v * (1 + Yz(:));
end

% Persist the node set so spharm/load_point_set can find it by name.
point_set_name = sprintf('mztd_%s_n%d', tag, n);
point_set_dir = fullfile(root, 'point_set');
if ~isfolder(point_set_dir)
    mkdir(point_set_dir);
end
mat_path = fullfile(point_set_dir, [point_set_name, '.mat']);
if opts.Overwrite || ~isfile(mat_path)
    d = w; %#ok<NASGU>  % 1-output load_point_set returns rule weights
    save(mat_path, 'x', 'y', 'z', 'theta', 'phi', 'd', '-v7');
end

info = struct('rule', rule, 'n', n, 't_design', t, 'N', N, ...
    'file', design_file, 'point_set_name', point_set_name, 'R', R);
end
