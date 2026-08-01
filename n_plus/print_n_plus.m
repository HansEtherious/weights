function T = print_n_plus(varargin)
%PRINT_N_PLUS  Display stored n_+ values from numerical integration results.
%
%   print_n_plus()
%   print_n_plus('Name', value, ...)
%   T = print_n_plus(...)  % return filtered table (no weight vectors)
%
%   Reads n_plus/n_plus_table.csv when present; otherwise quadrature.n_cache
%   or L2p rows from numerical_integration.mat.
%
% Name-Value options
%   'mat'            : path to numerical_integration.mat (default: experiment result).
%   'family'         : filter by point-set family (char/string/cell).
%   'N'              : filter by node count(s) (numeric vector).
%   'point_set_name' : filter by point-set name (char/string/cell).
%   'latex'          : print LaTeX rows instead of a text table (default false).
%   'quiet'          : suppress display (default false).
%
% Outputs
%   T : filtered table of family, N, point_set_name, n_plus (when requested).

p = inputParser;
p.addParameter('mat', default_integration_mat(), @(x) ischar(x) || isstring(x));
p.addParameter('family', '', @(x) ischar(x) || isstring(x) || iscell(x) || isempty(x));
p.addParameter('N', [], @(x) isnumeric(x) && isvector(x));
p.addParameter('point_set_name', '', @(x) ischar(x) || isstring(x) || iscell(x) || isempty(x));
p.addParameter('latex', false, @(x) islogical(x) && isscalar(x));
p.addParameter('quiet', false, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

T = load_n_plus_for_display(opt.mat);
T = filter_n_plus_table(T, opt);

if isempty(T)
    if ~opt.quiet
        fprintf('No n_+ entries found');
        if strlength(string(opt.mat)) > 0
            fprintf(' in %s', char(opt.mat));
        end
        fprintf('.\n');
    end
    return;
end

T = sortrows(T, {'family', 'N'});

if ~opt.quiet
    if opt.latex
        print_n_plus_latex(T);
    else
        print_n_plus_table(T);
    end
end

end

function mat_path = default_integration_mat()
root = fileparts(fileparts(mfilename('fullpath')));
mat_path = fullfile(root, 'numerical_experiments', 'results', ...
    'numerical_integration', 'numerical_integration.mat');
end

function T = load_n_plus_for_display(mat_path)
T = table('Size', [0 4], ...
    'VariableTypes', {'string', 'double', 'string', 'double'}, ...
    'VariableNames', {'family', 'N', 'point_set_name', 'n_plus'});

csv_file = fullfile(fileparts(mfilename('fullpath')), 'n_plus_table.csv');
if isfile(csv_file)
    raw = readtable(csv_file, 'TextType', 'string');
    ok = raw.status == "ok" & isfinite(raw.n_plus);
    if any(ok)
        hit = raw(ok, :);
        T = table(hit.family, hit.N, hit.point_set_name, hit.n_plus, ...
            'VariableNames', {'family', 'N', 'point_set_name', 'n_plus'});
        return;
    end
end

if ~isfile(mat_path)
    return;
end

data = load(mat_path, 'quadrature');
if ~isfield(data, 'quadrature')
    error('print_n_plus:NoQuadrature', ...
        'File has no quadrature struct: %s', char(mat_path));
end

quad = data.quadrature;
if isfield(quad, 'n_cache') && ~isempty(quad.n_cache)
    nc = quad.n_cache;
    ok = string(nc.status) == "success" & isfinite(nc.n_plus);
    if any(ok)
        hit = nc(ok, :);
        T = table(string(hit.family), hit.N, string(hit.point_set_name), hit.n_plus, ...
            'VariableNames', {'family', 'N', 'point_set_name', 'n_plus'});
        return;
    end
end

if isfield(quad, 'w_cache') && ~isempty(quad.w_cache)
    wc = quad.w_cache;
    mask = string(wc.method) == "L2p";
    if ismember('exactness_mode', wc.Properties.VariableNames)
        mask = mask & string(wc.exactness_mode) == "L2p";
    end
    if any(mask)
        hit = wc(mask, :);
        n_plus = nan(height(hit), 1);
        if ismember('L_degree', hit.Properties.VariableNames)
            n_plus = hit.L_degree;
        elseif ismember('n_exact', hit.Properties.VariableNames)
            n_plus = hit.n_exact;
        elseif ismember('lo_degree', hit.Properties.VariableNames)
            n_plus = hit.lo_degree;
        end
        ok = isfinite(n_plus);
        if any(ok)
            hit = hit(ok, :);
            n_plus = n_plus(ok);
            T = table(string(hit.family), hit.N, string(hit.point_set_name), n_plus, ...
                'VariableNames', {'family', 'N', 'point_set_name', 'n_plus'});
        end
    end
end
end

function T = filter_n_plus_table(T, opt)
if isempty(T)
    return;
end

if strlength(string(opt.family)) > 0
    fam = string(opt.family);
    if isscalar(fam)
        T = T(T.family == fam, :);
    else
        T = T(ismember(T.family, fam), :);
    end
end

if ~isempty(opt.N)
    T = T(ismember(T.N, opt.N(:)), :);
end

if strlength(string(opt.point_set_name)) > 0
    names = string(opt.point_set_name);
    if isscalar(names)
        T = T(T.point_set_name == names, :);
    else
        T = T(ismember(T.point_set_name, names), :);
    end
end
end

function print_n_plus_table(T)
fprintf('\nStored n_+ values (%d point sets)\n', height(T));
fprintf('%-8s %6s  %-16s  %4s\n', 'family', 'N', 'point_set_name', 'n_+');
fprintf('%s\n', repmat('-', 1, 42));
for i = 1:height(T)
    fprintf('%-8s %6d  %-16s  %4d\n', ...
        char(T.family(i)), T.N(i), char(T.point_set_name(i)), T.n_plus(i));
end
fprintf('\n');
end

function print_n_plus_latex(T)
fprintf('\n%% n_+ (LaTeX)\n');
for i = 1:height(T)
    fprintf('%s & %d & $%d$ \\\\\n', ...
        char(T.point_set_name(i)), T.N(i), T.n_plus(i));
end
fprintf('\n');
end
