function n_plus = resolve_n_plus(point_set_name, do_compute, do_update)
%RESOLVE_N_PLUS  Look up n_+ in n_plus/n_plus_table.csv.
%
%   n_plus = resolve_n_plus(point_set_name)
%   n_plus = resolve_n_plus(point_set_name, do_compute)
%   n_plus = resolve_n_plus(point_set_name, do_compute, do_update)
%
% Inputs
%   point_set_name : name of the point set on the sphere.
%   do_compute     : when true, compute n_+ if not cached (default false).
%   do_update      : when true, append result to CSV (default false).
%
% Outputs
%   n_plus : critical degree from cache, or freshly computed when allowed.
%
% Notes
%   Errors if the value is missing and do_compute is false.

if nargin < 2 || isempty(do_compute)
    do_compute = false;
end
if nargin < 3 || isempty(do_update)
    do_update = false;
end

point_set_name = string(point_set_name);
csv_file = n_plus_csv_file();
T = read_n_plus_csv(csv_file);

hit = T(T.point_set_name == point_set_name & T.status == "ok", :);
if ~isempty(hit) && isfinite(hit.n_plus(end))
    n_plus = hit.n_plus(end);
    return;
end

if ~do_compute
    error('resolve_n_plus:NotCached', ...
        'No cached n_+ for %s. Run build_n_plus_table first.', char(point_set_name));
end

n_plus = compute_n_plus(char(point_set_name));

if do_update
    tok = regexp(char(point_set_name), '^([a-zA-Z]+)(\d+)$', 'tokens', 'once');
    row = table(string(tok{1}), str2double(tok{2}), point_set_name, n_plus, "ok", ...
        string(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss')), ...
        'VariableNames', T.Properties.VariableNames);
    T(T.point_set_name == point_set_name, :) = [];
    T = [T; row]; %#ok<AGROW>
    T = sortrows(T, {'family', 'N'});
    writetable(T, csv_file);
end

end

function csv_file = n_plus_csv_file()
root = fileparts(fileparts(mfilename('fullpath')));
csv_file = fullfile(root, 'n_plus', 'n_plus_table.csv');
end

function T = read_n_plus_csv(csv_file)
T = table('Size', [0, 6], ...
    'VariableTypes', {'string', 'double', 'string', 'double', 'string', 'string'}, ...
    'VariableNames', {'family', 'N', 'point_set_name', 'n_plus', 'status', 'updated_at'});
if isfile(csv_file)
    T = readtable(csv_file, 'TextType', 'string');
end
end
