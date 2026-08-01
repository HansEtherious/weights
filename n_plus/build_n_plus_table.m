function T = build_n_plus_table(recompute)
%BUILD_N_PLUS_TABLE  Fill n_plus/n_plus_table.csv for Halton and MAGSAT.
%
%   T = build_n_plus_table()
%   T = build_n_plus_table(recompute)
%
% Inputs
%   recompute : when true, recompute all entries; default false (use cache).
%
% Outputs
%   T : table of n_+ values written to n_plus/n_plus_table.csv.
%
% Notes
%   Iterates predefined Halton and MAGSAT grid sizes whose point_set/*.mat
%   files exist. Skips entries already cached unless recompute is true.

if nargin < 1
    recompute = false;
end

csv_file = n_plus_csv_file();
T = read_n_plus_csv(csv_file);

root = fileparts(fileparts(mfilename('fullpath')));
point_set_dir = fullfile(root, 'point_set');

grids = struct( ...
    'halton', [64, 90, 128, 180, 256, 360, 512, 724, 1024, 1448, 2048, 2896, 4096, 5792, 8192, 11585], ...
    'magsat', [128, 180, 256, 360, 512, 724, 1024, 1448, 2048, 2896, 4096, 5792, 8192, 10443]);

families = fieldnames(grids);
for fi = 1:numel(families)
    family = families{fi};
    for N = grids.(family)
        name = sprintf('%s%d', family, N);
        if ~isfile(fullfile(point_set_dir, [name, '.mat']))
            continue;
        end

        hit = T(T.point_set_name == string(name) & T.status == "ok", :);
        if ~recompute && ~isempty(hit) && isfinite(hit.n_plus(end))
            fprintf('Cached %s : n_+ = %d\n', name, hit.n_plus(end));
            continue;
        end

        fprintf('Computing %s ... ', name);
        t0 = tic;
        try
            n_plus = compute_n_plus(name);
            status = "ok";
            fprintf('n_+ = %d (%.1fs)\n', n_plus, toc(t0));
        catch ME
            n_plus = NaN;
            status = "failed";
            fprintf('FAILED (%s)\n', ME.message);
        end

        row = table(string(family), N, string(name), n_plus, status, ...
            string(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss')), ...
            'VariableNames', T.Properties.VariableNames);
        T(T.point_set_name == string(name), :) = [];
        T = [T; row]; %#ok<AGROW>
        writetable(T, csv_file);
    end
end

T = sortrows(T, {'family', 'N'});
print_table(T, csv_file);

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

function print_table(T, csv_file)
fprintf('\n%-8s %6s  %-16s  %4s\n', 'family', 'N', 'point_set_name', 'n_+');
fprintf('%s\n', repmat('-', 1, 42));
for i = 1:height(T)
    if T.status(i) ~= "ok" || ~isfinite(T.n_plus(i))
        continue;
    end
    fprintf('%-8s %6d  %-16s  %4d\n', ...
        char(T.family(i)), T.N(i), char(T.point_set_name(i)), T.n_plus(i));
end
fprintf('\nSaved: %s\n\n', csv_file);
end
