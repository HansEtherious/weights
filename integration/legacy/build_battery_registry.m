function entries = build_battery_registry(json_file)
%BUILD_BATTERY_REGISTRY  Write integration/exact_integrals.json for the battery.
%
%   entries = build_battery_registry()
%   entries = build_battery_registry(json_file)
%
%   Rebuilds the registry from closed-form integrals. Run after:
%     generate_catalog_wrappers()
%     generate_bl_decay_coeffs()
%
% Inputs
%   json_file : output path (default integration/exact_integrals.json)

if nargin < 1 || isempty(json_file)
    json_file = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'exact_integrals.json');
end

entries = [ ...
    load_renka_integration_entries(); ...
    zonal_entries(); ...
    wave_entries(); ...
    harmonic_entries(); ...
    sobolev_entries(); ...
    rational_entries(); ...
    odd_entries(); ...
    bandlimited_entries() ...
];

writeEntries(json_file, entries);
fprintf('Wrote %d registry entries to %s\n', numel(entries), json_file);

end

function entries = zonal_entries()
degrees = [4, 8, 16, 32, 64];
entries = struct('func_name', {}, 'category', {}, 'exact_integral', {});
for k = 1:numel(degrees)
    ell = degrees(k);
    entries(k, 1) = struct( ...
        'func_name', sprintf('zonal_P%d', ell), ...
        'category', 'zonal', ...
        'exact_integral', closed_integral('zonal', ell));
end
end

function entries = wave_entries()
lambdas = [8, 16, 32, 48, 64];
entries = struct('func_name', {}, 'category', {}, 'exact_integral', {});
for k = 1:numel(lambdas)
    lambda = lambdas(k);
    entries(k, 1) = struct( ...
        'func_name', sprintf('wave_L%d', lambda), ...
        'category', 'wave', ...
        'exact_integral', closed_integral('plane_wave', lambda));
end
end

function entries = harmonic_entries()
pairs = [16, 16; 16, 8];
entries = struct('func_name', {}, 'category', {}, 'exact_integral', {});
for k = 1:size(pairs, 1)
    ell = pairs(k, 1);
    m = pairs(k, 2);
    entries(k, 1) = struct( ...
        'func_name', sprintf('harmonic_Y%d_%d', ell, m), ...
        'category', 'harmonic', ...
        'exact_integral', closed_integral('zero'));
end
end

function entries = sobolev_entries()
alphas = [0.5, 1, 1.5, 2, 3, 4];
entries = struct('func_name', {}, 'category', {}, 'exact_integral', {});
for k = 1:numel(alphas)
    alpha = alphas(k);
    entries(k, 1) = struct( ...
        'func_name', alpha_to_name(alpha), ...
        'category', 'sobolev', ...
        'exact_integral', closed_integral('abs_z', alpha));
end
entries(end + 1, 1) = struct( ...
    'func_name', 'cone', ...
    'category', 'sobolev', ...
    'exact_integral', 2 * pi);
end

function entries = rational_entries()
params = [2, 3];
entries = struct('func_name', {}, 'category', {}, 'exact_integral', {});
for k = 1:numel(params)
    a = params(k);
    entries(k, 1) = struct( ...
        'func_name', sprintf('rational_a%d', a), ...
        'category', 'rational', ...
        'exact_integral', closed_integral('rational', a));
end
end

function entries = odd_entries()
names = {'odd1', 'odd2', 'odd3'};
entries = struct('func_name', {}, 'category', {}, 'exact_integral', {});
for k = 1:numel(names)
    if exist(names{k}, 'file') ~= 2
        error('build_battery_registry:MissingOdd', ...
            'Odd test function not on path: %s (expected under test_function/odd/)', names{k});
    end
    entries(k, 1) = struct( ...
        'func_name', names{k}, ...
        'category', 'odd', ...
        'exact_integral', closed_integral('zero'));
end
end

function entries = bandlimited_entries()
L_values = [8, 16, 32];
entries = struct('func_name', {}, 'category', {}, 'exact_integral', {});
for k = 1:numel(L_values)
    L = L_values(k);
    entries(k, 1) = struct( ...
        'func_name', sprintf('bl_decay_L%d', L), ...
        'category', 'bandlimited', ...
        'exact_integral', closed_integral('zero'));
end
end

function name = alpha_to_name(alpha)
if alpha == floor(alpha)
    name = sprintf('sobolev_a%d', alpha);
else
    name = sprintf('sobolev_a%s', strrep(num2str(alpha, '%.1f'), '.', 'p'));
end
end

function writeEntries(json_file, entries)
json_text = jsonencode(entries, 'PrettyPrint', true);
fid = fopen(json_file, 'w');
if fid < 0
    error('build_battery_registry:CannotWrite', 'Unable to write %s', json_file);
end
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', json_text);
end
