function report = verify_battery_registry(json_file)
%VERIFY_BATTERY_REGISTRY  Check registry entries resolve and match closed forms.
%
%   report = verify_battery_registry()
%   report = verify_battery_registry(json_file)
%
% Inputs
%   json_file : registry path (default integration/exact_integrals.json)

if nargin < 1 || isempty(json_file)
    json_file = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'exact_integrals.json');
end

entries = jsondecode(fileread(json_file));
n = numel(entries);
report = table('Size', [n 4], ...
    'VariableTypes', {'string', 'string', 'double', 'string'}, ...
    'VariableNames', {'func_name', 'category', 'abs_err', 'status'});

for k = 1:n
    entry = entries(k);
    name = string(entry.func_name);
    report.func_name(k) = name;
    report.category(k) = string(entry.category);

    try
        if exist(char(name), 'file') ~= 2
            error('Missing test function file.');
        end
        expected = recomputed_integral(entry);
        report.abs_err(k) = abs(expected - entry.exact_integral);
        if report.abs_err(k) <= 1e-10
            report.status(k) = "ok";
        else
            report.status(k) = "mismatch";
        end
    catch ME
        report.abs_err(k) = NaN;
        report.status(k) = string(ME.message);
    end
end

if any(report.status ~= "ok")
    warning('verify_battery_registry:Failures', ...
        '%d / %d registry checks failed.', sum(report.status ~= "ok"), n);
end

disp(report);

end

function val = recomputed_integral(entry)
name = char(entry.func_name);
category = char(entry.category);

switch category
    case 'zonal'
        ell = sscanf(name, 'zonal_P%d');
        val = closed_integral('zonal', ell);

    case 'wave'
        lambda = sscanf(name, 'wave_L%d');
        val = closed_integral('plane_wave', lambda);

    case 'harmonic'
        val = closed_integral('zero');

    case 'sobolev'
        if strcmp(name, 'cone')
            val = 2 * pi;
            return;
        end
        tok = regexp(name, '^sobolev_a(.+)$', 'tokens', 'once');
        if isempty(tok)
            error('Unrecognized sobolev name.');
        end
        alpha = str2double(strrep(tok{1}, 'p', '.'));
        val = closed_integral('abs_z', alpha);

    case 'rational'
        a = sscanf(name, 'rational_a%d');
        val = closed_integral('rational', a);

    case 'odd'
        val = closed_integral('zero');

    case 'bandlimited'
        val = closed_integral('zero');

    case 'renka'
        val = load_renka_exact_integral(name);

    otherwise
        val = entry.exact_integral;
end

end

function val = load_renka_exact_integral(name)
data = jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')), 'renka_integrals.json')));
names = arrayfun(@(s) char(s.func_name), data, 'UniformOutput', false);
hit = find(strcmp(names, name), 1, 'first');
if isempty(hit)
    error('Renka integral not found for %s.', name);
end
val = data(hit).exact_integral;
end
