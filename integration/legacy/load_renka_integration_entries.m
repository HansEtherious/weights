function entries = load_renka_integration_entries()
%LOAD_RENKA_INTEGRATION_ENTRIES  Renka entries for the integration battery.
%
%   Reads integration/legacy/renka_integrals.json and verifies each function exists
%   under test_function/renka/.

json_file = fullfile(fileparts(mfilename('fullpath')), 'renka_integrals.json');
if ~isfile(json_file)
    error('load_renka_integration_entries:MissingFile', ...
        'Renka integration metadata not found: %s', json_file);
end

data = jsondecode(fileread(json_file));
entries = struct('func_name', {}, 'category', {}, 'exact_integral', {});

for k = 1:numel(data)
    name = char(data(k).func_name);
    func_file = locate_renka_function(name);
    if isempty(func_file)
        error('load_renka_integration_entries:MissingFunction', ...
            'Renka test function not found: %s (expected under test_function/renka/)', name);
    end

    entries(k, 1) = struct( ...
        'func_name', name, ...
        'category', 'renka', ...
        'exact_integral', data(k).exact_integral);
end

end

function func_file = locate_renka_function(name)
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
candidates = { ...
    fullfile(root, 'test_function', 'renka', [name, '.m']), ...
    fullfile(root, 'test_function', [name, '.m']) ...
};
func_file = '';
for k = 1:numel(candidates)
    if isfile(candidates{k})
        func_file = candidates{k};
        return;
    end
end
end
