function [subset, func_names] = resolve_test_functions(cfg)
%RESOLVE_TEST_FUNCTIONS  Select test functions from exact_integrals.json.
%
%   [subset, func_names] = resolve_test_functions(cfg)
%
% Inputs
%   cfg : experiment config struct. Selection fields (first match wins):
%         cfg.test_categories — cell of category strings, e.g. {'renka','zonal'}.
%         cfg.test_functions  — 'all' or cell of function names.
%         cfg.input.exact_integrals_json — path to registry JSON (optional).
%
% Outputs
%   subset     : struct array of matching registry entries.
%   func_names : cellstr of function names in the same order.

json_file = cfg.input.exact_integrals_json;
if ~isfield(cfg, 'input') || ~isfield(cfg.input, 'exact_integrals_json')
    json_file = fullfile(fileparts(mfilename('fullpath')), 'exact_integrals.json');
end

if ~isfile(json_file)
    error('resolve_test_functions:RegistryNotFound', ...
        'Exact integrals registry not found: %s', json_file);
end

decoded = jsondecode(fileread(json_file));
all_names = arrayfun(@(s) string(s.func_name), decoded, 'UniformOutput', true);
all_cats = arrayfun(@(s) string(s.category), decoded, 'UniformOutput', true);

if isfield(cfg, 'test_categories') && ~isempty(cfg.test_categories)
    requested_cats = string(cfg.test_categories);
    keep = ismember(all_cats, requested_cats);
    if ~any(keep)
        error('resolve_test_functions:EmptyCategoryFilter', ...
            'No registry entries match categories: %s', strjoin(requested_cats, ', '));
    end
elseif isfield(cfg, 'test_functions') && (ischar(cfg.test_functions) || ...
        (isstring(cfg.test_functions) && isscalar(cfg.test_functions)))
    if lower(string(cfg.test_functions)) == "all"
        keep = true(size(all_names));
    else
        error('resolve_test_functions:InvalidTestFunctions', ...
            'cfg.test_functions must be ''all'' or a cell array of function names.');
    end
elseif isfield(cfg, 'test_functions') && ~isempty(cfg.test_functions)
    requested = string(cfg.test_functions);
    keep = false(size(all_names));
    for idx = 1:numel(requested)
        hit = find(all_names == requested(idx), 1, 'first');
        if isempty(hit)
            error('resolve_test_functions:MissingFunction', ...
                'Missing exact integral for function: %s', requested(idx));
        end
        keep(hit) = true;
    end
else
    keep = true(size(all_names));
end

subset = decoded(keep);
func_names = cellstr(all_names(keep));

end
