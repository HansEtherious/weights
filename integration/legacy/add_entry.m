function entries = add_entry(json_file, func_name, category, exact_integral)
%ADD_ENTRY  Add or update one or many entries in exact_integrals.json.
%
%   entries = add_entry(json_file, func_name, category, exact_integral)
%   entries = add_entry([], func_name, category, exact_integral)
%
% Inputs
%   json_file      : target json path; empty defaults to integration/exact_integrals.json
%   func_name      : char/string or cellstr/string array of function names
%   category       : char/string or cellstr/string array of categories
%   exact_integral : numeric scalar or numeric vector of exact integrals

if nargin < 4
    error('add_entry:NotEnoughInputs', ...
        'Usage: add_entry(json_file, func_name, category, exact_integral).');
end

if isempty(json_file)
    json_file = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'exact_integrals.json');
end
json_file = char(json_file);

func_list = normalizeTextList(func_name, 'func_name');
cat_list = normalizeTextList(category, 'category');
int_list = normalizeNumericList(exact_integral);

n = numel(func_list);
if numel(cat_list) ~= n || numel(int_list) ~= n
    error('add_entry:LengthMismatch', ...
        'func_name, category, and exact_integral must have the same number of elements.');
end

entries = loadEntries(json_file);

for k = 1:n
    new_entry = struct( ...
        'func_name', func_list{k}, ...
        'category', cat_list{k}, ...
        'exact_integral', int_list(k));

    if isempty(entries)
        match_idx = [];
    else
        existing_names = arrayfun(@(s) char(s.func_name), entries, 'UniformOutput', false);
        match_idx = find(strcmp(existing_names, func_list{k}), 1, 'first');
    end

    if isempty(match_idx)
        entries(end+1, 1) = new_entry; %#ok<AGROW>
    else
        entries(match_idx) = new_entry;
    end
end

writeEntries(json_file, entries);
end

function entries = loadEntries(json_file)
if isfile(json_file)
    raw = fileread(json_file);
    if strlength(string(strtrim(raw))) == 0
        entries = emptyEntries();
    else
        decoded = jsondecode(raw);
        if isempty(decoded)
            entries = emptyEntries();
        else
            entries = decoded;
        end
    end
else
    entries = emptyEntries();
end

if ~isstruct(entries)
    error('add_entry:InvalidJson', 'JSON file must decode to a struct array.');
end

required = {'func_name', 'category', 'exact_integral'};
for i = 1:numel(required)
    if ~isempty(entries) && ~isfield(entries, required{i})
        error('add_entry:InvalidJson', ...
            'Existing JSON is missing required field "%s".', required{i});
    end
end

for i = 1:numel(entries)
    if ~(ischar(entries(i).func_name) || isstring(entries(i).func_name))
        error('add_entry:InvalidJson', 'Existing func_name must be char/string.');
    end
    if ~(ischar(entries(i).category) || isstring(entries(i).category))
        error('add_entry:InvalidJson', 'Existing category must be char/string.');
    end
    if ~isnumeric(entries(i).exact_integral) || ~isscalar(entries(i).exact_integral)
        error('add_entry:InvalidJson', 'Existing exact_integral must be numeric scalar.');
    end
end
end

function writeEntries(json_file, entries)
json_text = jsonencode(entries, 'PrettyPrint', true);
fid = fopen(json_file, 'w');
if fid < 0
    error('add_entry:CannotWrite', 'Unable to open JSON file for writing: %s', json_file);
end
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', json_text);
end

function entries = emptyEntries()
entries = struct('func_name', {}, 'category', {}, 'exact_integral', {});
entries = reshape(entries, 0, 1);
end

function out = normalizeTextList(value, label)
if ischar(value) || (isstring(value) && isscalar(value))
    out = {char(value)};
    return;
end

if isstring(value)
    out = cellstr(value(:));
    return;
end

if iscell(value)
    if ~all(cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)), value))
        error('add_entry:InvalidTextList', '%s entries must be char/string.', label);
    end
    out = cellfun(@char, value(:), 'UniformOutput', false);
    return;
end

error('add_entry:InvalidTextList', '%s must be char/string or list of char/string.', label);
end

function out = normalizeNumericList(value)
if ~isnumeric(value)
    error('add_entry:InvalidExactIntegral', ...
        'exact_integral must be numeric scalar or numeric vector.');
end

if isscalar(value)
    out = value;
else
    out = value(:);
end
end
