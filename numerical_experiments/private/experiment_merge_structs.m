function out = experiment_merge_structs(base, override)
%EXPERIMENT_MERGE_STRUCTS  Recursively merge experiment override structs.
%
%   out = experiment_merge_structs(base, override)
%
% Fields in override replace fields in base. Nested scalar structs are merged
% recursively so experiment overrides can target a single nested option.
%
% Inputs
%   base     : default configuration struct
%   override : struct whose fields override base (recursively for nested structs)

out = base;
fields = fieldnames(override);
for k = 1:numel(fields)
    f = fields{k};
    if isfield(out, f) && isstruct(out.(f)) && isstruct(override.(f))
        out.(f) = experiment_merge_structs(out.(f), override.(f));
    else
        out.(f) = override.(f);
    end
end

end
