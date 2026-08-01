function experiment_ensure_dirs(paths)
%EXPERIMENT_ENSURE_DIRS  Create experiment output directories if needed.
%
%   experiment_ensure_dirs(paths)
%
% Inputs
%   paths : cell array of directory paths to create when missing

for k = 1:numel(paths)
    if ~isfolder(paths{k})
        mkdir(paths{k});
    end
end

end
