%INIT  Add repository folders to the MATLAB path.
%
% Usage
%   Run once at the start of a session from the repository root:
%     init
%
% Notes
%   Adds the repository tree via genpath, then removes legacy test_function
%   and integration/legacy paths when those folders exist.

currentDir = fileparts(mfilename('fullpath'));

addpath(genpath(currentDir));

fprintf('Workspace initialized. Added to path:\n');
fprintf('%s\n', currentDir);

clear currentDir;