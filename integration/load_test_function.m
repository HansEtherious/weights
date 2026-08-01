function fh = load_test_function(func_name)
%LOAD_TEST_FUNCTION  Resolve a registry function name to an S^2 evaluator.
%
%   fh = load_test_function(func_name)
%
% Inputs
%   func_name : name matching a .m file on the MATLAB path (test_function/catalog).
%
% Outputs
%   fh : function handle @(x,y,z) suitable for Quadrature.integrate.

if nargin < 1 || strlength(string(func_name)) == 0
    error('load_test_function:NameRequired', 'Function name is required.');
end

name = char(func_name);
if exist(name, 'file') ~= 2
    error('load_test_function:NotFound', ...
        'No test function on path: %s', name);
end

fh = str2func(name);

end
