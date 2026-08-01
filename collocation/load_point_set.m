function [out1, out2, out3] = load_point_set(point_set_name)
%LOAD_POINT_SET  Load sphere point-set data from point_set/*.mat.
%
%   d = load_point_set(point_set_name)
%   [theta, phi] = load_point_set(point_set_name)
%   [x, y, z] = load_point_set(point_set_name)
%
% Inputs
%   point_set_name : base name of the .mat file (without extension).
%
% Outputs
%   1 output  : d, Voronoi/reference weights (N-by-1).
%   2 outputs : theta, phi colatitude and azimuth (radians).
%   3 outputs : x, y, z Cartesian coordinates on S^2.
%
% Notes
%   The requested variables must be present in the corresponding .mat file.

    if isempty(point_set_name)
        error('load_point_set:PointSetNameRequired', ...
            'Name is required for load_point_set.');
    end

    baseFolder = fileparts(fileparts(mfilename('fullpath')));
    pointSetFolder = fullfile(baseFolder, 'point_set');
    pointSetFile = fullfile(pointSetFolder, strcat(char(point_set_name), '.mat'));
    if ~isfile(pointSetFile)
        error('load_point_set:PointSetNotFound', ...
            'Point set file not found: %s', pointSetFile);
    end

    S = load(pointSetFile, 'x', 'y', 'z', 'theta', 'phi', 'd');

    if nargout == 1
        if ~isfield(S, 'd')
            error('load_point_set:InvalidPointSet', ...
                'Point set file must contain variable d for 1-output mode.');
        end
        out1 = S.d(:);
    elseif nargout == 2
        if ~isfield(S, 'theta') || ~isfield(S, 'phi')
            error('load_point_set:InvalidPointSet', ...
                'Point set file must contain variables theta, phi for 2-output mode.');
        end
        out1 = S.theta(:);
        out2 = S.phi(:);
    elseif nargout == 3
        if ~isfield(S, 'x') || ~isfield(S, 'y') || ~isfield(S, 'z')
            error('load_point_set:InvalidPointSet', ...
                'Point set file must contain variables x, y, z for 3-output mode.');
        end
        out1 = S.x(:);
        out2 = S.y(:);
        out3 = S.z(:);
    else
        error('load_point_set:InvalidOutputCount', ...
            'load_point_set supports 1, 2 or 3 outputs.');
    end
end