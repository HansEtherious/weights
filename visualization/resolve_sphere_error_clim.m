function e_clim = resolve_sphere_error_clim(err, cfg)
%RESOLVE_SPHERE_ERROR_CLIM  Shared log colour limits for sphere error panels.
%
%   e_clim = resolve_sphere_error_clim(err, cfg)
%
% Inputs
%   err : cell array of error arrays (one per method/panel)
%   cfg : optional struct with error_clim_floor_mode ('global_min' |
%         'max_method_min') and error_clim_floor_decade_shift
%
% Outputs
%   e_clim : [e_lo, e_hi] positive log colour limits

if nargin < 2
    cfg = struct();
end

all_e = cell2mat(cellfun(@(e) e(:), err, 'UniformOutput', false));
pos_e = all_e(isfinite(all_e) & all_e > 0);

method_mins = NaN(numel(err), 1);
method_p95 = NaN(numel(err), 1);
for i = 1:numel(err)
    ei = err{i}(:);
    pos = ei(isfinite(ei) & ei > 0);
    if ~isempty(pos)
        method_mins(i) = min(pos);
        method_p95(i) = quantile(pos, 0.95);
    end
end

floor_mode = 'max_method_min';
if isfield(cfg, 'error_clim_floor_mode') && strlength(string(cfg.error_clim_floor_mode)) > 0
    floor_mode = char(cfg.error_clim_floor_mode);
end

switch floor_mode
    case 'global_min'
        if isempty(pos_e)
            min_e = 1e-16;
        else
            min_e = min(pos_e);
        end
    case 'max_method_min'
        valid_mins = method_mins(isfinite(method_mins));
        if isempty(valid_mins)
            min_e = 1e-16;
        else
            min_e = max(valid_mins);
        end
    otherwise
        error('resolve_sphere_error_clim:InvalidFloorMode', ...
            'Unknown cfg.error_clim_floor_mode: %s', floor_mode);
end

ceiling_mode = 'max';
if isfield(cfg, 'error_clim_ceiling_mode') && strlength(string(cfg.error_clim_ceiling_mode)) > 0
    ceiling_mode = char(cfg.error_clim_ceiling_mode);
end

max_cap = inf;
if isfield(cfg, 'error_clim_max') && ~isempty(cfg.error_clim_max) ...
        && isfinite(cfg.error_clim_max) && cfg.error_clim_max > 0
    max_cap = cfg.error_clim_max;
end

headroom = 1.08;
if isfield(cfg, 'error_clim_headroom') && isfinite(cfg.error_clim_headroom) ...
        && cfg.error_clim_headroom > 1
    headroom = cfg.error_clim_headroom;
end

if isempty(pos_e)
    max_e = min(1e-2, max_cap);
else
    switch ceiling_mode
        case 'max'
            max_e = max(pos_e);
        case 'p95'
            valid_p95 = method_p95(isfinite(method_p95));
            if isempty(valid_p95)
                max_e = quantile(pos_e, 0.95);
            else
                max_e = max(valid_p95);
            end
        otherwise
            error('resolve_sphere_error_clim:InvalidCeilingMode', ...
                'Unknown cfg.error_clim_ceiling_mode: %s', ceiling_mode);
    end
    max_e = min(max_e * headroom, max_cap);
end

min_decades = 2;
if isfield(cfg, 'error_clim_min_decades') && isfinite(cfg.error_clim_min_decades) ...
        && cfg.error_clim_min_decades > 0
    min_decades = cfg.error_clim_min_decades;
end

if ~isfinite(min_e) || min_e <= 0
    min_e = 1e-16;
end
if max_e <= min_e
    max_e = min(min_e * 10^min_decades, max_cap);
end

% Lower the reference floor only when the ceiling is too close (widens log span).
ref_min = min_e;
if max_e > ref_min
    ref_min = min(ref_min, max_e / 10^min_decades);
end

floor_shift = 1;
if isfield(cfg, 'error_clim_floor_decade_shift') ...
        && isfinite(cfg.error_clim_floor_decade_shift)
    floor_shift = cfg.error_clim_floor_decade_shift;
end

switch floor_mode
    case 'global_min'
        % True global minimum: round down to the containing power of ten.
        % Positive floor_shift is ignored (that clench is for max_method_min).
        e_lo = 10^floor(log10(ref_min));
        if floor_shift < 0
            e_lo = e_lo * 10^floor_shift;
        end
    case 'max_method_min'
        e_lo = 10^floor(log10(ref_min));
        if floor_shift ~= 0
            e_lo = e_lo * 10^floor_shift;
        end
    otherwise
        error('resolve_sphere_error_clim:InvalidFloorMode', ...
            'Unknown cfg.error_clim_floor_mode: %s', floor_mode);
end

e_hi = max_e;
if e_hi <= e_lo
    e_hi = e_lo * 10^min_decades;
end
e_clim = [e_lo, e_hi];

end
