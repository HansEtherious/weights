function mz = mz_l2(w, point_set_name, m, varargin)
%MZ_L2  Compatibility wrapper for mz_constants_sweep / mz_tdesign_hierarchy.
%
%   mz = mz_l2(w, point_set_name, m)
%   mz = mz_l2(..., 'IncludeL1', true, 'IncludeL1L2', true)
%
%   Preserves the legacy field layout expected by those two experiments:
%     A, B       : eigenvalues of Y diag(|w|) Y' (general / condition family)
%     A_prime, B_prime, eta : L2 MZ inequality constants (new A, B, eta)
%     optional L1 / L1--L2 fields
%
%   Prefer l2_mz_const / l2_mz_condition in new code.

p = inputParser;
p.FunctionName = 'mz_l2';
addParameter(p, 'IncludeL1', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'IncludeL1L2', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'ReferencePointCount', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'L1MaxIter', 8, @(x) isscalar(x) && x >= 1);
addParameter(p, 'L1NumStarts', 4, @(x) isscalar(x) && x >= 1);
addParameter(p, 'L1SmoothingEpsilon', 1e-6, @(x) isscalar(x) && x > 0);
addParameter(p, 'L1ManoptSolver', 'conjugategradient', @(x) ischar(x) || isstring(x));
addParameter(p, 'L12MaxIter', 30, @(x) isscalar(x) && x >= 1);
addParameter(p, 'L12NumStarts', 8, @(x) isscalar(x) && x >= 1);
addParameter(p, 'L12ManoptSolver', 'conjugategradient', @(x) ischar(x) || isstring(x));
addParameter(p, 'L12SmoothingEpsilon', 1e-6, @(x) isscalar(x) && x > 0);
addParameter(p, 'Quiet', true, @(x) islogical(x) && isscalar(x));
addParameter(p, 'CvxSolver', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'Basis', [], @(x) isempty(x) || isnumeric(x));
parse(p, varargin{:});
opts = p.Results;

w = w(:);
if isempty(opts.Basis)
    Y = spharm(point_set_name, m);
else
    Y = opts.Basis;
end

G_abs = (Y .* abs(w)') * Y';
G_abs = (G_abs + G_abs') / 2;
e_abs = eig(G_abs);
mz.A = min(e_abs);
mz.B = max(e_abs);

[mz.A_prime, mz.B_prime, mz.eta] = l2_mz_const(w, point_set_name, m, 'Basis', Y);
mz.c = mz.B;
mz.degree = m;
mz.point_set_name = string(point_set_name);

mz.c1_lower = NaN;
mz.c1_status = "not_requested";
mz.c12_lower = NaN;
mz.c12_status = "not_requested";

if opts.IncludeL1
    l1 = l1_mz_const(w, point_set_name, m, ...
        'ReferencePointCount', opts.ReferencePointCount, ...
        'MaxIter', opts.L1MaxIter, ...
        'NumStarts', opts.L1NumStarts, ...
        'SmoothingEpsilon', opts.L1SmoothingEpsilon, ...
        'ManoptSolver', opts.L1ManoptSolver, ...
        'Quiet', opts.Quiet);
    mz.L1 = l1;
    mz.c1_lower = l1.lower;
    mz.c1_status = l1.status;
end

if opts.IncludeL1L2
    l12 = l1_l2_mz_const(w, point_set_name, m, ...
        'MaxIter', opts.L12MaxIter, ...
        'NumStarts', opts.L12NumStarts, ...
        'ManoptSolver', opts.L12ManoptSolver, ...
        'SmoothingEpsilon', opts.L12SmoothingEpsilon, ...
        'Quiet', opts.Quiet);
    mz.L1L2 = l12;
    mz.c12_lower = l12.lower;
    mz.c12_status = l12.status;
end

end
