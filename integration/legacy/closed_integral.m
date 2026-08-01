function I = closed_integral(kind, param)
%CLOSED_INTEGRAL  Closed-form surface integrals for battery entries.
%
%   I = closed_integral('zonal', degree)
%   I = closed_integral('abs_z', alpha)
%   I = closed_integral('plane_wave', lambda)
%   I = closed_integral('rational', a)
%   I = closed_integral('zero')
%
% Inputs
%   kind  : 'zonal' | 'abs_z' | 'plane_wave' | 'rational' | 'zero'
%   param : kind-specific parameter (degree, alpha, lambda, or pole location a)

switch lower(char(kind))
    case 'zonal'
        ell = param;
        if ell <= 0
            I = 4 * pi;
        else
            % P_l(n·x) has zero mean on S^2 for l > 0 (Legendre P_l, P_l(1)=1).
            I = 0;
        end

    case 'abs_z'
        alpha = param;
        if alpha <= -1
            error('closed_integral:InvalidAlpha', 'Require alpha > -1.');
        end
        I = 4 * pi / (alpha + 1);

    case 'plane_wave'
        lambda = param;
        if abs(lambda) < eps
            I = 4 * pi;
        else
            I = 4 * pi * sin(lambda) / lambda;
        end

    case 'rational'
        a = param;
        if a <= 1
            error('closed_integral:InvalidPole', 'Require a > 1 for pole-free rational.');
        end
        I = 2 * pi * log((a + 1) / (a - 1));

    case 'zero'
        I = 0;

    otherwise
        error('closed_integral:UnknownKind', 'Unknown integral kind: %s', kind);
end

end
