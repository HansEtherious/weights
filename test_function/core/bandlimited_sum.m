function res = bandlimited_sum(coeff_table, x, y, z)
%BANDLIMITED_SUM  Evaluate fixed SH expansion on S^2.
%
%   res = bandlimited_sum(coeff_table, x, y, z)
%
% Inputs
%   coeff_table : struct array with fields l, k, c
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : sum of c * Y_{l,k}(x)

res = zeros(numel(x), 1);
for i = 1:numel(coeff_table)
    entry = coeff_table(i);
    if entry.c ~= 0
        res = res + entry.c * sph_harmonic(entry.l, entry.k, x, y, z);
    end
end

end
