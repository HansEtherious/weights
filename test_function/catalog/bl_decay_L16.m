function res = bl_decay_L16(x, y, z)
%BL_DECAY_L16  Sectorial SH sum, rho=1/2, L=16, zero mean.
persistent coeff_table;
if isempty(coeff_table)
    coeff_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'coeffs');
    data = load(fullfile(coeff_dir, 'bl_decay_L16.mat'), 'coeff_table');
    coeff_table = data.coeff_table;
end
res = bandlimited_sum(coeff_table, x, y, z);
end
