function generate_catalog_wrappers()
%GENERATE_CATALOG_WRAPPERS  Create thin test_function/catalog/*.m wrappers.
%
%   generate_catalog_wrappers()
%
%   Idempotent helper for the integration battery. Safe to re-run.

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
catalog_dir = fullfile(root, 'test_function', 'catalog');
if ~isfolder(catalog_dir)
    mkdir(catalog_dir);
end

pole = '[1; 2; 3] / sqrt(14)';
rat_pole = '[1; 1; 2] / sqrt(6)';

zonal_degrees = [4, 8, 16, 32, 64];
for ell = zonal_degrees
    fname = sprintf('zonal_P%d.m', ell);
    body = sprintf([ ...
        'function res = zonal_P%d(x, y, z)\n' ...
        '%%ZONAL_P%d  Zonal Legendre test function, degree %d.\n' ...
        'res = zonal_legendre(%d, x, y, z);\n' ...
        'end\n'], ell, ell, ell, ell);
    write_if_changed(fullfile(catalog_dir, fname), body);
end

alphas = [0.5, 1, 1.5, 2, 3, 4];
for alpha = alphas
    name = alpha_to_name(alpha);
    body = sprintf([ ...
        'function res = %s(x, y, z)\n' ...
        '%%%s  Zonal power law |z|^%.1f.\n' ...
        'res = abs_z_power(%g, x, y, z);\n' ...
        'end\n'], name, upper(name), alpha, alpha);
    write_if_changed(fullfile(catalog_dir, [name, '.m']), body);
end

lambdas = [8, 16, 32, 48, 64];
for lambda = lambdas
    fname = sprintf('wave_L%d.m', lambda);
    body = sprintf([ ...
        'function res = wave_L%d(x, y, z)\n' ...
        '%%WAVE_L%d  Plane wave cos(%d * n·x), n = [1,2,3]/sqrt(14).\n' ...
        'res = plane_wave(%d, %s, x, y, z);\n' ...
        'end\n'], lambda, lambda, lambda, lambda, pole);
    write_if_changed(fullfile(catalog_dir, fname), body);
end

harmonics = [16, 16; 16, 8];
for i = 1:size(harmonics, 1)
    ell = harmonics(i, 1);
    k = harmonics(i, 2);
    fname = sprintf('harmonic_Y%d_%d.m', ell, k);
    body = sprintf([ ...
        'function res = harmonic_Y%d_%d(x, y, z)\n' ...
        '%%HARMONIC_Y%d_%d  Spherical harmonic Y_{%d,%d}.\n' ...
        'res = sph_harmonic(%d, %d, x, y, z);\n' ...
        'end\n'], ell, k, ell, k, ell, k, ell, k);
    write_if_changed(fullfile(catalog_dir, fname), body);
end

rational_params = [2, 3];
for a = rational_params
    name = sprintf('rational_a%d', a);
    body = sprintf([ ...
        'function res = %s(x, y, z)\n' ...
        '%%%s  Rational 1/(a - n·x) with a=%g, pole [1,1,2]/sqrt(6).\n' ...
        'res = rational_pole(%g, %s, x, y, z);\n' ...
        'end\n'], name, upper(name), a, a, rat_pole);
    write_if_changed(fullfile(catalog_dir, [name, '.m']), body);
end

L_values = [8, 16, 32];
for L = L_values
    fname = sprintf('bl_decay_L%d.m', L);
    body = sprintf([ ...
        'function res = bl_decay_L%d(x, y, z)\n' ...
        '%%BL_DECAY_L%d  Sectorial SH sum, rho=1/2, L=%d, zero mean.\n' ...
        'persistent coeff_table;\n' ...
        'if isempty(coeff_table)\n' ...
        '    coeff_dir = fullfile(fileparts(mfilename(''fullpath'')), ''..'', ''coeffs'');\n' ...
        '    data = load(fullfile(coeff_dir, ''bl_decay_L%d.mat''), ''coeff_table'');\n' ...
        '    coeff_table = data.coeff_table;\n' ...
        'end\n' ...
        'res = bandlimited_sum(coeff_table, x, y, z);\n' ...
        'end\n'], L, L, L, L);
    write_if_changed(fullfile(catalog_dir, fname), body);
end

fprintf('Catalog wrappers up to date in %s\n', catalog_dir);

end

function name = alpha_to_name(alpha)
if alpha == floor(alpha)
    name = sprintf('sobolev_a%d', alpha);
else
    name = sprintf('sobolev_a%s', strrep(num2str(alpha, '%.1f'), '.', 'p'));
end
end

function write_if_changed(path, body)
if isfile(path)
    existing = fileread(path);
    if strcmp(existing, body)
        return;
    end
end
fid = fopen(path, 'w');
if fid < 0
    error('generate_catalog_wrappers:WriteFailed', 'Could not write %s', path);
end
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, '%s', body);
end
