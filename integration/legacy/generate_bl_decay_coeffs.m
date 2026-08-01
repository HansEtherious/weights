function coeff_files = generate_bl_decay_coeffs()
%GENERATE_BL_DECAY_COEFFS  Build deterministic sectorial decay coefficient tables.
%
%   coeff_files = generate_bl_decay_coeffs()
%
%   Pattern: c_{l,l} = rho^l for l = 1..L, c_{0,0} = 0 (zero mean).
%   Writes test_function/coeffs/bl_decay_L{L}.mat for L in {8, 16, 32}.

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
coeff_dir = fullfile(root, 'test_function', 'coeffs');
if ~isfolder(coeff_dir)
    mkdir(coeff_dir);
end

rho = 0.75;
L_values = [8, 16, 32];
coeff_files = cell(numel(L_values), 1);

for idx = 1:numel(L_values)
    L = L_values(idx);
    coeff_table = struct('l', {}, 'k', {}, 'c', {});
    coeff_table(1) = struct('l', 0, 'k', 0, 'c', 0);
    for ell = 1:L
        coeff_table(end + 1) = struct('l', ell, 'k', ell, 'c', rho ^ ell); %#ok<AGROW>
    end

    meta = struct('rho', rho, 'L', L, 'pattern', 'sectorial_decay', ...
        'notes', 'c_{l,l} = rho^l, c_{0,0} = 0');
    out_path = fullfile(coeff_dir, sprintf('bl_decay_L%d.mat', L));
    save(out_path, 'coeff_table', 'meta', '-v7.3');
    coeff_files{idx} = out_path;
end

fprintf('Wrote %d coefficient files to %s\n', numel(coeff_files), coeff_dir);

end
