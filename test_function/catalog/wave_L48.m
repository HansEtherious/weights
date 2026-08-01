function res = wave_L48(x, y, z)
%WAVE_L48  Plane wave cos(48 * n·x), n = [1,2,3]/sqrt(14).
res = plane_wave(48, [1; 2; 3] / sqrt(14), x, y, z);
end
