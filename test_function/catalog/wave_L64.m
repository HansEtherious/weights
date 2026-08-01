function res = wave_L64(x, y, z)
%WAVE_L64  Plane wave cos(64 * n·x), n = [1,2,3]/sqrt(14).
res = plane_wave(64, [1; 2; 3] / sqrt(14), x, y, z);
end
