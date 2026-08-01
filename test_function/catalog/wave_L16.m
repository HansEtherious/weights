function res = wave_L16(x, y, z)
%WAVE_L16  Plane wave cos(16 * n·x), n = [1,2,3]/sqrt(14).
res = plane_wave(16, [1; 2; 3] / sqrt(14), x, y, z);
end
