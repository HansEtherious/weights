function res = wave_L32(x, y, z)
%WAVE_L32  Plane wave cos(32 * n·x), n = [1,2,3]/sqrt(14).
res = plane_wave(32, [1; 2; 3] / sqrt(14), x, y, z);
end
