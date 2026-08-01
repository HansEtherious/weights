# Renka / Franke test functions

Historical benchmarks from Renka (see paper references). These are **general-purpose**
test functions on the sphere — usable for hyperinterpolation, visualization, and
integration alike.

| File | Role |
|------|------|
| `franke.m` | Renka $f_1$ (Franke-type) |
| `renka2.m` | Renka $f_2$ |
| `renka3.m` | Renka $f_3$ |
| `renka4.m` | Gaussian bump |
| `renka5.m` | Gaussian bump (tighter) |

## Integration metadata

Exact surface integrals for the integration battery live separately in
`integration/legacy/renka_integrals.json`. They are **not** embedded in the function
files or in `build_battery_registry.m`.

To include Renka functions in the integration registry:

```matlab
addpath(fullfile(pwd, 'integration', 'legacy'));
build_battery_registry()   % reads integration/legacy/renka_integrals.json
```
