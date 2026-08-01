# Integration registry maintenance (deprecated from default path)

These scripts rebuild or validate `integration/exact_integrals.json`. They are
**not** used by the numerical experiment drivers; experiments read the committed
JSON via `resolve_test_functions` and `load_test_function` in `integration/`.

`init.m` excludes this folder from the default MATLAB path (like
`test_function/legacy`).

## Regenerating `exact_integrals.json`

```matlab
generate_catalog_wrappers();
generate_bl_decay_coeffs();
build_battery_registry();
verify_battery_registry();
rmpath(fullfile(pwd, 'integration', 'legacy'));
```

## Contents

| File | Role |
| --- | --- |
| `build_battery_registry.m` | Assemble and write `integration/exact_integrals.json` |
| `generate_catalog_wrappers.m` | Generate thin `test_function/catalog/*.m` wrappers |
| `generate_bl_decay_coeffs.m` | Write band-limited coefficient `.mat` files |
| `load_renka_integration_entries.m` | Load Renka metadata from `renka_integrals.json` |
| `add_entry.m` | Add or update individual registry entries |
| `closed_integral.m` | Closed-form reference integrals for the battery |
| `verify_battery_registry.m` | Smoke-check registry entries |
| `renka_integrals.json` | Exact integrals for Renka benchmark functions |
