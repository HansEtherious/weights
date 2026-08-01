# Weight Collocation

MATLAB codes for the numerical experiments in the following two papers:

- **An Optimization Approach to Weight Collocation for Scattered Spherical Data**
- **From Pólya's Conditions to a Complete Characterization of the $L^2$ Convergence of Hyperinterpolation on the Unit Sphere**

Authors: Congpei An, Xiannan Hu, Xiaoming Yuan.

## Repository Layout

- `collocation/`: weight collocation — quadrature construction, recovery, and the `Quadrature` class.
- `n_plus/`: critical exactness degree $n_+$ (lookup, table builder, `resolve_n_plus`).
- `MZ/`: L2 MZ inequality (`l2_mz_const`: $A$, $B$, $\eta$), L2 MZ condition (`l2_mz_condition`: $c$), and L1 / L1--L2 estimates.
- `point_generation/`: generators and geometry utilities for test point sets.
- `point_set/`: saved point-set data used by the experiments.
- `integration/`: test-function registry and loaders for numerical integration experiments (`exact_integrals.json`, `resolve_test_functions`, `load_test_function`).
- `hyperinterpolation/`: spherical hyperinterpolation and error norms.
- `numerical_experiments/`: executable experiment drivers; outputs go under `numerical_experiments/results/` (git-ignored).
- `visualization/`: shared plotting and figure-export helpers.
- External MATLAB packages (vendored under `third_party/`):
  - `eq_sphere_partitions`: [Recursive Zonal Equal Area sphere partitioning (cr. Paul Leopardi)](https://github.com/penguian/eq_sphere_partitions)
  - `sphere_voronoi`: [Spherical Voronoi partitions (cr. John Burkardt)](https://people.sc.fsu.edu/~jburkardt/m_src/sphere_voronoi/sphere_voronoi.html)
  - `slepian_alpha`: [Spherical harmonics and Slepian functions (cr. Simons, Dahlen & Wieczorek)](https://ww2.mathworks.cn/matlabcentral/fileexchange/71416-slepian_alpha)

## Quick Start

Simply initialize the MATLAB path from the repository root:

```matlab
init
```

## Requirements

- MATLAB
- CVX, with MOSEK recommended.
- Manopt (optional; used by the computation of the L1 and L1-L2 MZ constants)

## License

This repository is licensed under [Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0)](https://creativecommons.org/licenses/by-nc-sa/4.0/).
