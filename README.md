# Passivity_Limitation

Data and code of the article "Relative-Degree 'Wall' Restricts Passivity-Based Stability Analysis in Inverter-Dominant Grids"

This source code repository accompanies the following paper:

> X. Peng, Z. Li, X. Ru, X. Chen, and F. Liu, "Relative-Degree 'Wall' Restricts Passivity-Based Stability Analysis in Inverter-Dominant Grids," *IEEE Transactions on Power Systems*, 2026.

The full paper and the source code can be found at: https://github.com/lingo01/Passivity_Limitation

For any questions or uses of the source codes, please feel free to contact the first author, Xiaoyu Peng (pengxy19@tsinghua.org.cn), and the corresponding author, Feng Liu (lfeng@mail.tsinghua.edu.cn).

**CITATION**: If you use this code in your work, whether directly or indirectly, please cite the above paper.

**LICENSE**: This work is licensed under the MIT License. See the [LICENSE](LICENSE) file in the repository for details.


# Introduction to the source code

All code is written in `MATLAB` and can be run directly in `MATLAB 2018a` or later versions.

This repository provides the implementation for generating the main figures in the paper, enabling reproduction of the results. Each script corresponds to a specific figure as detailed below.


## Code-Figure Correspondence

| Figure in Paper | MATLAB Script           | Description                                      |
|-----------------|------------------------|--------------------------------------------------|
| Fig.2(a)-(b)    | `main_Nyquist.m`       | (a): Nyquist plots of device dynamics with different relative degrees. (b): transformed transfer function with dynamic-operator-based passivization |
| Fig.2(c)        | `main_tf_polar_scr.m`  | Passivity analysis of equivalent open-loop transfer functions under different short-circuit ratios |
| Fig.2(d)        | `main_transient.m` | Electromagnetic transient simulation results of grid-forming inverters under short-circuit ratios |


## How to Generate Each Figure

To reproduce a figure from the paper, simply run the corresponding `.m` script in MATLAB. For example, to generate Figure 2(a)-(b), run:

```matlab
main_Nyquist
```

To generate Figure 2(c), run:

```matlab
main_tf_polar_scr
```

Each script will generate the figure as shown in the paper. Some scripts may also print intermediate operating-point information in the MATLAB command window.

### Supporting Functions

The following supporting function files are required and should be present in the same directory:

- `setting_params`
- `calc_equilibrium`
- `calc_dynamics`
- `func_numerical_Jacobi`
- `calc_power`
- `calc_device_tf_polar`
- `calc_network_H`

These functions are called by the main scripts to compute equilibria, simulate transient dynamics, construct transfer functions, and evaluate network models.


## Requirements

-  `MATLAB 2018a`  or newer version.
- Control System Toolbox of MATLAB software for calling `tf`, `ss`, `bode`, `nyquist`, `freqresp`, and `minreal`.
- Optimization Toolbox of MATLAB software for calling `fsolve` and `optimoptions`.


## Notes

- The code is organized for clarity and reproducibility of the paper's results.
- All figures are generated using default parameters as in the paper. You may adjust parameters in the scripts for further exploration.


## Reproducing the Article

To reproduce the main results and figures:

1. Ensure all `.m` files are in the same directory.
2. Open MATLAB and set the working directory to this folder.
3. Run each script as listed in the table above to generate the corresponding figure.
