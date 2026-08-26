# AVOID: Acoustic and Vibration Optimization of OGSE Waveforms

This repository provides the MATLAB code and analysis-ready input data used to reproduce the waveform-design and simulation results of the accompanying AVOID manuscript. The package is organized as independent cases: each case has one entry point for recomputing the X, Y, and Z optimizations and one for plotting the released reference waveforms.

## Requirements

*   MATLAB R2023b or later

*   Optimization Toolbox for recomputation with `fmincon`

*   An optional compatible SAFE installation for the PNS comparison scripts; see [external/SAFE\_DEPENDENCY.md](external/SAFE_DEPENDENCY.md)

## Quick start

Open an individual case under `examples/` and run one of the following scripts from MATLAB:

*   `plot_precomputed_results.m` reproduces the corresponding waveform and modeled-response figures from the released reference workspaces.

*   `run_optimization.m` recomputes all three gradient axes for that case. New outputs are written below `results/` and do not modify the released inputs.

The plotting scripts save editable `.fig`, `.png`, and `.pdf` files while keeping the MATLAB figure windows open.

## Independent optimization cases

*   `examples/acoustic/extreme_90hz`

*   `examples/acoustic/extreme_120hz`

*   `examples/acoustic/extreme_150hz`

*   `examples/vibration/extreme_90hz`

*   `examples/vibration/extreme_120hz`

*   `examples/vibration/extreme_150hz`

*   `examples/vibration/moderate_90hz`

*   `examples/vibration/moderate_120hz`

## Additional analysis scripts

*   `analyses/transfer_functions/plot_transfer_functions.m` plots the acoustic and vibration transfer functions used for modeling.

*   `analyses/chirp_inputs/plot_chirp_inputs.m` plots the scanner-sequence sweep excitation vectors and their single-sided spectra.

*   `analyses/bvalue_loss/export_table_s1.m` summarizes the released Y-axis b-values and their relative change.

*   `analyses/eddy_current/plot_moderate_90hz_eddy_current.m` performs the residual eddy-current analysis for the moderate 90 Hz vibration case.

*   `analyses/gradient_demand/plot_gradient_demand.m` evaluates the analytical gradient and slew demands of trapezoid-cosine OGSE waveforms.

*   `analyses/pns/plot_*_safe_pns.m` runs optional SAFE-based relative PNS comparisons.

## Included data

The `data/` directory contains the analysis-ready acoustic and vibration transfer functions, scanner-sequence sweep excitation vectors, and compact reference workspaces required by the scripts. The reference workspaces contain only the waveform, timing, inversion-sign, and b-value fields required for public reproduction; recomputation never overwrites them.

## Reproducibility check

Run `validation/validate_released_data.m` to confirm that every released reference workspace can be read and that its required waveform data are present.

## Citation

If you use this code or the released data, please cite:

> *Optimizing Oscillating Diffusion Gradients to Reduce Mechanical Vibration and Acoustic Noise on Ultra-High Gradient Scanners.* Magnetic Resonance in Medicine. <https://doi.org/10.1002/mrm.70580>

## License and Usage

This repository is provided for **academic research purposes only**.

Commercial use, clinical deployment, or redistribution requires prior permission from the authors.

## Acknowledgement

This work was inspired by the following projects:

*   CODE

*   ODGD

*   GrOpt toolbox

## Contact

We appreciate your interest in our work and welcome questions, feedback, and discussions related to this implementation.

Please feel free to contact:

**Xingzhou Chen**\
Email: <xingzhouchen@zju.edu.cn>; <starship24601@163.com>

## Scope

This release contains the code and analysis-ready data required for waveform design and simulation. It does not include raw acoustic or vibration recordings, image data, or third-party SAFE source code.
