# Two-Heater Temperature Control

A MIMO temperature-control project for a two-heater thermal system. The repository contains MATLAB scripts, a Simulink/Simscape model, and selected result figures.

## Repository structure

- `matlab/TwoHeaterTemperatureControl.m` — nonlinear model, equilibrium calculation, linearization, controllability/observability, pole-placement controller, observer, and LQR analysis.
- `matlab/Step9_Simscape.m` — setup and analysis script for the Simscape verification stage.
- `simulink/TwoHeater_Simscape.slx` — high-fidelity two-heater thermal model.
- `results/figures/` — selected plots generated during the MATLAB analysis.

## Requirements

- MATLAB
- Control System Toolbox
- Simulink
- Simscape
- Simscape Foundation / Thermal components used by the model

## Getting started

1. Clone or download this repository.
2. Open MATLAB and set the current folder to the repository root.
3. Add the `matlab` folder to the MATLAB path.
4. Run `TwoHeaterTemperatureControl.m` for the analytical design stages.
5. Open `simulink/TwoHeater_Simscape.slx` for the thermal-network model. Run `Step9_Simscape.m` from the repository root after checking the workspace variables and model settings.

## Model overview

The plant consists of two interacting thermal masses with heater inputs and temperature outputs. The model includes convective and radiative heat losses to ambient and thermal coupling between the heaters. The control design includes state-feedback with integral action, a full-order observer, and an LQR comparison.

## Notes

The Simscape closed-loop response shows a larger transient overshoot and longer settling than the linear design results. This discrepancy is retained as a model-validation limitation; the cause has not been conclusively isolated. LQR was compared in MATLAB but was not separately validated on the Simscape plant in the final simulation stage.

Project files are provided for academic and educational use.
