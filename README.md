# Two-Heater Temperature Control

A MIMO temperature-control project for a two-heater thermal system.

## Repository structure

- `matlab/TwoHeaterTemperatureControl.m` — nonlinear model, equilibrium calculation, linearization, controllability and observability analysis, pole-placement controller, full-order observer, and LQR comparison.
- `matlab/Step9_Simscape.m` — prepares the observer/controller workspace variables and opens the Simscape model.
- `.gitignore` — excludes MATLAB and Simulink generated files.

## Software requirements

- MATLAB
- Control System Toolbox
- Simulink
- Simscape with the Thermal components used in the model

## Getting started

1. Clone or download this repository.
2. In MATLAB, set the current folder to the repository root.
3. Add the `matlab` folder to the MATLAB path.
4. Run `TwoHeaterTemperatureControl.m` for the analytical design stages.

## Simulink / Simscape model

The Simscape model file is named `TwoHeater_Simscape.slx` and should be placed in a folder named `simulink` at the repository root. It is not part of the current GitHub upload; the model file is retained in the separate project ZIP package. After placing the model in that location, run `Step9_Simscape.m` from MATLAB.

## Validation note

The Simscape closed-loop response showed a larger transient overshoot and longer settling than the linear design results. The cause was not conclusively isolated, so this discrepancy is retained as a model-validation limitation. LQR was compared in MATLAB but was not separately validated on the Simscape plant in the final simulation stage.

Project files are provided for academic and educational use.
