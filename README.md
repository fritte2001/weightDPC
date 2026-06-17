# From Data Selection to Data Preferences: A Data-Driven Control Framework for Nonlinear Systems

## Authors

Fritz A. Engeln
Sebastian Zieglmeier
Marta Zagórowska
Jan-Willem van Wingerden

## Abstract

[Insert abstract here]

## Overview

This repository contains the code accompanying the paper:

**"From Data Selection to Data Preferences: A Data-Driven Control Framework for Nonlinear Systems."**

The repository provides all scripts required to reproduce the numerical example presented in the paper using the nonlinear two-tank benchmark system.

## Repository Structure

### Data Collection

`bin/collectData.m`

Script used to collect data from the nonlinear two-tank system. The generated data are subsequently used for controller design and evaluation.

### Controller Tuning

`TuneControllers/`

Contains the grid-search procedures used to determine the controller hyperparameters and identify the parameter settings used in the numerical study.

### Simulation and Figure Generation

`SimulatorDPC.m`

Main script for running the reference-tracking simulations presented in the paper. Executing this script reproduces the numerical results and generates the plots reported in the manuscript.

## Reproducing the Results

1. Run `bin/collectData.m` to generate the required data.
2. Execute the scripts in `TuneControllers/` to perform controller tuning and determine the optimal parameter settings.
3. Run `SimulatorDPC.m` to perform the reference-tracking simulations and generate all figures used in the paper.

## Citation

If you use this code in your research, please cite:

F. A. Engeln, S. Zieglmeier, M. Zagórowska, and J.-W. van Wingerden, *From Data Selection to Data Preferences: A Data-Driven Control Framework for Nonlinear Systems*, IFAC, 2026.
