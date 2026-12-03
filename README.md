
# Kinetic Monte Carlo Simulation of Diamond CVD

## Project Overview

This project implements a one-dimensional (1D) Kinetic Monte Carlo (kMC) simulation of diamond Chemical Vapour Deposition (CVD).

The model simulates diamond film growth through surface reactions and investigates the influence of substrate temperature on:
- Diamond growth rate
- Film thickness
- Surface morphology
- Defect concentration

The simulation uses an N-fold way kMC algorithm to model seven elementary surface reactions.

## Repository Contents

| File | Description |
|---|---|
| `kmc_diamond_cvd.py` | Main Python simulation code |
| `2024mmb1425_MM321 Term Project.pdf` | Term project report |
| `Problem Statement.png` | Project problem statement |
| `plot1_growth_rate_vs_temp.png` | Growth rate vs. temperature |
| `plot2_thickness_vs_time.png` | Film thickness vs. simulation time |
| `plot3_surface_profile.png` | Final 1D surface profile |
| `plot4_defect_conc_vs_temp.png` | Defect concentration vs. temperature |

## Model Description

The simulation considers a one-dimensional surface consisting of 60 carbon sites.

Each carbon site can exist in one of four surface states:

| State | Description |
|---|---|
| 0 | C-H (Hydrogen-terminated carbon) |
| 1 | C* (Active carbon site) |
| 2 | C-CH3 (Methyl-adsorbed carbon) |
| 3 | C_sp2 (sp2 carbon) |

### Elementary Surface Reactions

Seven elementary reactions are considered:

| Reaction | Process |
|---|---|
| R0 | C-H → C* (Hydrogen abstraction) |
| R1 | C* → C-H (Hydrogen termination) |
| R2 | C* → C-CH3 (Methyl adsorption) |
| R3 | C-CH3 → C* (Thermal methyl desorption) |
| R4 | C-CH3 → C-H (Lattice incorporation / diamond growth) |
| R5 | C* → C_sp2 (Surface graphitization) |
| R6 | C_sp2 → C* (Preferential atomic hydrogen etching) |

### Reaction Kinetics

Reaction rates are calculated using the Arrhenius equation:

r = ν exp(-Ea / kBT)

Where:

- ν = Effective frequency prefactor
- Ea = Activation energy
- kB = Boltzmann constant
- T = Substrate temperature

## Simulation Methodology

The simulation uses the N-fold way kinetic Monte Carlo algorithm.

Main steps:

1. Count the number of carbon sites in each surface state.
2. Calculate the propensity of each elementary reaction.
3. Select a reaction based on its relative propensity.
4. Select an eligible carbon site.
5. Execute the selected surface reaction.
6. Update film height and check for defect trapping.
7. Advance physical simulation time using a Poisson clock.

Two types of buried defects are tracked:

- Buried sp2 inclusions
- Buried void / trapped-hydrogen defects

## Simulation Parameters

The temperature sweep is performed over the following range:

**800 K – 1450 K**

Temperatures considered:

800, 900, 1000, 1100, 1150, 1200, 1250, 1300, 1350, 1400, 1450 K.

Other simulation parameters:

| Parameter | Value |
|---|---|
| Number of carbon sites | 60 |
| kMC steps per run | 30,000 |
| Number of random seeds | 5 |
| Thickness recording interval | 200 steps |
| Atomic layer thickness | 0.089 nm |

Five independent simulation runs are performed at each temperature to obtain statistical averages and standard deviations.

## Generated Results and Plots

### 1. Diamond Growth Rate vs. Temperature

Shows the variation of diamond growth rate with substrate temperature. Error bars represent the standard deviation across five simulation runs.

### 2. Film Thickness vs. Simulation Time

Shows the evolution of film thickness with physical kMC simulation time for selected temperatures (900 K, 1100 K, 1200 K and 1400 K).

### 3. Final 1D Surface Profile

Compares the final surface morphology at:

- 1150 K (Optimal CVD comparison)
- 1400 K (High-temperature defect regime)

### 4. Bulk Defect Concentration vs. Temperature

Shows the variation of defect concentration with substrate temperature. Error bars represent the standard deviation across five simulation runs.

## Requirements

The project requires Python 3 and the following libraries:

- NumPy
- Matplotlib

Install the dependencies using:

```bash
pip install numpy matplotlib
```

## How to Run

Clone or download this repository.

Run the simulation using:

```bash
python kmc_diamond_cvd.py
```

The program will:

1. Perform the temperature sweep.
2. Execute five simulations at each temperature.
3. Print the calculated growth rates, thicknesses and defect concentrations.
4. Generate and save four scientific plots.

The generated plots are saved as PNG files in the current working directory.

## Reproducibility

Fixed random seeds (100–104) are used for the temperature sweep to ensure reproducibility of the stochastic simulation results.

## Note

This project presents a simplified 1D kinetic Monte Carlo model of diamond CVD. The results represent the behaviour of the implemented simulation model and should not be directly interpreted as experimental measurements.
