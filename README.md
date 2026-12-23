## 1. Introduction
This repository is a tool for analysing the energy straggling and ion scattering of a Gaussian beam incident on a target. The transport of the beam ions through a target is performed by TRIM, which is one of the packages in the SRIM collection. Transport of Ions in Matter (TRIM) models atom/ion interactions in solids through a Monte Carlo implementation of the binary collision approximation. The repository has codes to create a TRIM input file, `TRIM.DAT`, which is used to define the initial conditions (species, energy, position) of the ions that are to be transported through the target. The code assumes that the beam has a Gaussian profile in terms of its energy and position, the parameters of the beam profile can be set by the user. Once the user has separately ran the TRIM simulation, the codes in the repository analyse the outputs and produce plots that detail the energy profile of the beam through the target and the scattering angles at which the ions leave the target with.

## 2. Set-up
The repository runs the code from a Docker image so that the user does not need to create an individual Python/Conda environment. On an Ubuntu/Debian system, Docker Engine can be installed with `sudo` permissions using the following commands:
```bash
sudo apt update
sudo apt install -y docker.io
sudo systemctl enable --now docker
sudo usermod -aG docker "$USER"
```
To activate the Docker group membership, either log out and back in so it applies across all terminals, or run `newgrp docker` for the current terminal session. If Docker has been installed and configured correctly, `docker ps` should print an empty table with headers:
```bash
CONTAINER ID   IMAGE     COMMAND   CREATED   STATUS    PORTS     NAMES
```
The docker image can be rebuilt with `docker build -t trim-tools .`.

### Python packages used
If you do not want to use the Docker image, you could run the code inside a Python/Conda environment (this would require some small adjustments to the shell script). The Python libraries that this repository depends on are listed in `environment.yaml`.

## 3. Usage
`RunTRIMAnalysis.sh` is the main processing script. This is the only script that needs to be adapted to match the conditions of the analysis. It can either be run with `bash RunTRIMAnalysis.sh` or if it is made executable with `chmod 775 RunTRIMAnalysis.sh`, then it can simply be ran with `./RunTRIMAnalysis.sh`. The shell script should be run in two passes. In the first pass the script will create the `TRIM.DAT` file that is to be used as an input for the TRIM simulation to define the initial conditions. You should then independently run your TRIM simulation ensuring that both the `TRANSMIT.txt` and `EXYZ.txt` files are created upon completion (notes on how to do this are shown ####here###). Once TRIM is finished, `RunTRIMAnalysis.sh` can be ran again. In this pass, the script will run the Python codes to analyse the simulation data and generate the corresponding plots.

### User inputs
The user inputs and directories in `RunTRIMAnalysis.sh` that should be modified are:
  - `SRIM_DIR` = This is the path directory to the folder that contains the SRIM installation (specifically, this must be the folder that contains the `SRIM.exe` and `TRIM.exe` executables),
  - `beamLabel` = This is the chemical symbol of the beam ion, $\mathrm{^A X}$, to be used in the Python plot titles,
  - `targetLabel` = This is the string that defines the target label in the Python plot titles, for e.g.: `1 $\mu$m Si$`,
  - `numIonsTRIM` = The number of incident ions in the TRIM simulation,
  - `beamZ` = The atomic number of the beam ion species. This parameter can be used in`TRIM.DAT` to handle multiple elements; however, the code currently does not have overall functionality for this,
  - `beamE` = The mean beam energy of the incident beam in $\mathrm{eV}$,
  - `beamEResFWHM` = Assuming beam energy is a Gaussian distribution this is the FWHM resolution as a percentage of the mean beam energy,
  - `beamSpotDiameter` = Also assuming the beam position is a Gaussian distribution this is the beam spot diameter in $\mathrm{mm}$.

### Beam energy straggling
`EnergyStraggling.py` evaluates the energy straggling of the beam ions through the target material and produces plots to display the energy loss and energy resolution as functions of longitudinal position in the target. The code creates a depth grid across the full length of the target and maps the ion energies to this. The ion energies are interpolated so that the grid is properly filled, it is therefore critical to have high resolution in the energy step size in the TRIM simulation to avoid inaccurate interpolation. The plots created are:
  - `EVDepth` = A 2D heat-map of the ion energy as a function of the longitudinal position,
  - `ResidEVDepth` = A 2D heat-map of the residual ion energy after the mean energy is taken away as a function of depth in the target. This shows energy straggling more clearly for thick targets,
  - `BeamEnergyResolution` = Probability density functions of the FWHM beam energy resolution at the start and end of the target and eight evenly spaced positions inside the target. These are taken from the residual energy distributions,
  - `MeanEvDepth` = The mean ion energy as a function of depth in the target, fitted with a 4th degree polynomial and error bars from the standard deviation of the energies at the given depth,
  - `FWHMvDepth` = The FWHM of the ion energy as a function of depth in the target, fit with a 4th degree polynomial and error bars calculated using $\delta$FWHM = \frac{\mathrm{FWHM}}{\sqrt{2(N-1)}.

The script also outputs `EVDepth_data.npz`. This file contains the raw energy-depth data needed to draw the 2D energy loss heatmap. The `OpenEvDepthNPZFile.py` script plots this 2D heatmap in an interactive `matplotlib` viewer that can dynamically stretch the axes. This is useful to properly examine the energy loss curve for ions traversing thick targets, as if the energy loss occurs over orders of magnitude, then the detail of the energy straggling is lost.

### Beam Scattering
`BeamScattering.py` evaluates the scattering angles of the beam ions when they leave the target. TRIM outputs the Cartesian coordinates of the ions in the form of directional cosines, CosX is the longitudinal position, CosY is the transverse position above the beam axis and CosZ is the transverse position to the left/right of the beam axis. The polar/space angle is the hypotenuse of the X and Y scattering angles. The Python plots use the traditional coordinate system whereby Z is the beam axis, positive X is to the right of the beam axis and Y is the same as in TRIM. This is to ensure that these plots are consistent with any other plots/diagrams if they are used in a wider nuclear physics analysis.

Moli\`ere Theory was used to describe the angular distributions. When the ions pass through the target they undergo many collisions. Consequently, the angular distributions of multiple scattering angles can be predicted using statistics. The Central Limit Theorem (CLT) states that these will be distributed in the shape of a Gaussian, as long as no single scatter is so large that it dominates the mean and distorts the whole sample. Therefore, only events with small scattering angles are from multiple scatters. Large scattering angles (~3 degrees) are due to single scatter events from Rutherford interactions. The Rutherford cross-section is proportional to $\sin^{-4} \theta/2$, which for small angles is $\approx \theta^{-4}$. This function falls off much slower than a Gaussian tail ($\approx e^{- \theta^2}$); hence, large angle scatters are dominated by Coulomb interactions. The angular distributions for the transverse scattering angle projections, $\theta_X$ and $\theta_Y$, are fit with a function that is made up of a Gaussian core, for the multiple scatters, and a Rutherford tail, for the high angle single scatters. To improve statistics and the quality of the fit, both the transverse angles are fit simultaneously. When two Gaussian distributions are combined in quadrature, the result is a Rayleigh distribution. These are observed when the overall magnitude of a vector is related to its directional components. Hence, for the polar angles, the function describing the small angle multiple scatters is a Rayleigh distribution.  The polar angle angular distribution is fit with the sum of a Rayleigh and a power-law for the high angle Rutherford tail.

## 4. TRIM simulation
