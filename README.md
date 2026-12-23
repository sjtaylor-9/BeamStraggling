## 1. Introduction
Codes to create a TRIM.DAT input file for a Gaussian ion beam incident on a target and to analyse the TRIM outputs for energy straggling and scattering angles of the beam ions that escape the target. 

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

## 3. Usage
`RunTRIMAnalysis.sh` is the main processing script. This is the only script that needs to be adapted to match the conditions of the analysis. It can either be run with `bash RunTRIMAnalysis.sh` or if it is made executable with `chmod 775 RunTRIMAnalysis.sh`, then it can simply be ran with `./RunTRIMAnalysis.sh`. The shell script should be run in two passes. In the first pass the script will create the `TRIM.DAT` file that is to be used as an input for the TRIM simulation to define the initial conditions. You should then independently run your TRIM simulation ensuring that both the `TRANSMIT.txt` and `EXYZ.txt` files are created upon completion (notes on how to do this are shown ####here###). Once TRIM is finished, `RunTRIMAnalysis.sh` can be ran again. In this pass the script will run the Python codes to analyse the simulation data and generate the corresponding plots.

The user inputs and directories in `RunTRIMAnalysis.sh` that should be modified are:
  - `SRIM_DIR` = This is the path directory to the folder that contains the SRIM installation (specifically, this must be the folder that contains the `SRIM.exe` and `TRIM.exe` executables),
  - `beamLabel` = This is the chemical symbol of the beam ion, $\mathrm{^AX}$, to be used in the Python plot titles,
  - `targetLabel` = This is the string that defines the target label in the Python plot titles, for e.g.: "1 $\mu$m Si$,
  - `numIonsTRIM` = The number of incident ions in the TRIM simulation,
  - `beamZ` = The atomic number of the beam ion species. This parameter can be used in`TRIM.DAT` to handle multiple elements; however, the code currently does not have overall functionality for this,
  - `beamE` = The mean beam energy of the incident beam in $\mathrm{eV}$,
  - `beamEResFWHM` = Assuming beam energy is a Gaussian distribution this is the FWHM resolution as a percentage of the mean beam energy,
  - `beamSpotDiameter` = Also assuming the beam position is a Gaussian distribution this is the beam spot diameter in $\mathrm{mm}$.
