#!/bin/bash

# ===================== Directories ===================== #
BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"    # Resolves to the repo folder no matter where the script is called from
SRIM_DIR="$HOME/Documents/Software/SRIM-2013/SRIM-2013-Pro"
SRIM_OUTPUTS_DIR="$SRIM_DIR/SRIM Outputs"

mkdir -p "$BASE_DIR/TRIMDAT"
mkdir -p "$BASE_DIR/Outputs"
# ======================================================= #

# ======================== Inputs ======================= #
# Plot title formats:
# {Isotope} {plot description} in {target}
# Set the beam and target labels here so that the output plot titles match the TRIM simulation
beamLabel='$^{37}$Ar'
targetLabel='1 $\mu$m Si + 87 $\mu$m Al'

# TRIM parameters
numIonsTRIM=9999       # Number of incident ions in the TRIM simulation
beamZ=18               # The atomic number of the beam ions
beamE=370000000        # [eV] The beam energy in eV
beamEResFWHM=0.24      # [%] For a Gaussian beam energy, the FWHM energy resolution as a % of mean energy
beamSpotDiameter=1.0   # [mm] Diameter of the Gaussian beam spot in mm
beamAngleX=45.0        # [deg] Angle of incidence of the beam in longitudinal direction (X). TRIM.DAT uses directional cosines for beam direction so (0,90,90) = normal incidence
beamAngleY=45.0        # [deg] Angle of incidence of the beam in transverse Y direction
beamAngleZ=90.0        # [deg] Angle of incidence of the beam in transverse Z direction
# ======================================================= #



# ====================== Main Code ====================== #
# Validation: Check Docker is installed
if ! command -v docker >/dev/null 2>&1; then
    echo "Error: Docker is required but not installed. Please install Docker and try again."
    exit 1
fi

# Using a conda environment built from a Docker image to access the python librariers. Therefore, the user does not need to create an environment themselves.
DOCKER_IMAGE="trim-tools"
# If the Docker image for the project does not exist, then creates it automatically
if [[ "$(docker images -q "$DOCKER_IMAGE" 2> /dev/null)" == "" ]]; then
    echo "Docker image '$DOCKER_IMAGE' not found. Building..."
    docker build -t "$DOCKER_IMAGE" "$BASE_DIR" || exit 1
fi


# Validation: check that the SRIM_DIR string contains the TRIM.exe file
trim_exe=$(find "$SRIM_DIR" -name "TRIM.exe" 2>/dev/null)
if [ -z "$trim_exe" ]; then
    echo "The directory provided for the TRIM install does not contain a TRIM.exe instance. Please provide the correct directory."
    exit 1
fi
echo "TRIM.exe found at: $trim_exe"

if [ ! -f "$BASE_DIR/TRIMDAT/TRIM.DAT" ]; then
    echo "TRIM.DAT not found inside TRIMDAT folder. Generating TRIM.DAT..."
    
    # Generate the TRIM.DAT file to be used as an input for TRIM
    docker run --rm \
            -u "$(id -u):$(id -g)" \
            -e MPLCONFIGDIR=/tmp/matplotlib \
            -w /work \
            -v "$BASE_DIR:/work" \
            "$DOCKER_IMAGE" /work/TRIMDAT/GenerateInputTRIMdat.py \
                --numIons "$numIonsTRIM" \
                --beamZ "$beamZ" \
                --beamE "$beamE" \
                --beamEResFWHM "$beamEResFWHM" \
                --beamSpotDiameter "$beamSpotDiameter" \
                --beamAngleX "$beamAngleX" \
                --beamAngleY "$beamAngleY" \
                --beamAngleZ "$beamAngleZ" \
                --outputDir "/work/TRIMDAT" || exit 1

    echo "Now please run the TRIM simulation with the initial conditions specified by TRIM.DAT."
    exit 0   # Stops the program so that the user can run the TRIM simulation with initial conditions specified by TRIM.DAT
else
    # Validation: checks that the TRIM outputs exist in the SRIM Outputs folder
    if [[ ! -f "$SRIM_OUTPUTS_DIR/TRIMOUT.txt" || ! -f "$SRIM_OUTPUTS_DIR/TRANSMIT.txt" || ! -f "$SRIM_OUTPUTS_DIR/EXYZ.txt" ]]; then
        echo "TRIM output files not found."
        echo "Please run the TRIM simulation with the Transmitted Ions/Recoils box ticked and an energy increment specified in the Special EXYZ File box."
        exit 1
    fi

    docker run --rm \
            -u "$(id -u):$(id -g)" \
            -e MPLCONFIGDIR=/tmp/matplotlib \
            -w /work \
            -v "$BASE_DIR:/work" \
            -v "$SRIM_OUTPUTS_DIR:/srim_outputs:ro" \
            "$DOCKER_IMAGE" /work/BeamStraggling.py \
                --srimOutputs "/srim_outputs" \
                --beamLabel "$beamLabel" \
                --targetLabel "$targetLabel" || exit 1

fi
echo "Finished!"
# ======================================================= #