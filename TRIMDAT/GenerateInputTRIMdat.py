"""
TRIM is used to simulate the transport of ions through a medium. TRIM.DAT is an input file that can be passed to TRIM for further simulations. 
TRIM.DAT defines the initial conditions of the individual incident ions. This allows the user to define a range of possible incident energies, positions and angles, 
rather than using a monoenergetic pencil beam.

When simulating a Gaussian beam on a target, the ions have an energy spread defined by the FWHM of the beam and a transverse position spread defined by the beam spot.
The longitudinal position (X in TRIM) is the depth. This is 0 in the TRIM.DAT file since the beginning of the simulation is when the ions enter the target. This code
uses user defined inputs for the parameters of the Gaussian beam and uses a random number generator to sample points along the Gaussians. The properties of the ions
are then input to the TRIM.DAT file. 

Columns in TRIM.DAT:
    - Event Name              = A unique five character ID displayed on screen whilst ion is active
    - Atom Numb               = Atomic number of incident ion
    - Energy (ev)             = Energy of inciden ion (in eV)
    - Depth X (A)             = X direction is beam axis. This coordinate is the initial depth of the ion (in Angstroms) in the target
    - Y (A) and Z(A)          = Y and Z are the transverse directions of the ion. These define the initial laateral positions of the ion in the target
    - Cos(X), Cos(Y), Cos(Z)  = Angle of incidence of the ion on the target, specified by the directional cosines. 1,0,0 is normal incidence. Cos(X) > 0 is ion going into target and Cos(X) < 0 is ion moving out of the target towards the surface.
"""
import numpy as np
import argparse
from pathlib import Path

def parse_args():
    parser = argparse.ArgumentParser(
        description="Generate a TRIM.DAT input file for a Gaussian ion beam."
    )
    parser.add_argument(
        "--numIons", type=int, default=9999,
        help="Number of incident ions in the TRIM simulation (default: 9999)"
    )
    parser.add_argument(
        "--beamZ", type=int, default=18,
        help="Atomic number of the beam ions (default: 18)"
    )
    parser.add_argument(
        "--beamE", type=float, default=370000000.0,
        help="Mean beam energy in eV (default: 370000000)"
    )
    parser.add_argument(
        "--beamEResFWHM", type=float, default=0.24,
        help="FWHM energy resolution as a %% of mean energy (default: 0.24)"
    )
    parser.add_argument(
        "--beamSpotDiameter", type=float, default=1.0,
        help="Diameter of the Gaussian beam spot in mm (default: 1.0)"
    )
    parser.add_argument(
        "--beamAngleX", type=float, default=0.0,
        help="Longitudinal angle of incidence in deg (default is normal incidence: 0.0)"
    )
    parser.add_argument(
        "--beamAngleY", type=float, default=90.0,
        help="Transverse Y angle of incidence in deg (default is normal incidence: 90.0)"
    )
    parser.add_argument(
        "--beamAngleZ", type=float, default=90.0,
        help="Transverse Z angle of incidence in deg (default is normal incidence: 90.0)"
    )
    parser.add_argument(
        "--seed", type=int, default=42,
        help="Random number generator seed (default: 42)"
    )
    parser.add_argument(
        "--outputDir", 
        type=Path,
        required=True,
        help="Directory where TRIM.DAT is outputted to."
    )
    return parser.parse_args()

def createGaussianBeam(randomNumGen, 
                       meanE, 
                       sigmaE, 
                       numberIons,
                       sigmaZ,
                       sigmaY
                       ):
    
    energies = randomNumGen.normal(meanE, sigmaE, numberIons)
    # In TRIM.DAT, X, Y, Z are in Angstroms
    zPos     = randomNumGen.normal(0, sigmaZ * 10**7, numberIons)
    yPos     = randomNumGen.normal(0, sigmaY * 10**7, numberIons)
    
    return energies, zPos, yPos

def directionalCosines(Xangle, Yangle, Zangle):
    
    cosXangle = np.cos(np.radians(Xangle))
    cosYangle = np.cos(np.radians(Yangle))
    cosZangle = np.cos(np.radians(Zangle))

    norm_sq = cosXangle**2 + cosYangle**2 + cosZangle**2
    if not np.isclose(norm_sq, 1.0, atol=1e-4):
        raise ValueError(
            f"Direction cosines must satisfy cos^2(X)+cos^2(Y)+cos^2(Z)=1, "
            f"got {norm_sq:.6f} for angles ({Xangle}, {Yangle}, {Zangle}) deg."
        )
    return cosXangle, cosYangle, cosZangle

def writeTRIMdat(beamEnergies, z, y, x, beamCosX, beamCosY, beamCosZ, atomicNumber, nIons, outPath):
    header = [
        "========== TRIM with various Incident Ion Energies/Angles and Depths ==========",
        "# Input TRIM.DAT file to analyse the 37Ar beam ion straggling in 1 um Si      #",
        "# and 87 um of Al. The Al backing thickness is chosen to reduce the beam ions #",
        "# to energies required for EMMA (2 MeV/u). The target is not rotated here.    #",
        "# The beam ions are distributed in a Gaussian beam with 1 mm diameter beam    #",
        "# spot and 888 keV energy spread (0.24% -> taken from S1873).                 #",
        "================================= TRIM.DAT ====================================",
        "##  37Ar beam ions into 1 um Si and 87 um Al. Beam is a Gaussian @ 10 MeV/u  ##",
        "Event  Atom  Energy  Depth   Lateral-Position   ----- Atom Direction ----",
        "Name   Numb   (eV)    _X_(A)   _Y_(A)  _Z_(A)   Cos(X)   Cos(Y)   Cos(Z)",
    ]
    
    with open(outPath, "w", encoding="ascii", newline="\r\n") as f:
        for line in header:
            f.write(line + "\n")

        for i in range(nIons):
            event_name = f"I{i+1:04d}" if i + 1 < 10000 else f"{i+1:05d}"
            f.write(
                f"{event_name} {atomicNumber:3d} {beamEnergies[i]:12.6E} {x[i]:7.1f} {y[i]:9.2E}"
                f" {z[i]:9.2E} {beamCosX:9.6f} {beamCosY:9.6f} {beamCosZ:9.6f}\n"
            )
        f.write("\x1a")         # Ensures there is an EOF character - prevents Error #62 at end of TRIM calculation

    print(f"Saved {outPath}")     # MUST be in this format
    

def main():

    args = parse_args()
    
    # ============== Input beam parameters ============== #
    numIons         = args.numIons
    atomicNum       = args.beamZ
    meanBeamE       = args.beamE            # eV
    gausBeamEFWHM   = args.beamEResFWHM     # % --> fractional energy spread of the Gaussian beam (FWHM E / E * 100)
    sigmaBeamE      = gausBeamEFWHM / 100 / 2.355 * meanBeamE   # sigma of Gaussian beam energy in eV
    # In TRIM, x is beam axis, y is up/down transverse straggling and z is transverse straggling into page 
    beamSpotSigmaY  = beamSpotSigmaZ  = args.beamSpotDiameter / (2 * 2.355) * np.sqrt(2 * np.log(2))     # mm
    beamXangle      = args.beamAngleX       # deg
    beamYangle      = args.beamAngleY       # deg
    beamZangle      = args.beamAngleZ       # deg
    # =================================================== #

    rng = np.random.default_rng(args.seed)         # random number generator
    beamE, beamZ, beamY = createGaussianBeam(rng, meanBeamE, sigmaBeamE, numIons, beamSpotSigmaZ, beamSpotSigmaY)
    print("Maximum ion energy: ", beamE.max(), " eV")   # This is the ion energy that should be used in TRIM
    
    Xpos = np.zeros(numIons)    # The X position is the initial depth of the ions in the target. The TRIM simulation begins with the beam entering the target so the ions should not be initiated inside.
    
    cosX, cosY, cosZ = directionalCosines(beamXangle, beamYangle, beamZangle)
    
    args.outputDir.mkdir(parents=True, exist_ok=True)
    output_path = args.outputDir / "TRIM.DAT"
    writeTRIMdat(beamE, beamZ, beamY, Xpos, cosX, cosY, cosZ, atomicNum, numIons, output_path)
    
if __name__ == "__main__":
    main()