"""
This is the main control script for evaluating the outputs of a TRIM simulation for beam ions incident on a target. The code takes
a required input argument for the path directory to the "SRIM Outputs" folder inside the SRIM installation. This is used to locate
the TRIM simulation output files. The code also takes input arguments for the beam and target species to be used in the outputted 
plot titles. The subsequent scripts investigate the energy straggling and the scattering angles of the beam ions. Plots of the energy 
straggling throughout the target and the beam energy resolution at even intervals within the target are created, along with histograms 
of the transverse and space/polar scattering angles when the ions exit the target. Moliere theory was used to fit these multiple scattering 
distributions.

Author: Sam Taylor (s.taylor@york.ac.uk)
Date  : 21/12/26
"""
import sys
import argparse
from pathlib import Path
import pandas as pd
from EnergyStraggling import plotEnergyStraggling
from BeamScattering import plotScattering

def parse_args():
    parser = argparse.ArgumentParser(
        description="Analyse the TRIM simulation output."
    )
    parser.add_argument(
        "--srimOutputs", 
        type=Path,
        required=True,
        help="Directory where SRIM outputs are located."
    )
    parser.add_argument(
        "--beamLabel",
        type=str,
        default=r"$^{37}$Ar",
        help="Beam label for plot titles (supports Matplotlib LaTeX)"
    )
    parser.add_argument(
        "--targetLabel",
        type=str,
        default=r"1 $\mu$m Si + 87 $\mu$m Al",
        help="Target label for plot titles (supports Matplotlib LaTeX)"
    )
    return parser.parse_args()

def read_in_trimEXYZ(Exyz_dir):
    """
    This function reads in the "EXYZ.txt" TRIM output file. The format of the "EXYZ.txt" file is shown below.
    In summary, the file outlines the cumulative energy loss of the ion through the target, sampled at
    intervals defined by the user during the TRIM simulation set-up. At each energy interval the energy lost through
    that step is recorded, along with the X,Y,Z positions (in Angstroms) of the ion in the target.

    Calc. Date= 12-18-2026, Time= 13:45:54
    ============================== SRIM-2013.00 ==============================
        =====================================================================
        =                   Ion Energy vs Position File                     =
        =====================================================================
        =   AXIS DEFINITIONS: X=Depth, Y,Z= Lateral plane of target surface.=
        =   (If beam enters target at an angle, this tilt is in Y direction)=
        =   Shown are: Ion Number, Energy (keV), X, Y, Z Position           =
        ==================  CALCULATION   DATA  =============================
        Ion Data: Name, Mass,   Energy , Energy Interval
                Ar     037.00  371518keV    100000eV
        =====================================================================
    Ion       Energy     Depth (X)     Y           Z       Electronic   Energy Lost to
    Number    (keV)    (Angstrom)  (Angstrom)  (Angstrom)  Stop.(eV/A)  Last Recoil(eV)
    ------- ----------- ---------- ----------- ----------- -----------  ---------------
    """ 

    # Initialise column titles for the pandas dataframe
    cols = [
        "Ion",
        "Energy_keV",
        "Depth_A",
        "Y_A",
        "Z_A",
        "Elec_Stop_eVA",
        "Last_Recoil_eV",
    ]
    
    # Reads in the "EXYZ.txt" file and converts it to a pandas dataframe with columns defined previously
    df = pd.read_csv(
        Exyz_dir,
        sep=r"\s+",
        skiprows=15,
        names=cols,
        on_bad_lines="skip",
    )
    
    # Convert columns to numeric in case any footer/separator lines appear in the file
    df = df.apply(pd.to_numeric, errors="coerce").dropna(subset=["Ion", "Energy_keV", "Depth_A"])
    df["Ion"] = df["Ion"].astype(int)
    df["Depth_um"] = df["Depth_A"] / 10000.0        # Depth in um
    df["Energy_MeV"] = df["Energy_keV"] / 1000.0    # Ion energy in MeV

    return df

def read_in_trimTRANSMIT(transmit_dir):
    """
    This function reads in the "TRANSMIT.txt" TRIM output file. The format of the "EXYZ.txt" file is shown below.
    In summary, the file contains the directional cosines and XYZ positions (in Angstroms) of the ion when it leaves the target.
    The first column is an identifer to indicate whether the ion was transmitted through the target (T), sputtered from the surface (S), or
    backscattered (B). The file also outputs the ions final kinetic energy after all energy losses.

    ============================== SRIM-2013.00 ==============================
    ==============================================================================
    =================  TRANSMIT.txt : File of Transmitted Ions  ==================
    =  This file tabulates the kinetics of ions or atoms leaving the target.     =
    =  Column #1: S= Sputtered Atom, B= Backscattered Ion, T= Transmitted Ion.   =
    =  Col.#2: Ion Number, Col.#3: Z of atom leaving, Col.#4: Atom energy (eV).  =
    =  Col.#5-7: Last location:  X= Depth into target, Y,Z= Transverse axes.     =
    =  Col.#8-10: Cosines of final trajectory.                                   =
    = *** This data file is in the same format as TRIM.DAT (see manual for uses).=
    ##  37Ar beam ions into 1 um Si and 87 um Al. Beam is a Gaussian @ 10 MeV/u  ##
    Ion  Atom   Energy        Depth       Lateral-Position        Atom Direction      
    Numb Numb    (eV)          X(A)        Y(A)       Z(A)      Cos(X)  Cos(Y) Cos(Z) 
    T    1 18 .7709737E+08   8800023E-01  .1325E+07 -.4581E+06   .9999211 -.0020912 -.0123895
    """ 
    
    # Initialise column titles for the pandas dataframe
    cols = [
        "Ion_State",
        "Ion",
        "Z",
        "Energy_eV",
        "Depth_A",
        "Y_A",
        "Z_A",
        "Cos_X",
        "Cos_Y",
        "Cos_Z"
    ]
    
    # Reads in the "TRANSMIT.txt" file and converts it to a pandas dataframe with columns defined previously
    df = pd.read_csv(
        transmit_dir,
        sep=r"\s+",
        skiprows=12,
        names=cols,
        on_bad_lines="skip",
    )
    
    # Convert columns to numeric in case any footer/separator lines appear in the file
    num_cols = ["Ion", "Z", "Energy_eV", "Depth_A", "Y_A", "Z_A", "Cos_X", "Cos_Y", "Cos_Z"]
    df[num_cols] = df[num_cols].apply(pd.to_numeric, errors="coerce")
    df = df.dropna(subset=["Ion", "Depth_A", "Cos_X", "Cos_Y", "Cos_Z"])    
    df["Ion"] = df["Ion"].astype(int)
    df["Depth_um"] = df["Depth_A"] / 10000.0
    df["Energy_MeV"] = df["Energy_eV"] / 1000000.0

    return df

def main():
    
    args = parse_args()
    srimOut_dir = args.srimOutputs
    
    # Validation: directory exists
    if not srimOut_dir.is_dir():
        sys.exit(f"Error: Directory not found: {srimOut_dir}")

    exyz_path = srimOut_dir / "EXYZ.txt"
    transmit_path = srimOut_dir / "TRANSMIT.txt"

    # Validation: TRIM output files exist in the SRIM Outputs folder
    for path in (exyz_path, transmit_path):
        if not path.is_file():
            sys.exit(f"Error: Required file not found: {path}")
    
    # Reads in the TRIM output files
    trimE_df = read_in_trimEXYZ(exyz_path)
    trimTRANSMIT_df = read_in_trimTRANSMIT(transmit_path)
    
    # Calls the control functions from "EnergyStraggling.py" and "BeamScattering.py" to run the sub-functions inside these
    plotEnergyStraggling(trimE_df, args.beamLabel, args.targetLabel)
    plotScattering(trimTRANSMIT_df, args.beamLabel, args.targetLabel)
    
if __name__ == "__main__":
    main()