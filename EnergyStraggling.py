"""
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import norm
from plot_utils import autoscale_fonts, prettify

def interpolateEnergies(dataframe, n_grid=200):
    """
    Interpolate every ion onto a common uniform depth grid (0 to max depth in target).
    The step size of energies in the TRIM output file is 0.1 MeV across 370 -> ~80 MeV
    
    """
    max_depth = float(np.nanmax(dataframe["Depth_um"].to_numpy()))
    depthGrid = np.linspace(0.0, max_depth, n_grid)     # Returns 200 evenly spaced depth points in the range 0 -> max depth. This is the depth grid used throughout
    Einterp   = []
    
    for _, g in dataframe.groupby("Ion"):
        # Sort by depth to ensure monotonic x for np.interp
        g_sorted = g.sort_values("Depth_um")
        depth = g_sorted["Depth_um"].to_numpy()
        energies = g_sorted["Energy_MeV"].to_numpy()
        
        # Only include ions that reach the full depth (or use np.nan outside range)
        e_on_grid = np.interp(depthGrid, depth, energies, left=np.nan, right=np.nan)
        Einterp.append(e_on_grid)
        
    Einterp = np.array(Einterp)  # shape: (n_ions, len(z_grid))

    return Einterp, depthGrid

def energyvDepth(ionEnergy, targetDepth, df, labelBeam, labelTarget):
    # Flatten into 1D arrays for the 2D histogram
    z1D_arr = np.broadcast_to(targetDepth, ionEnergy.shape).ravel()
    E1D_arr = ionEnergy.ravel()
    mask    = ~np.isnan(E1D_arr)

    z_valid = z1D_arr[mask]
    E_valid = E1D_arr[mask]
    max_depth = float(targetDepth.max())

    # Plot heatmap of absolute energy against depth into target
    fig, ax = plt.subplots(figsize=(9, 6))
    h = ax.hist2d(
        z_valid,
        E_valid,
        bins=[len(targetDepth), 150],
        range=[[0, max_depth], [np.min(E_valid), np.max(E_valid)]],
        cmap="jet",
        cmin=1,  # Leaves zero-count bins blank/white instead of dark blue
    )

    fig.colorbar(h[3], ax=ax, label="Counts")
    ax.set_xlabel(r"Depth [$\mu$m]", fontsize=12)
    ax.set_ylabel(r"Energy [MeV]", fontsize=12)
    ax.set_title(rf"{labelBeam} Energy vs. Depth in {labelTarget}")

    prettify(ax)
    autoscale_fonts(fig)
    plt.tight_layout()
    plt.savefig("Outputs/EVDepth.pdf")      # Saves the static pdf file across full energy and depth scale
    plt.savefig("Outputs/EVDepth.png")      # Saves the static png file across full energy and depth scale
    plt.close(fig)

    # Saves the raw interpolated energies and depths to a .npz file
    # Separate script opens this file and creates a dynamic matplotlib figure that the user can zoom in on portions of the axes - this is useful if the total energy loss is across orders of magnitude
    z_raw = df["Depth_um"].to_numpy()
    E_raw = df["Energy_MeV"].to_numpy()
    mask  = ~np.isnan(z_raw) & ~np.isnan(E_raw)
    np.savez("Outputs/EVDepth_data.npz", z=z_raw[mask], E=E_raw[mask])

    return

def residualEvDepth(ionEnergy, targetDepth, labelBeam, labelTarget, num_slices=10):
    
    meanE   = np.nanmean(ionEnergy, axis = 0)    # Arithmetic mean along specified axis
    residE  = ionEnergy - meanE                  # Subtracts the mean energy at each depth slice
    max_depth = float(targetDepth.max())
    
    # Flattens into 1D arrays for 2D histograms
    z1D_arr = np.broadcast_to(targetDepth, residE.shape).ravel()
    E1D_arr = residE.ravel()
    mask    = ~np.isnan(E1D_arr) 
    
    # Plots heatmap of residual energy against depth into target
    fig, ax = plt.subplots(figsize=(9, 6))
    h = ax.hist2d(
        z1D_arr[mask],
        E1D_arr[mask],
        bins=[len(targetDepth), 150],
        range=[[0, max_depth], [-5, 5]],
        cmap="jet",
    )
    
    fig.colorbar(h[3], ax=ax, label="Counts")
    ax.set_xlabel(r"Depth [$\mu$m]", fontsize=12)
    ax.set_ylabel(r"$E - \langle E(z) \rangle$ [MeV]", fontsize=12)
    ax.set_title(rf"{labelBeam} Energy Straggling in {labelTarget}")
    
    prettify(ax)
    autoscale_fonts(fig)
    plt.tight_layout()
    plt.savefig("Outputs/ResidEVDepth.pdf")
    plt.savefig("Outputs/ResidEVDepth.png")
    plt.close(fig)

    energyRes_atDepthSlices(ionEnergy, targetDepth, residE, meanE, labelBeam, num_slices=num_slices)

    return

def energyRes_atDepthSlices(beamEnergy, distanceInTarget, residualE, meanEnergy, labelBeam, num_slices=10):
    
    sample_depths = np.linspace(distanceInTarget.min(), distanceInTarget.max(), num_slices) # Returns num_slices evenly spaced depth slices between 0 and maximum ion depth in target
    energyAxis = np.linspace(-5.0, 5.0, 400)                                        # Returns 400 evenly spaced residual energies between -5 and 5 MeV

    cmap = plt.cm.viridis                                                           # Viridis colour map
    colors = cmap(np.linspace(0.0, 1.0, len(sample_depths)))                        # Returns colours across the viridis colour map. Number of colours defined by length of sample_depths

    fig2, ax2 = plt.subplots(figsize=(9, 6))

    print(
        f"{'Depth [um]':>10} | {'Mean E [MeV]':>12} | {'Sigma [MeV]':>11} |"
        f" {'FWHM [MeV]':>10} | {'FWHM / E [%]':>12}"
    )
    print("-" * 68)     # Prints divider line

    for z, col in zip(sample_depths, colors):
        # Finds the closest depth point on the target depth grid to the given sample depth. All the residual ion energies at this depth are then extracted
        idx = np.argmin(np.abs(distanceInTarget- z))        # Finds the index of the point on the depth grid that is closest to the sample depth
        actual_z = distanceInTarget[idx]                    # Converts the index of the point on the grid to an actual depth
        slice_resid = residualE[:, idx]                     # Finds all of the residual energies at the indexed position on the grid
        slice_resid = slice_resid[~np.isnan(slice_resid)]   # Drops any NaN values

        if len(slice_resid) < 2:                            # Avoids std (ddof=1) crashing if a slice has 0 or 1 ion
            continue

        mu = np.mean(slice_resid)                           # Mean energy at the depth slice
        sigma = np.std(slice_resid, ddof=1)                 # Standard deviation at the depth slice
        fwhm = 2.35482 * sigma                              # FWHM at the depth slice
        res_pct = (fwhm / meanEnergy[idx]) * 100.0          # Resolution is FWHM / mean energy * 100 

        print(
            f"{actual_z:10.1f} | {meanEnergy[idx]:12.2f} | {sigma:11.4f} | {fwhm:10.4f} |"
            f" {res_pct:12.3f}"
        )
        
        gauss = norm.pdf(energyAxis, loc=mu, scale=sigma)   # Creates a Gaussian distribution of residual energies with mean of mean residual energy (~0) and a standard deviation found previously
        
        ax2.plot(
            energyAxis,
            gauss,
            color=col,
            linewidth=1.6,
            label= rf"{actual_z:.1f} $\mu$m (FWHM = {fwhm:.2f} MeV)",
        )

    ax2.set_xlabel(r"$E - \langle E(z) \rangle$ [MeV]", fontsize=12)
    ax2.set_ylabel("Probability Density", fontsize=12)
    ax2.set_title(rf"{labelBeam} Residual Energy Distributions")
    ax2.set_xlim(-5, 5)
    ax2.legend(fontsize=8.5, bbox_to_anchor=(1.02, 1.0), ncol=1)
    autoscale_fonts(fig2)
    prettify(ax2)
    plt.tight_layout()
    
    plt.savefig("Outputs/BeamEnergyResolution.pdf")
    plt.savefig("Outputs/BeamEnergyResolution.png")    
    plt.close(fig2)
    
    return

def energyAndFWHM_rawFit(dataframe, labelBeam, labelTarget, bin_width_um=1.0):
    z_raw = dataframe["Depth_um"].to_numpy()
    E_raw = dataframe["Energy_MeV"].to_numpy()
    mask  = ~np.isnan(z_raw) & ~np.isnan(E_raw)
    z_raw, E_raw = z_raw[mask], E_raw[mask]

    max_depth = float(z_raw.max())

    # Create depth slice edges across the target (0 to max depth)
    edges = np.arange(0.0, max_depth + bin_width_um, bin_width_um)
    bin_idx = np.digitize(z_raw, edges) - 1

    z_centers  = []
    mean_E     = []
    std_E      = []
    fwhm_E     = []
    fwhm_err = []

    for i in range(len(edges) - 1):
        in_bin = E_raw[bin_idx == i]
        # Require at least 2 ions in a slice so std (ddof=1) is defined
        N = len(in_bin)
        if N >= 2:
            z_centers.append(0.5 * (edges[i] + edges[i + 1]))
            mu = np.mean(in_bin)
            sigma = np.std(in_bin, ddof=1)
            fwhm = 2.35482 * sigma
            
            mean_E.append(mu)
            std_E.append(sigma)
            fwhm_E.append(fwhm)
            fwhm_err.append(fwhm / np.sqrt(2.0 * (N - 1)))

    z_centers = np.array(z_centers)
    mean_E    = np.array(mean_E)
    std_E     = np.array(std_E)
    fwhm_E   = np.array(fwhm_E)
    fwhm_err = np.array(fwhm_err)

    # Smooth x-axis for plotting the fitted curves
    z_fit = np.linspace(z_centers.min(), z_centers.max(), 500)

    # --- 1. Mean Energy vs. Depth (polynomial fit) ---
    poly_deg_E = 4
    p_E = np.polyfit(z_centers, mean_E, poly_deg_E)
    E_fit = np.polyval(p_E, z_fit)

    fig1, ax1 = plt.subplots(figsize=(9, 6))
    ax1.errorbar(
        z_centers,
        mean_E,
        yerr=std_E,
        fmt="o",
        markersize=3,
        capsize=2,
        linewidth=1.0,
        color="tab:blue",
        ecolor="tab:blue",
        alpha=0.7,
        label=r"Raw data ($\pm 1\sigma$)",
    )
    ax1.plot(
        z_fit,
        E_fit,
        linewidth=2.0,
        color="navy",
        label=f"Degree-{poly_deg_E} polynomial fit",
    )
    
    ax1.set_xlabel(r"Depth [$\mu$m]", fontsize=12)
    ax1.set_ylabel(r"Mean Energy $\langle E(z) \rangle$ [MeV]", fontsize=12)
    ax1.set_title(rf"{labelBeam} Mean Energy vs. Depth in {labelTarget}")
    ax1.set_xlim(0, max_depth)
    ax1.legend()

    prettify(ax1)
    autoscale_fonts(fig1)
    plt.tight_layout()
    plt.savefig("Outputs/MeanEvDepth.pdf")
    plt.savefig("Outputs/MeanEvDepth.png")    
    plt.close(fig1)

    # --- 2. FWHM vs. Depth (polynomial fit) ---
    poly_deg_fwhm = 4  # Try 5 if you want to catch the very tip past 80 um even tighter
    p_fwhm = np.polyfit(z_centers, fwhm_E, poly_deg_fwhm)
    fwhm_fit = np.polyval(p_fwhm, z_fit)

    fig2, ax2 = plt.subplots(figsize=(9, 6))
    ax2.plot(
        z_centers,
        fwhm_E,
        "o",
        markersize=3.5,
        color="tab:red",
        alpha=0.7,
    )
    ax2.plot(
        z_fit,
        fwhm_fit,
        linewidth=2.0,
        color="darkred",
        label=f"Degree-{poly_deg_fwhm} polynomial fit",
    )   
    ax2.errorbar(
        z_centers,
        fwhm_E,
        yerr=fwhm_err,
        fmt="o",
        markersize=3.5,
        capsize=2,
        linewidth=1.0,
        color="tab:red",
        ecolor="tab:red",
        alpha=0.7,
        label="Raw data",
    )
    ax2.set_xlabel(r"Depth [$\mu$m]", fontsize=12)
    ax2.set_ylabel(r"FWHM [MeV]", fontsize=12)
    ax2.set_title(rf"{labelBeam} Energy Straggling (FWHM) vs. Depth in {labelTarget}")
    ax2.set_xlim(0, max_depth)
    ax2.legend()

    prettify(ax2)
    autoscale_fonts(fig2)
    plt.tight_layout()
    plt.savefig("Outputs/FWHMvDepth.pdf")
    plt.savefig("Outputs/FWHMvDepth.png")
    plt.close(fig2)

    return

def plotEnergyStraggling(dataframe, beamLabel, targetLabel, num_slices=10):
    
    interpolatedE, depthInTarget = interpolateEnergies(dataframe)
    energyvDepth(interpolatedE, depthInTarget, dataframe, beamLabel, targetLabel)
    residualEvDepth(interpolatedE, depthInTarget, beamLabel, targetLabel, num_slices=num_slices)
    energyAndFWHM_rawFit(dataframe,  beamLabel, targetLabel, bin_width_um=1.0)

    return