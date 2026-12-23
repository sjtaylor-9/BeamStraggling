import numpy as np
from scipy.stats import norm, rayleigh
from scipy.optimize import curve_fit, minimize_scalar, brentq
import matplotlib.pyplot as plt
from plot_utils import autoscale_fonts, prettify

def projectedAngles(df):
    """
                    Z (horizontal lateral)
                        ^
                        |        /  ion path in ZX plane
                        |       /|
                        |      / |
                        |     /  | 
                        |    /   |  cos Z  (Opposite)           tanθZ = cos Z / cos X          
                        |   /    |
                        |  /     |
                        | / θ    |
    --------------------+--------+-------------------> X (beam direction / depth)
                    Origin   cos X
                            (Adjacent)


                    Y (vertical lateral)
                        ^
                        |        /  ion path in YX plane
                        |       /|
                        |      / |
                        |     /  | 
                        |    /   |  cos Y  (Opposite)           tanθY = cos Y / cos X          
                        |   /    |
                        |  /     |
                        | / θ    |
    --------------------+--------+-------------------> X (beam direction / depth)
                    Origin   cos X
                            (Adjacent)
                            
                            
    The projected angles are Gaussian random variables due to small angle multiple scatters with a high angle power-law tail due to 
    single scatters from Coulomb interactions.
    The polar/space angle is the quadrature sum of the two, which is a Rayleigh distribution at small angles due to multiple scatters and 
    a high angle power-law tail from single scatter Coulomb interactions.
    
    """
    
    thetaY = np.degrees(np.arctan2(df["Cos_Y"].to_numpy(), df["Cos_X"].to_numpy()))       # Cartesian angle projected into the XY plane
    thetaZ = np.degrees(np.arctan2(df["Cos_Z"].to_numpy(), df["Cos_X"].to_numpy()))       # Cartesian angle projected into the XZ plane
    theta  = np.hypot(thetaY, thetaZ)                                                     # polar angle 
    
    return thetaY, thetaZ, theta


def normalDistPDF(angles, mean, sigma):
    """
    Creates a normal distribution probability density function with scipy.stats.
    
    angles --> randomly distributed variable
    loc    --> mean of the distribution
    scale  --> standard deviation of the distribution
    """
    return norm.pdf(angles, loc=mean, scale=sigma)

def RutherfordTailPDF(angles, a):
    """
    Rutherford cross-section is proportional to 1/theta^4. This is a density per unit solid angle.
    Here, we are trying to calculate the probability that an ion is scattered at a given polar angle due to Rutherford interactions.
    So this needs to be a probability density per unit angle.
    
    p(θ) dθ ∝ 1/θ^4 2πθ dθ
    p(θ) dθ ∝ 1/θ^3 dθ
    The Jacobian between the probability densities per unit solid angle and per unit polar angle is a factor of θ.
    
    The probability density function needs to be a smooth continuous function at θ = 0 and have total area of 1.
    1/θ^4 would diverge at θ=0 so need to add in a shaping constant -----> 1/(θ^2 + a^2)^2
    When θ >> a: 1/(θ^2 + a^2)^2 ---> 1/θ^4
    When θ << a: 1/(θ^2 + a^2)^2 ---> flat constant (defined by normalisation constant)
    
    Therefore, the 2D PDF is: p(θy, θz) = N / (θy^2 + θz^2 + a^2)^2,    where N is the normalisation constant so that the area is 1.
    
    """
    return 0.5 * a**2 * (angles**2 + a**2) ** (-1.5)

def projectedAnglePDF(thetas, meanTheta, stdDevTheta, shapingParam, RutherfordFrac):
    """
    The total PDF for the projected Y/Z angles is a weighted sum of the Gaussian core and high angle Rutherford power-law tail.
    The independent variable comes first and the fit parameters follow, as scipy's curve_fit requires.

    Args:
        thetas (array):         The projected Y/Z angles of the ion exiting the target
        meanTheta (float):      Centre of the distribution (beam offset/tilt). Shared by the core and the tail
        stdDevTheta (float):    Standard deviation of the Gaussian core
        shapingParam (float):   Parameter that shapes the Rutherford PDF so that it does not diverge at 0 deg
        RutherfordFrac (float): Weighting fraction that defines the strength of the Rutherford tail relative to the Gaussian core
    """
    return (1 - RutherfordFrac) * normalDistPDF(thetas, meanTheta, stdDevTheta) + RutherfordFrac * RutherfordTailPDF(thetas - meanTheta, shapingParam)

def RutherfordTailPolarPDF(theta, a):
    return 2 * a**2 * theta / (theta**2 + a**2) ** 2

def RayleighPDF(theta, sigma):
    return rayleigh.pdf(theta, loc=0, scale=sigma)

def polarAnglePDF(theta, sigma, a, w):
    return (1 - w) * RayleighPDF(theta, sigma) + w * RutherfordTailPolarPDF(theta, a)


def fit_curvefit(thetaArr, pdf, p0, bounds, histRange, bins=400):
    """
    Fits the binned density of the projected angles with scipy's curve_fit.
    Bins are weighted by their Poisson errors and empty bins are dropped.
    Free parameters: mean, sigma, a, w
    """

    n_raw, edges = np.histogram(thetaArr, bins=bins, range=histRange)
    width   = np.diff(edges)
    dens    = n_raw / (n_raw.sum() * width)
    centres = 0.5 * (edges[1:] + edges[:-1])
    keep    = n_raw > 0
    sig_y   = np.sqrt(n_raw[keep]) / (n_raw.sum() * width[keep])

    popt, pcov = curve_fit(
        pdf, centres[keep], dens[keep], p0=p0, bounds=bounds,
        sigma=sig_y, absolute_sigma=True, maxfev=20000,
    )
    return popt, np.sqrt(np.diag(pcov)), pcov

def getFWHMTotalProjectedFit(optimalParams):
    """
    """
    mean, stdDev = optimalParams[0], optimalParams[1]
    peakHeight   = projectedAnglePDF(mean, *optimalParams)      # Peak height of total fit (*optimalParams passes all of the elements of the array)
    
    # f(t) = PDF(t) - 1/2 peakHeight
    f     = lambda t: projectedAnglePDF(t, *optimalParams) - 0.5 * peakHeight   # This is the fitted curve minus 1/2 the peak height (f(t) = at 1/2 peak height)
    
    # Locates a zero in f(t) between the mean position and mean + 50 * sigma. The sign of f must flip across the zero
    # At t = mean ---->           f(mean)           = PDF(mean) - 1/2 peakHeight = peakHeight - 1/2 peakHeight = 1/2 peakHeight
    # At t = mean + 50sigma ----> f(mean + 50sigma) = PDF(mean + 50sigma) - 1/2 peakHeight ~ 0 - 1/2 peakHeight = -1/2 peakHeight
    positiveAngleAtHalfMax = brentq(f, mean, mean + 50 * stdDev)    # Returns the angle at FWHM for the +ve side of the Gaussian
    return 2 * (positiveAngleAtHalfMax - mean)                      # Twice the distance from the centre to the +ve angle at 1/2 maximum == FWHM
    
def getProjectedFitFWHMerr(optimalParams, covarianceParams, nSamples=2000, seed=0):
    """_summary_

    Args:
        optimalParams (_type_): _description_
        covarianceParams (_type_): _description_
        nSamples (int, optional): _description_. Defaults to 2000.
        seed (int, optional): _description_. Defaults to 0.
    """
    randomNumGen = np.random.default_rng(seed)
    values = []
    for s in randomNumGen.multivariate_normal(optimalParams, covarianceParams, size=nSamples):
        if s[1] > 0 and s[2] > 0 and 0 <= s[3] <= 1:
            values.append(getFWHMTotalProjectedFit(s))
    
    return getFWHMTotalProjectedFit(optimalParams), np.std(values, ddof=1)

def plotProjectedFit(thetaArr, popt, perr, pcov, labelBean, labelTarget, bins=400):
    """Linear-scale histogram of the projected angles with the total fit, Gaussian core and Rutherford tail."""
    mu, sigma, a, w = popt
    muErr, sigmaErr = perr[0], perr[1]
    
    lim = np.abs(thetaArr).max()
    plotLim = np.percentile(np.abs(thetaArr), 99.5)     # x-range of the plot only; the fit uses the full range
    grid = np.linspace(-plotLim, plotLim, 1000)

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.hist(
        thetaArr, bins=bins, range=(-lim, lim), density=True,
        alpha=0.75, edgecolor="black", linewidth=0.4,
        label=r"Projected $\theta_{X}$, $\theta_{Y}$",          # Have swapped X and Z here so that Z is beam axis along depth in target. This is just for presentation reasons so that the plots match with standard coordinate systems
    )
    ax.plot(grid, projectedAnglePDF(grid, *popt), color="red", linewidth=2.0, label="Total fit")
    ax.plot(
        grid, (1 - w) * normalDistPDF(grid, mu, sigma), color="black", linestyle="--", linewidth=1.5,
        label=rf"Gaussian core",
    )
    ax.plot(
        grid, w * RutherfordTailPDF(grid - mu, a), color="darkorange", linestyle=":", linewidth=2.0,
        label=rf"Rutherford tail",
    )

    fwhm, fwhmErr = getProjectedFitFWHMerr(popt, pcov)
    # Legend-only entries (nothing drawn on the axes)
    ax.plot([], [], linestyle="none", label=rf"Mean = {mu:.1e} $\pm$ {muErr:.1e}$^\circ$")
    ax.plot([], [], linestyle="none", label=rf"FWHM = {fwhm:.2f} $\pm$ {fwhmErr:.2f}$^\circ$")
    
    ax.set_xlabel(r"Projected exit angle $\theta_{X,Y}$ [deg]", fontsize=12)    # Have swapped X and Z here so that Z is beam axis along depth in target. This is just for presentation reasons so that the plots match with standard coordinate systems
    ax.set_ylabel("Probability Density", fontsize=12)
    ax.set_title(rf"{labelBean} Projected Exit Angle in {labelTarget}")
    ax.set_xlim(-plotLim, plotLim)
    ax.legend(fontsize=9, loc="upper right")

    prettify(ax)
    autoscale_fonts(fig)
    plt.tight_layout()
    plt.savefig("Outputs/ProjectedAngleFit.pdf")
    plt.savefig("Outputs/ProjectedAngleFit.png")    
    plt.close(fig)

def plotPolarFit(thetaArr, popt, perr, labelBeam, labelTarget, bins=250):

    sigma, a, w = popt
    lim = np.abs(thetaArr).max()
    plotLim = np.percentile(np.abs(thetaArr), 99.5)     # x-range of the plot only; the fit uses the full range
    grid = np.linspace(0, plotLim, 1000)                # Rayleigh distributions are non-negative
    
    meanTheta = np.mean(thetaArr, axis = 0)
    # Mode of the total fit: maximise the PDF (minimise its negative), starting the bracket around sigma
    res = minimize_scalar(lambda t: -polarAnglePDF(t, *popt), bounds=(0.0, plotLim), method="bounded")
    modeTheta = res.x
    modePDF   = polarAnglePDF(modeTheta, *popt)
    
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.hist(
        thetaArr, bins=bins, range=(0, lim), density=True,
        alpha=0.75, edgecolor="black", linewidth=0.4,
        label=r"Exit polar angle of ion"
    )
    ax.plot(grid, polarAnglePDF(grid, *popt), color="red", linewidth=2.0, label="Total fit")
    ax.plot(
        grid, (1 - w) * RayleighPDF(grid, sigma), color="black", linestyle="--", linewidth=1.5,
        label=rf"Rayleigh distribution",
    )
    ax.plot(
        grid, w * RutherfordTailPolarPDF(grid, a), color="darkorange", linestyle=":", linewidth=2.0,
        label=rf"Rutherford tail",
    )
    ax.plot(
        modeTheta, modePDF, marker="o", color="goldenrod", markersize=7,
        linestyle="none", zorder=5,
        label=rf"Mode = {modeTheta:.2f}$^\circ$",
    )
    meanErr   = np.std(thetaArr, ddof=1) / np.sqrt(thetaArr.size)   # Sample standard deviation (divided by sqrt{N})
    ax.axvline(meanTheta, color="darkmagenta", linestyle="dashdot", linewidth=1.5, label=rf"Mean = {meanTheta:.2f} $\pm$ {meanErr:.2f}$^\circ$" )
    
    ax.set_xlabel(r"Polar exit angle $\theta$ [deg]", fontsize=12)
    ax.set_ylabel("Probability Density", fontsize=12)
    ax.set_title(rf"{labelBeam} Projected Exit Angle in {labelTarget}")
    ax.set_xlim(0, plotLim)
    ax.legend(fontsize=9, loc="upper right")

    prettify(ax)
    autoscale_fonts(fig)
    plt.tight_layout()
    plt.savefig("Outputs/PolarAngleFit.pdf")
    plt.savefig("Outputs/PolarAngleFit.png")    
    plt.close(fig)



def plotScattering(dataframe, beamLabel, targetLabel):
    
    print("\nCalculating the exit scattering angles of the ions")
    # ============================= Angle calculations ============================== #    
    projThetaY, projThetaZ, polarTheta = projectedAngles(dataframe)
    thetaYandthetaZ = np.concatenate([projThetaY, projThetaZ])            # Combines the arrays of each projected angle into a single array
    print(f"N ions = {len(dataframe)},  N projected angles = {thetaYandthetaZ.size}")
    print(f"mean(theta_Z) = {projThetaZ.mean():+.4f} deg,  mean(theta_y) = {projThetaY.mean():+.4f} deg   (should be ~0 as these are Gaussian random variables with a high angle power-law tail)")
    print(f"std(theta_Z)  = {projThetaZ.std(ddof=1):.4f} deg,  std(theta_y)  = {projThetaY.std(ddof=1):.4f} deg")
    # =============================================================================== #

    print("\nFitting the probability density function for the transverse angles")
    # ========================= Fitting of projected angles ========================= #    
    lim = np.abs(thetaYandthetaZ).max()
    popt, perr, pcov = fit_curvefit(
        thetaYandthetaZ, projectedAnglePDF,
        p0=[0.0, 1.0, 1.5, 0.05],                         # mean, sigma, a, w
        bounds=([-1.0, 0.01, 0.01, 0.0], [1.0, 10, 20, 1]),
        histRange=(-lim, lim),
    )
    mu, sigma, a, w = popt
    print("curve_fit: Gaussian core + Rutherford tail")
    print(f"  mean  = {mu:+.4f} +/- {perr[0]:.4f} deg")
    print(f"  sigma = {sigma:.4f} +/- {perr[1]:.4f} deg")
    print(f"  a     = {a:.4f} +/- {perr[2]:.4f} deg")
    print(f"  w     = {w:.4f} +/- {perr[3]:.4f}")

    plotProjectedFit(thetaYandthetaZ, popt, perr, pcov, beamLabel, targetLabel)
    # =============================================================================== #
    
    print("\nFitting the polar exit angle probability density function")
    # ========================== Fitting of combined angle ========================== #    
    poptPolar, perrPolar, pcovPolar = fit_curvefit(
        polarTheta, polarAnglePDF,
        p0=[1.0, 1.5, 0.05],                              # sigma, a, w
        bounds=([0.01, 0.01, 0.0], [10, 20, 1]),
        histRange=(0, polarTheta.max()),
        bins = 250
    )
    sigmaPolar, aPolar, wPolar = poptPolar
    print("curve_fit: Rayleigh low angles + Rutherford tail")
    print(f"  sigma = {sigmaPolar:.4f} +/- {perrPolar[0]:.4f} deg")
    print(f"  a     = {aPolar:.4f} +/- {perrPolar[1]:.4f} deg")
    print(f"  w     = {wPolar:.4f} +/- {perrPolar[2]:.4f}")
    
    plotPolarFit(polarTheta, poptPolar, perrPolar, beamLabel, targetLabel)
    # =============================================================================== #

    return