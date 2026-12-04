"""
peakfit fits Gaussian peaks on a straight baseline, picks the number of peaks with BIC,
returns each peaks' area with an error bar

basic use:
    from peakfit import load_data, fit_peaks, plot_fit
    x, y = load_data("my_specrtum.csv")
    popt, pcov, area, errors, base = fit_peaks(x, y)
    plot_fit = (x, y, popt, base)
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.signal import find_peaks

#returns the y-value of a gaussian peak based on inputted values
def gaussian(x, mu, sigma, amp):
    if sigma <= 1e-6:
            sigma = 1e-6
    return  (amp  *(np.exp( -((x-mu)**2) / (2*(sigma**2)))))

# takes the area under a single gaussian peak
def peak_area(sigma, amp):
    area = float(amp * sigma * np.sqrt(2*np.pi))
    da_dsig = float(amp * np.sqrt(2*np.pi))
    da_damp = float(sigma * np.sqrt(2*np.pi))
    return area, da_dsig, da_damp

# takes n curves and returns an array with the areas under each curve, derivative of area with respect to sigma, and derivative of area with respect of amp
def n_peak_area(popt):
    area_array = []
    dads_array = []
    dada_array = []
    for i in range(0,len(popt),3):
        area, da_dsig, da_damp = peak_area(popt[i+1],popt[i+2])
        area_array.append(area)
        dads_array.append(da_dsig)
        dada_array.append(da_damp)

    return area_array, dads_array, dada_array

#takes n curves and returns parameters for curve fit
def n_gaussian(x, *params):
     result = 0
     for i in range(0, len(params), 3):
        result += gaussian(x,            # x value
                           params[i],    # mu
                           params[i+1],  # sigma
                           params[i+2])  # amp
     return result

def fit_peaks(x, y_noisy):

    if x[0] > x[-1]:
        x = x[::-1]
        y_noisy = y_noisy[::-1]

    # linear model for a baseline if the data is on a slope or starts at y != 0
    def model(x_vals, *params):
        c = params[-2]
        m = params[-1]
        return c + m*(x_vals - x.min()) + n_gaussian(x_vals, *params[:-2])

    #noise of the fit with baseline included (used by amp filters)
    def fit_noise(popt, base):
        rss = np.sum((y_noisy - model(x, *popt, *base))**2)
        return np.sqrt(rss / (n - len(popt) - 2))

    n = len(x)
    #fits peaks to a gaussian curve and returns popt, pcov, BIC, and base
    #max_nfev is how many tries curve_fit gets before giving up; None uses scipy's default
    def fit_from(p0, base, max_nfev = None):
        peak_count = len(p0)//3
        bounds = ([x.min(), (x[1]-x[0]), 0]*peak_count + [-np.inf, -np.inf], [x.max(),x.max()-x.min(),np.inf]*peak_count+[np.inf, np.inf]) # bounds from x-min to x-max for mu and 0 to inf for sigma and amp
        popt, pcov = curve_fit(model, x, y_noisy, p0=list(p0)+list(base), bounds=bounds, max_nfev=max_nfev)
        rss = np.sum((y_noisy - model(x, *popt))**2)
        bic = n*np.log(rss/n) + (3*peak_count+2)*np.log(n)
        #separates popt / pcov into standard Gaussian information and the baseline
        return popt[:-2], pcov[:-2, :-2], popt[-2:], bic

    #manipulating constraints of find peaks to limit effect of noise
    sigma_min = (x.max()-x.min()) / 20
    sample_spacing = x[1] - x[0]
    #noise estimate that works for any x-range: compares each point to its neighbor
    #the real curve barely changes between neighboring points, so the differences are mostly noise
    #subtracting median difference to remove baseline slope (which would look like noise)
    noise_estimate = np.median(np.abs(np.diff(y_noisy) - np.median(np.diff(y_noisy)))) / (0.6745 * np.sqrt(2))
    height_threshold = 4 * noise_estimate
    #let find_peaks over-detect peaks so BIC test can run (changed from prominence = noise_estimate * 3.5)
    prominence = noise_estimate * 1.5


    # fits line to all data, keeps refitting by dropping the points furthest above the line to isolate flat portions
    on_baseline = np.ones(n, dtype = bool)
    for j in range(10):
        m_guess, c_guess = np.polyfit(x[on_baseline] - x.min(), y_noisy[on_baseline], 1)
        line = c_guess + m_guess*(x-x.min())
        on_baseline = y_noisy < line + 2*noise_estimate
    base_guess = [c_guess, m_guess]
    #subtracts baseline from data so curve fitting can occur on a simulated flat baseline at y=0
    y_flat = y_noisy - line

    #identifies peaks in flattened data
    peaks_idx, properties = find_peaks(y_flat, distance = int(sigma_min/sample_spacing), prominence = prominence, height = height_threshold)
    x_peaks = x[peaks_idx]
    y_peaks = properties['peak_heights']

    if len(x_peaks) < 1:
        raise Exception("no peaks detected: nothing rises more than 4x the noise level above the baseline")

    #starting sigma for every peak comes from the width of the tallest detected peak, since the tallest is always a real peak
    #walks left and right from the top until the data drops below half the height, then turns that width into a sigma
    tallest = peaks_idx[int(np.argmax(y_peaks))]
    half = y_flat[tallest] / 2
    left = tallest
    while left > 0 and y_flat[left] > half:
        left -= 1
    right = tallest
    while right < n - 1 and y_flat[right] > half:
        right += 1
    #full width at half max = 2.355 sigma; at least 3 points wide, and no wider than the peak spacing so overlapping guesses don't stack up too tall
    sigma_guess = min(max(right - left, 3) * sample_spacing / 2.355, sigma_min)

    p0 = []
    for mu, h in zip(x_peaks, y_peaks):
        for v in (mu, sigma_guess, h):
            p0.append(v)


    #calls fit_from function and returns important values
    #if noise splits a bump into extra detected peaks, the first fit can run out of tries (seeds 1507, 2411), so retry with more
    try:
        popt, pcov, base, bic_2 = fit_from(p0, base_guess)
    except RuntimeError:
        popt, pcov, base, bic_2 = fit_from(p0, base_guess, max_nfev = 20000)
    best_bic = bic_2
    best_popt = popt
    best_pcov = pcov
    best_base = base


    #while loop removes peaks to lower BIC
    while len(popt) > 3:

        for i in range(0, len(popt), 3):
        # tries removing each peak in turn (not just the closest pair)
        # starts from the current fit minus peak i, instead of starting over from the raw peak heights
            p_red = list(popt[:i]) + list(popt[i+3:])
            # if fit fails, skip removal, otherwise continue testing
            try:
                popt1, pcov1, base1, bic_1 = fit_from(p_red, base)
            except RuntimeError:
                continue

            if bic_1 < best_bic:
                best_bic = bic_1
                best_popt = popt1
                best_pcov = pcov1
                best_base = base1
        if best_bic < bic_2:
            popt, pcov, base, bic_2 = best_popt, best_pcov, best_base, best_bic
        else:
            break

    #while loop removes peaks under 4 times the estimated noise level; if there are low peaks in the dataset, this has the potential to discard them
    while len(popt) > 3:
        min_amp = 4 * fit_noise(popt, base)
        amps = popt[2::3]
        weakest = int(np.argmin(amps))
        if amps[weakest] >= min_amp:
            break
        i = 3*weakest
        try:
            popt, pcov, base, bic_2 = fit_from(list(popt[:i]) + list(popt[i+3:]), base)
        except RuntimeError:
            break
    
    if len(popt) == 3:
        center, height, offset = popt[0], popt[2], popt[1]
        low = max(center - offset, x.min())
        high = min(center + offset, x.max())

        # test two-peak fit if only one peak is detected; if two-peak fit fails, keep single peak and continue
        try:
            double_popt, double_pcov, double_base, double_bic = fit_from([low, offset, height/2, high, offset, height/2], base)
            # same amp filter as the one in the while loop
            min_amp = fit_noise(double_popt, double_base) * 4
            if bic_2 > double_bic and min(double_popt[2::3]) > min_amp:
                popt, pcov, base = double_popt, double_pcov, double_base
        except RuntimeError:
            pass

    # calculates error by pulling from the area and derivatives returned by n_peak_area and variances given by pcov
    area, dads, dada = n_peak_area(popt)
    error_array = []
    for i in range(0, len(popt), 3):
        # retrieves the variances of sigma and amplitude and covariance between the two from pcov
        var_sig = pcov[i+1, i+1]
        var_amp = pcov[i+2, i+2]
        cov_sa = pcov[i+1, i+2]
        k = int(i/3)
        peak_variance = dads[k]**2 * var_sig + dada[k]**2 * var_amp + 2 * dads[k] * dada[k] * cov_sa
        peak_error = float(np.sqrt(peak_variance))
        error_array.append(peak_error)

    return popt, pcov, area, error_array, base


# reads x and y columns from a csv or any text file w columns
def load_data(path, x_col = 0, y_col = 1, skip_rows = 1, delimiter = ","):
    data = np.loadtxt(path, delimiter = delimiter, skiprows = skip_rows, unescols = (x_col, y_col))
    return data[:, 0], data[:, 1]

# plots the data, the full fit, the baseline, and each peak on its own
def plot_fit(x, y, popt, base):
    order = np.argsort(x)
    x_sorted = x[order]
    line = base[0] + base[1]*(x_sorted - x.min())
    plt.scatter(x, y, s = 5, color = "gray", label = "data")
    plt.plot(x_sorted, line + n_gaussian(x_sorted, *popt), color = "black", label = "fit")
    plt.plot(x_sorted, line, "--", color = "gray", label = "baseline")
    for i in range(0, len(popt), 3):
        plt.plot(x_sorted, line + gaussian(x_sorted, popt[i], popt[i+1], popt[i+2]), ":", label = f"peak at {popt[i]:.3g}")
    plt.xlabel("x")
    plt.ylabel("y")
    plt.legend()
    plt.show()
