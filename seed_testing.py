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

#takes a flat list [mu, sigma, amp, mu, sigma, amp, ...] and returns a list of peaks sorted by mu
def sorted_peaks(params):
    peaks = []
    for i in range(0, len(params), 3):
        peaks.append([params[i], params[i+1], params[i+2]])
    peaks.sort()
    return peaks

#checks if the fitted curve is close enough to the true curve, returns True or False
def is_success(popt, true_curve, mu_tol = 0.25, rel_tol = 0.25):
    fit_list = sorted_peaks(popt)
    true_list = sorted_peaks(true_curve)

    #wrong number of peaks is an automatic fail
    if len(fit_list) != len(true_list):
        return False
    
#mu must be within mu_tol * true sigma, sigma and amp must be within rel_tol of the true values
    for k in range(len(true_list)):
        mu_f, sig_f, amp_f = fit_list[k]
        mu_t, sig_t, amp_t = true_list[k]
        if abs(mu_f - mu_t) > mu_tol * sig_t:
            return False
        if abs(sig_f - sig_t) > rel_tol * sig_t:
            return False
        if abs(amp_f - amp_t) > rel_tol * amp_t:
            return False
    return True

def fit_peaks(x, y_noisy):

    n = len(x)

    #fits peaks to a gaussian curve and returns popt, pcov, and BIC
    #max_nfev is how many tries curve_fit gets before giving up; None uses scipy's default
    def fit_from(p0, max_nfev = None):
        peak_count = len(p0)//3
        bounds = ([x.min(), (x[1]-x[0]), 0]*peak_count, [x.max(),x.max()-x.min(),np.inf]*peak_count) # bounds from x-min to x-max for mu and 0 to inf for sigma and amp
        popt, pcov = curve_fit(n_gaussian, x, y_noisy, p0=p0, bounds=bounds, max_nfev=max_nfev)
        rss = np.sum((y_noisy - n_gaussian(x, *popt))**2)
        bic = n*np.log(rss/n) + 3*peak_count*np.log(n)
        return popt, pcov, bic

    #manipulating constraints of find peaks to limit effect of noise
    sigma_min = 1 # can be variable
    sample_spacing = x[1] - x[0]
    #noise estimate | works for this data, must find flat area for this test if real data doesn't fit to 0<x<20 as well as this
    low_baseline = 3
    high_baseline = 17
    edge_region = y_noisy[(x < low_baseline) | (x > high_baseline)]
    noise_estimate = np.std(edge_region)
    height_threshold = np.mean(edge_region) + 4 * noise_estimate
    # let find_peaks over-detect peaks so BIC test can run (changed from prominence = noise_estimate * 3.5)
    prominence = noise_estimate * 1.5

    #identifies peaks in the noisy data and prints them
    peaks_idx, properties = find_peaks(y_noisy, distance = int(sigma_min/sample_spacing), prominence = prominence, height = height_threshold)
    x_peaks = x[peaks_idx]
    y_peaks = properties['peak_heights']

    if len(x_peaks) < 1:
        raise Exception("no peaks detected")

    # builds the starting guess from the detected peaks with a flat sigma of 1, same as before
    p0 = []
    for mu, h in zip(x_peaks, y_peaks):
        for v in (mu, 1, h):
            p0.append(v)

    #calls fit_from function and returns important values
    #if noise splits a bump into extra detected peaks, the first fit can run out of tries (seeds 1507, 2411), so retry with more
    try:
        popt, pcov, bic_2 = fit_from(p0)
    except RuntimeError:
        popt, pcov, bic_2 = fit_from(p0, max_nfev = 20000)
    best_bic = bic_2
    best_popt = popt
    best_pcov = pcov


    #while loop removes peaks to lower BIC
    while len(popt) > 3:

        for i in range(0, len(popt), 3):
        # tries removing each peak in turn (not just the closest pair)
        # starts from the current fit minus peak i, instead of starting over from the raw peak heights
            p_red = list(popt[:i]) + list(popt[i+3:])
            # if fit fails, skip removal, otherwise continue testing
            try:
                popt1, pcov1, bic_1 = fit_from(p_red)
            except RuntimeError:
                continue

            if bic_1 < best_bic:
                best_bic = bic_1
                best_popt = popt1
                best_pcov = pcov1
        if best_bic < bic_2:
            popt, pcov, bic_2 = best_popt, best_pcov, best_bic
        else:
            break

    #while loop removes peaks under 4 times the estimated noise level; if there are low peaks in the dataset, this has the potential to discard them
    while len(popt) > 3:
        noise_fit = np.sqrt(np.sum((y_noisy - n_gaussian(x, *popt))**2) / (n - len(popt)))
        min_amp = 4 * noise_fit
        amps = popt[2::3]
        weakest = int(np.argmin(amps))
        if amps[weakest] >= min_amp:
            break
        i = 3*weakest
        try:
            popt, pcov, bic_2 = fit_from(list(popt[:i]) + list(popt[i+3:]))
        except RuntimeError:
            break
    
    if len(popt) == 3:
        center, height, offset = popt[0], popt[2], 1
        low = max(center - offset, x.min())
        high = min(center + offset, x.max())

        # test two-peak fit if only one peak is detected; if two-peak fit fails, keep single peak and continue
        try:
            double_popt, double_pcov, double_bic = fit_from([low, 1, height/2, high, 1, height/2])
            # same amp filter as the one in the while loop
            noise_estimate = np.sqrt(np.sum((y_noisy - n_gaussian(x, *double_popt))**2) / (n - len(double_popt)))
            min_amp = noise_estimate * 4
            if bic_2 > double_bic and min(double_popt[2::3]) > min_amp:
                popt, pcov = double_popt, double_pcov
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

    return popt, pcov, area, error_array

#runs a for loop collecting data from gaussian with start value, end value, total num of data points
x = np.linspace(0,20,500)
true_curve = [12,0.5,8,   7,1.5,6]
y_true = n_gaussian(x, *true_curve)

#tests over many seeds and checks that est curves match true curve (with reasonable error), returning test value means and errors
results, failures, z_scores = [], [], []
true_list = sorted_peaks(true_curve)
worst_sig = 0
worst_amp = 0
for seed in range(0,200):
    rng = np.random.default_rng(seed)
    y_noisy = y_true + rng.normal(0, 1.6, size = x.shape)
    try:
        popt, pcov, area, errors = fit_peaks(x, y_noisy)
    except Exception as e:
        results.append(False)
        failures.append([seed, type(e).__name__])
        continue

    success = is_success(popt, true_curve)
    results.append(success)

    if not success:
        failures.append([seed, len(popt) // 3])
        print(f"failed popt: {popt}")
    else:
        #pairs each fitted peak's mu with its area and error so they can be sorted together
        pairs = []
        for k in range(len(area)):
            pairs.append([popt[3*k], area[k], errors[k]])
        pairs.sort()

        #how far the fitted area is from the true area, in units of its own error bar
        z_row = []
        for k in range(len(pairs)):
            true_area = true_list[k][1] * true_list[k][2] * np.sqrt(2*np.pi)
            z_row.append((pairs[k][1] - true_area) / pairs[k][2])
        z_scores.append(z_row)

        fit_list = sorted_peaks(popt)
        for k in range(len(true_list)):
            sig_rel = abs(fit_list[k][1] - true_list[k][1]) / true_list[k][1]
            amp_rel = abs(fit_list[k][2] - true_list[k][2]) / true_list[k][2]
            worst_sig = max(worst_sig, sig_rel)
            worst_amp = max(worst_amp, amp_rel)

z_scores = np.array(z_scores)
print(f"success rate: {np.mean(results)}")
print(f"failures: {failures}")
print(f"error bar check, sd of z per peak (should be near 1): {np.std(z_scores, axis=0)}")
print(f"within 2 error bars (should be near 0.95): {np.mean(np.abs(z_scores) < 2, axis=0)}")
print(f"worst sig: {worst_sig}")
print(f"worst amp: {worst_amp}")

"""
peak tested for trials 1-4: [12,0.5,8,    7,1.5,6]
TRIAL 1 (only testing less peaks):
sampled seeds 1-200
98.5 percent correctly identified two peaks
3 seeds failed: seed 17 (3 peaks), seed 95 (3 peaks), seed 198 (6 peaks)
seed 17 failure caused by noise spike, so increased lower bound of x to 2.5(x[1]-x[0])

made edits to test each individual peak removal against BIC (rather than 2 closest)
to attempt to correct seed 95 and 198
RETEST TRIAL 1:
same sample, failed at 5 seeds (1, 17, 95, 120, 182)
edits fixed seed 198 but caused failure at 1, 120, 182
seeds 1 and 182 failed to generate a popt
reverted back to x lower bound of x[1]-x[0], fixed all but seeds 17 and 95 (99 percent identified two peaks)

TRIAL 2
1000 seeds (seeds 1000-1999)
0.993 success (7 failures)
seed 1507 RuntimeError, all other seeds (1095, 1216, 1405, 1460, 1671, 1828) found an extra peak
added amp > 4 * noise_estimate filter then retested the failed cases, with success for all but seed 1507
RETEST TRIAL 2:
.999 success (only 1 failure)
seed 1507 RuntimeError last persisting failure

TRIAL 3
100 seeds (seeds 100-199)
tested actual parameters within reasonable error rather than just correctly identifying peak number
no failures, sd of z per peak: 1.06, 0.998, worst sig: 0.048, worst amp: 0.036

TRIAL 4
1000 seeds (seeds 2000-2999)
no failures, sd of z per peak: 0.96, 0.95, worst sig: 0.046, worst amp: 0.046


testing peak [9,1,8,    11,1,8]
TRIAL 5
200 seeds (1-200) still testing actual parameters within reasonable error, not just peak count
3 failures
2 failures (2026, 2098) actually converged to peaks with improved BIC based on dataset, so not necessarily a problem
1 failure due to RuntimeError; now RuntimeError retriggers fit_from function so that the seed converges (fixed on next trial)

testing peak [9,1,10,    12,1,2]
TRIAL 6
200 seeds (1-200) testing params
no failures, sd of z per peak: 0.95, 1.01, worst sig: 0.18, worst amp: 0.13
small peak sits around 25% above noise cut off and wasn't discarded in this sample

testing peak [10,1,8]
TRIAL 7
200 seeds (1-200) testing params (specifically testing the peak-splitting when only one peak is detected)
0 failures, sd of z per peak: 0.99, worst sig: 0.029, worst amp: 0.025

---------------------------------------------------------------------------------------------

testing noise level to find breaking point
testing peak [10,1,8]
TRIAL 8
200 seeds (1-200) testing params | noise increased to 0.8
no failures, sd of z per peak: 0.99, worst sig: 0.059, worst amp: 0.05

TRIAL 9
200 seeds (1-200) testing params | noise increased to 1.6
1 failure (seed 144 - detected two peaks) | 99.5% success rate
sd of z per peak: 0.999, worst sig: 0.123, worst amp: 0.104
single vs double block didn't have amplitude filter.  after adding amp filter,
two-peak detection was blocked in seed 144, making failure count 0

testing peak [12,0.5,8,   7,1.5,6]
200 seeds (1-200) testing params | noise increased to 1.6

"""