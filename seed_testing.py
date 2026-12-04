import numpy as np
from peakfit import load_data, fit_peaks, plot_fit, n_gaussian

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

#runs a for loop collecting data from gaussian with start value, end value, total num of data points
x = np.linspace(200,1200,500)
true_curve = [390,10,8,    450,10,8]
y_true = 2 + 0.01*(x-x.min()) + n_gaussian(x, *true_curve)

#tests over many seeds and checks that est curves match true curve (with reasonable error), returning test value means and errors
results, failures, z_scores = [], [], []
true_list = sorted_peaks(true_curve)
worst_sig = 0
worst_amp = 0
for seed in range(1,200):
    rng = np.random.default_rng(seed)
    y_noisy = y_true + rng.normal(0, 0.4, size = x.shape)
    try:
        popt, pcov, area, errors, base = fit_peaks(x, y_noisy)
    except Exception as e:
        results.append(False)
        failures.append([seed, type(e).__name__])
        continue

    success = is_success(popt, true_curve)
    results.append(success)

    if not success:
        failures.append([seed, len(popt) // 3])
        print(f"failed popt: {popt}")
    if len(popt) // 3 == len(true_list):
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

plot_fit(x, y_noisy, popt, base)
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
RETEST TRIAL 5
no failures, sd of z per peak: 0.996, 0.993, worst sig: 0.103, worst amp: 0.134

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
TRIAL 10
200 seeds (1-200) testing params | noise increased to 1.6
success rate 0.13 caused by second peak falling below amp threshold of 4*noise_estimate (6.4)
limitation to the fit, not a bug: for fit to work, peaks need an amp >= about 4*noise (SNR >= 4)
sd of z per peak: 1.05, 1.14, worst sig: 0.133, worst amp: 0.144

---------------------------------------------------------------------------------------------

testing variable x instead of hardcoded window
TRIAL 11
200 seeds (1-200) testing params
two trials, one for negative starting value and one for positive starting value
both ran with 0 failures

---------------------------------------------------------------------------------------------

testing implementation of variable y-value baseline (on a slope or offset)
TRIAL 12
peak [390,10,8,    450,10,8] on x-window from 200 to 1200, floor 2 + 0.01*(x-200), seeds 1-199
no failures, sd of z: 0.997, 0.990, worst sig: 0.084, worst amp: 0.067

"""