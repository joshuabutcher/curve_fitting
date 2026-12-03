# Multi‑Peak Gaussian Fitting with BIC Model Selection

<img width="639" height="462" alt="curve_fit_ex" src="https://github.com/user-attachments/assets/d3e94371-c7d0-4c49-b719-c38beed218fd" />

This project fits gaussian peaks to noisy data. It finds the peaks, guesses starting values, fits them with scipy's curve_fit, and uses BIC (Bayesian Information Criterion) to decide how many peaks are actually there. It also gives you the area of each peak and an error bar on that area.

## How it works
- find_peaks picks out possible peaks (it's set to over-detect on purpose)
- every detected peak gets fit at once
- BIC pruning: tries removing each peak one at a time and keeps the removal if BIC goes down
- amplitude filter: removes any peak shorter than 4x the noise level, even if BIC wants to keep it
- if only one peak is left, it also tries splitting it into two and keeps whichever has the lower BIC (both halves still have to pass the 4x noise rule)
- area = amp * sigma * sqrt(2π), and the error on the area comes from the covariance matrix (pcov), including how sigma and amp move together

## Files
- `seed_testing.py` - the current fitter (`fit_peaks`) plus the test that runs it over lots of random seeds
- `curve_fit.py` - the older version with a plot, kept for reference

## Testing
Every test uses fake data with a known true curve, so I can check the answer. A run only counts as a success if:
- it finds the right number of peaks
- each peak's position is within 0.25 sigma of the truth
- each peak's sigma and amp are within 25% of the truth

I also checked the error bars by measuring how far each fitted area is from the true area in units of its own error bar. If the error bars are honest, that spread should be about 1 and about 95% of runs should land within 2 error bars.

| curve (mu, sigma, amp) | noise | seeds | passed | worst sigma / amp error | error bars |
|---|---|---|---|---|---|
| two separated peaks [12,0.5,8, 7,1.5,6] | 0.4 | 2000-2999 | 1000/1000 | 4.6% / 4.6% | spread ~1.0, 95% within 2 |
| overlapping peaks [9,1,8, 11,1,8] | 0.4 | 1-200 | 200/200 | 10.3%, 13.4% | spread ~1.0, 95% within 2 |
| small peak next to a big one [9,1,10, 12,1,2] | 0.4 | 1-200 | 200/200 | 18% / 13% | spread ~1.0, 95% within 2 |
| single peak [10,1,8] | 0.4 | 1-200 | 200/200 | 2.9% / 2.5% | spread ~1.0, 95% within 2 |
| single peak [10,1,8] | 0.8 | 1-200 | 200/200 | 5.9% / 5.0% | spread ~1.0, 95% within 2 |
| single peak [10,1,8] | 1.6 | 1-200 | 200/200 | ~12% / ~10% | spread ~1.0, 95% within 2 |
| two separated peaks [12,0.5,8, 7,1.5,6] | 1.6 | 1-200 | 26/200 | - | broad peak gets dropped (see limits) |

The full trial notes, including what broke and how I fixed it, are at the bottom of `seed_testing.py`.

## Limitations
-  Any peak shorter than about 4x the noise gets thrown out on purpose. That cuts down on fake peaks, but it also drops real small ones.
- The filter only looks at height. A short, wide peak can have a big area and still get dropped. In the noise 1.6 test, the broad peak had more than double the narrow peak's area and still got cut.
- When peaks overlap a lot, noise can sometimes make the wrong split fit better than the true one. The fit isn't broken there, the data just can't tell the two apart, and the error bars still cover it.
-  The noise estimate uses the flat parts at x < 3 and x > 17, and the starting sigma and peak spacing assume x runs from 0 to 20. Other data will need those numbers changed by hand.
-  It assumes the signal sits on zero. Real spectra usually have a slope or offset, so real data would need a baseline term first.
-  Currently limited to Gaussian peaks.
- Only tested on simulated data so far.

## To-Do
- test on real spectroscopy data
- add a baseline term
- make the noise estimate and starting guesses work for any x-range
- add a calibration curve and error propagation
- try an area-based detection filter instead of height only
