# Multi‑Peak Gaussian Fitting with BIC Model Selection

<img width="640" height="480" alt="peak_fit_ex" src="https://github.com/user-attachments/assets/08ac144d-ecbc-43af-b413-fe21d3921d93" />

This project fits gaussian peaks to noisy data without being told how many peaks there are. It finds the peaks, guesses starting values, fits them along with a straight baseline using scipy's curve_fit, and uses BIC (Bayesian Information Criterion) to decide how many peaks are actually there. It also gives you the area of each peak and an error bar on that area.

## How to use it
Put `peakfit.py` in your folder, then:
```python
from peakfit import load_data, fit_peaks, plot_fit

x, y = load_data("my_spectrum.csv")              # two columns, x then y, with one header line
popt, pcov, area, errors, base = fit_peaks(x, y)
plot_fit(x, y, popt, base)
```
- `popt` is a flat list `[mu, sigma, amp, mu, sigma, amp, ...]`, one group of 3 per peak
- `area` and `errors` are each peak's area and its error bar
- `base` is the baseline `[c, m]`, where the baseline is `c + m*(x - x.min())`

Needs numpy, scipy, and matplotlib.

## How it works
- works on any x-range (negative, not starting at 0, or stored high to low like IR in cm⁻¹)
- estimates the noise by comparing each point to its neighbor, so it doesn't need a flat region picked by hand
- makes a starting guess for the baseline by fitting a line and refitting it without the points sitting on peaks
- find_peaks picks out possible peaks above the baseline (it's set to over-detect on purpose)
- every detected peak gets fit at once, together with the baseline
- BIC pruning: tries removing each peak one at a time and keeps the removal if BIC goes down
- amplitude filter: removes any peak shorter than 4x the noise level, even if BIC wants to keep it
- if only one peak is left, it also tries splitting it into two and keeps whichever has the lower BIC (both halves still have to pass the 4x noise rule)
- area = amp * sigma * sqrt(2π), and the error on the area comes from the covariance matrix (pcov), including how sigma and amp move together

## Files
- `peakfit.py` - the tool: `fit_peaks`, `load_data`, `plot_fit`
- `seed_testing.py` - tests the fitter over lots of random seeds, plus the full trial log

## Testing
Every test uses fake data with a known true curve, so I can check the answer. A run only counts as a success if:
- it finds the right number of peaks
- each peak's position is within 0.25 sigma of the truth
- each peak's sigma and amp are within 25% of the truth

I also checked the error bars by measuring how far each fitted area is from the true area in units of its own error bar. If the error bars are honest, that spread should be about 1 and about 95% of runs should land within 2 error bars.

| curve (mu, sigma, amp) | noise | seeds | passed | worst sigma / amp error | error bars |
|---|---|---|---|---|---|
| two separated peaks [12,0.5,8, 7,1.5,6] | 0.4 | 2000-2999 | 1000/1000 | 4.6% / 4.6% | spread ~1.0, 95% within 2 |
| overlapping peaks [9,1,8, 11,1,8] | 0.4 | 1-200 | 200/200 | 10.3% / 13.4% | spread ~1.0, 95% within 2 |
| small peak next to a big one [9,1,10, 12,1,2] | 0.4 | 1-200 | 200/200 | 18% / 13% | spread ~1.0, 95% within 2 |
| single peak [10,1,8] | 0.4 | 1-200 | 200/200 | 2.9% / 2.5% | spread ~1.0, 95% within 2 |
| single peak [10,1,8] | 0.8 | 1-200 | 200/200 | 5.9% / 5.0% | spread ~1.0, 95% within 2 |
| single peak [10,1,8] | 1.6 | 1-200 | 200/200 | ~12% / ~10% | spread ~1.0, 95% within 2 |
| two separated peaks [12,0.5,8, 7,1.5,6] | 1.6 | 1-200 | 26/200 | - | broad peak gets dropped (see limits) |
| [390,10,8, 450,10,8], x from 200 to 1200 | 0.4 | 1-199 | 199/199 | 8.1% / 6.5% | spread 0.996, 0.981 |
| same, sitting on a sloped floor 2 + 0.01*(x - 200) | 0.4 | 1-199 | 199/199 | 8.4% / 6.7% | spread 0.997, 0.990 |

The last row has the floor rising by 10 under peaks that are only 8 tall, and the results barely changed.

I also tried the simpler way of handling the baseline: estimate a line, subtract it, then fit the peaks. On the separated curve that put the baseline 0.16 too high and only 16% of runs had the broad peak's true area within 2 error bars, so the baseline gets fit together with the peaks instead.

The full trial notes, including what broke and how I fixed it, are at the bottom of `seed_testing.py`.

## Limitations
- Any peak shorter than about 4x the noise gets thrown out on purpose. That cuts down on fake peaks, but it also drops real small ones. For example, two IR bands at 2316 and 2308 cm⁻¹ with heights 1.0 and 0.7 at noise 0.2 came back as one peak 49 out of 50 times.
- If you already know how many peaks there are and roughly where, plain curve_fit with that many peaks is the better choice. This tool is for when you don't know.
- The filter only looks at height. A short, wide peak can have a big area and still get dropped. In the noise 1.6 test, the broad peak had more than double the narrow peak's area and still got cut.
- When peaks overlap a lot, noise can sometimes make the wrong split fit better than the true one. The fit isn't broken there, the data just can't tell the two apart, and the error bars still cover it.
- Peaks closer together than 5% of the x-range get merged during detection, so for a wide spectrum it's best to cut the data down to the region you care about.
- The baseline is a straight line. A curved background (like fluorescence in Raman) isn't handled.
- Currently limited to Gaussian peaks.
- Only tested on simulated data so far.

## To-Do
- test on real spectroscopy data
- add Lorentzian peaks and let BIC pick the peak shape
- add a calibration curve
- try an area-based detection filter instead of height only
- make the 5% peak spacing a setting
