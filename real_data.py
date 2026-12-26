import numpy as np
from peakfit import fit_peaks, plot_fit
import jcamp
data = jcamp.readfile("ethyl_acetate.jdx")

x = np.array(data["x"])
y = np.array(data["y"])
print(f"x runs from {x[0]} to {x[-1]}, {len(x)} points")
print(f"y units: {data.get('yunits')}, y from {y.min():.3f} to {y.max():.3f}")

if "TRANS" in str(data.get("yunits")).upper():
    if y.max() > 1.5:
        y = y/100
    y = -np.log10(y)

keep = (x > 1650) & (x < 1850)
x = x[keep]
y = y[keep]

popt, pcov, area, errors, base = fit_peaks(x, y)
for i in range(0, len(popt), 3):
    k = i // 3
    print(f"peak at {popt[i]:.1f}, sigma {popt[i+1]:.2f}, amp {popt[i+2]:.3f}, area {area[k]:.3f} +/- {errors[k]:.3f}")
print(f"baseline: c = {base[0]:.4f}, m = {base[1]:.6f}")
plot_fit(x, y, popt, base)

"""
REAL DATA TEST 1
ethyl acetate IR, NIST WebBook

C=O, 1650-1850 cm-1
peak at 1734.1, sigma 11.42, amp 2.477, area 70.91 +/- 2.80
extra peak at 1710.0, sigma 55.97, amp 0.480, area 67.28 +/- 88.28
baseline c = -0.16 (pulled below zero)
band is saturated: transmittance bottoms out at 0.001, so the top is chopped flat at absorbance around 2.7,
so no peak shape can fit the top and the area can't be trusted
the extra peak is a wide hump the fit added to cover the long tails on both sides, error bigger than
its own area, sign the band shape isn't gaussian (lorentzian has long tails built in)
every strong band in this file is saturated: 1044, 1232, 1367, 1737 cm-1

CH, 1400-1500 cm-1 (not saturated, max absorbance 0.6)
3 peaks: 1442.0 (area 8.88 +/- 0.70), 1462.0 (1.86 +/- 0.36), 1475.2 (2.71 +/- 0.23)
misses the sharp top near 1445 and a shoulder near 1425, bands are more crowded than the test curves

CH, 2850-3050 cm-1 (max absorbance 1.16)
2 peaks: 2958.4 (sigma 55.4, area 51.6 +/- 9.1) and 2983.6 (sigma 9.3, area 17.1 +/- 0.5)
broad peak again likely covering tails or several overlapping bands

takeaways
- check for saturation (flat-topped bands) before trusting any peak area
- gaussian tails don't match real IR bands, next step: add lorentzian and let BIC pick the shape
"""
