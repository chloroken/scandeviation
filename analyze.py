"""Reproduce the scan-deviation analysis from deviation_scans.csv. Needs numpy and scipy."""
import csv, numpy as np
from scipy import stats

STAT, BASE = 0.1125, 0.5            # Scan Deviation stat (AU) and base scan range (AU), combat probes
rows = [r for r in csv.DictReader(open("deviation_scans.csv")) if r["included"] == "yes"]
R = np.array([float(r["probe_range_au"]) for r in rows])
S = np.array([float(r["signal_pct"]) for r in rows]) / 100
D = np.array([float(r["distance_au"]) for r in rows])

limit = STAT * (R / BASE) * (1 - S) ** 2
u = D / limit
print(f"scans {len(D)}  over limit {(u > 1).sum()}  largest {u.max():.3f}  average {u.mean():.3f}")
for name, t in (("even 0..limit", u), ("disc", u ** 2), ("ball", u ** 3)):
    print(f"{name:14s} KS p = {stats.kstest(t, 'uniform').pvalue:.4f}")

# free fit of size c and exponent p, assuming an even spread from 0 to c*STAT*(R/BASE)*(1-S)^p
best = min((np.sum(np.log(c * STAT * (R / BASE) * (1 - S) ** p)), c, p)
           for p in np.linspace(1.5, 3, 151) for c in np.linspace(.8, 1.4, 121)
           if np.all(D < c * STAT * (R / BASE) * (1 - S) ** p))
print(f"free fit: size {best[1]:.3f} x stat, exponent {best[2]:.2f}")
