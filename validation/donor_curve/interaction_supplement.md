# Supplementary donor-by-drug adequacy screen

## Why the rule changed

After the registered simulation at 3841399, a post-hoc challenge applied opposing, candidate-specific high-dose shifts to the synthetic fixture. For D01–D06 use +15 and for D07–D12 use −15 response units instead of the original +13 difference; the added response is (signed 15 − 13) × x^1.25 / (x^1.25 + 0.8^1.25) on candidate wells. This transformation uses the fixed midpoint and therefore approximates a pure donor-specific asymptote change. The original gates reported a common −1.185 difference (approximate 95% interval −3.976 to 1.606) despite the opposing shifts. Existing benchmark and calibration results remain as first-attempt evidence.

## Proposed screen

At each donor’s empirical-Bayes estimates, form two local derivatives of response, w.r.t. high-dose response (f) and log midpoint (−(Emax − baseline) × Hill × f × (1−f)). Project residuals onto these two columns and then onto an expanded four-column basis including the derivatives interacted with drug. Include two global sensitivity columns for the shared baseline and Hill in both projections and two global drug contrast sensitivity columns in the reduced projection. This nests the common contrast within donor-specific contrasts. Pool the residual sums of squares. The approximate F screen uses 2(D−1) numerator and N−4D−2 denominator degrees of freedom for full-rank donor blocks, with D donors and N cell means. A p value below 0.001 flags incompatible shared between-drug contrasts. Withhold both model contrasts on a flag or an unavailable screen. This local screen addresses model adequacy. It does not estimate drug-by-donor variance or responder probabilities.

## Registered new scenarios

Freeze this supplement and its script before drawing any *new* simulations. Seed 1702001; 12 independent donors, 9 concentrations, 2 wells/cell, fixed low-dose response 5, Hill 1.25, donor common SD(log midpoint) 0.28 and SD(high-dose response) 4, independent well SD 2.4. The first six donors get the positive sign in interaction designs; the remaining six get the negative sign. Reference midpoint = 2, high-dose response = 72. Candidate values are 0.8 and 85 except for the changed parameter in the interaction scenarios.

- Clean model, 80 draws. Require flag rate ≤0.10 and reportability ≥0.90 for each model contrast.
- Opposing high-dose treatment effects +15/−15 (candidate asymptote 72 ± 15), 60 draws. Require flag rate ≥0.90 and withholding ≥0.90 for each model contrast.
- Opposing midpoint ratios 2 and 1/2 (candidate midpoint 2 × 2^sign), 60 draws. Same criteria.
- Weak opposing high-dose shifts ±3 and midpoint ratios 1.2 and 1/1.2, 30 draws per design, descriptive. Record false negatives and withholding; no criterion was assigned.
- Save every draw, gate availability and Monte Carlo SEs. Count numerical exceptions in all rate denominators. Rerun the *unchanged* original registered calibration and numerical oracle on the revised fitter, retain earlier results and any misses.
