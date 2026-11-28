"""Simultaneous association at an initially vacant competitive binding site."""
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import t


def fraction(time, competitor, tracer_on, tracer_off, kon, koff):
    """Stable positive eigenvalues of the two-state linear mass-action system."""
    a, b = tracer_on + tracer_off, kon * competitor + koff
    gap = np.hypot(a-b, 2*np.sqrt(tracer_on * kon * competitor))
    fast = (a+b+gap)/2
    slow = (a*koff + tracer_off*kon*competitor)/fast
    # f' is a weighted sum of the two eigenmodes. Evaluate the integrated
    # divided difference using its equal-root limit at coalescence.
    i_slow = -np.expm1(-slow*time)/slow
    i_fast = -np.expm1(-fast*time)/fast
    diff = np.zeros_like(i_slow)
    far = gap > 1e-6*fast
    np.divide(i_slow-i_fast, gap, out=diff, where=far)
    u = slow[~far]*time[~far]
    diff[~far] = (1 - (1+u)*np.exp(-u)) / slow[~far]**2
    return tracer_on * (i_fast + (koff-slow)*diff)


def fit_experiment(data, tracer_kon, tracer_koff, tracer_M):
    time, conc, y = (data[k].to_numpy(float) for k in ("time_min","competitor_M","response"))
    out = {"status": "withheld", "diagnostics": [], "estimates": {}}
    reasons = out["diagnostics"]
    pos = np.unique(conc[conc > 0])
    if len(pos) < 2 or not np.any(conc == 0):
        reasons.append("needs tracer-only control and at least two positive competitor levels")
    for _, group in data.groupby("competitor_M"):
        if group.time_min.nunique() < 6 or not (group.time_min == 0).any():
            reasons.append("each trace needs time zero and at least five distinct positive times")
            break
    scale = np.ptp(y)
    if not scale:
        reasons.append("constant signal")
    if reasons:
        return out
    tracer_on = tracer_kon * tracer_M
    time_max = time.max()
    if (tracer_on+tracer_koff)*time_max < 1.:
        reasons.append("observation window shorter than a tracer association time constant")
        return out
    yn = (y-y.min())/scale
    center_off = np.log10(1/time_max)
    center_on = center_off - np.mean(np.log10(pos))
    bounds = ([-3., .001, center_on-6., center_off-5.],
              [2., 20., center_on+6., center_off+5.])

    def predict(q):
        return q[0]+q[1]*fraction(time, conc, tracer_on, tracer_koff, 10.**q[2], 10.**q[3])

    fit = least_squares(lambda q: predict(q)-yn, [0., 1., center_on, center_off], bounds=bounds,
                        ftol=1e-11, xtol=1e-11, gtol=1e-11)
    baseline, amp, lk, lf = fit.x
    predicted = predict(fit.x)*scale+y.min()
    out.update(predicted=predicted.tolist(), residual=(y-predicted).tolist(),
               audit={"kon_M_min": float(10.**lk), "koff_per_min": float(10.**lf),
                      "signal_capacity": float(amp*scale), "baseline": float(baseline*scale+y.min())},
               time_range_min=[float(time.min()), float(time.max())],
               competitor_range_M=[float(conc.min()),float(conc.max())])
    if not fit.success or np.any(fit.active_mask) or np.linalg.cond(fit.jac) > 1e7:
        reasons.append("kinetic parameters not identified in the fitted range")
    if 10.**lf*time_max < .5:
        reasons.append("observation window too short to resolve competitor dissociation")
    if reasons:
        return out
    df = len(y)-4
    cov = np.linalg.inv(fit.jac.T @ fit.jac) * (fit.fun @ fit.fun) / df
    for key, v in [("kon_M_min", [0,0,1,0]), ("koff_per_min", [0,0,0,1]), ("KD_M", [0,0,-1,1])]:
        v = np.array(v)
        m = float(v @ fit.x)
        width = float(t.ppf(.975,df) * np.sqrt(max(0., v @ cov @ v)))
        if not np.isfinite(width) or width > 2.:
            reasons.append("kinetic uncertainty exceeds two log10 units on either side")
            out["estimates"] = {}
            return out
        out["estimates"][key] = {"value": 10.**m, "ci95": [10.**(m-width),10.**(m+width)]}
    out["status"] = "reported"
    return out
