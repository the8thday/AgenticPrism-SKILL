"""Black–Leff concentration-response curves and paired functional selectivity."""
import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit
from scipy.stats import t


def fit_curve(curve, system):
    dose = curve.dose_M.to_numpy(float)
    y = curve.response.to_numpy(float)
    pos = dose[dose > 0]
    out = {"status": "withheld", "diagnostics": [], "estimates": {}}
    reasons = out["diagnostics"]
    if len(np.unique(pos)) < 6 or not np.any(dose == 0):
        reasons.append("needs vehicle and six distinct positive concentrations")
        return out
    low, high = np.log10([pos.min(), pos.max()])
    basal, maximum, n = (system[k] for k in ("basal", "maximum", "slope"))
    observed = (y - basal) / (maximum - basal)
    loga = np.full(len(dose), -np.inf)
    np.log(dose, out=loga, where=dose > 0)
    log10 = np.log(10.)

    def predicted(q):
        # q = log10(tau), log10(KA in M). a/(KA+a) via logaddexp.
        return expit(n * (log10*q[0] + loga - np.logaddexp(log10*q[1], loga)))

    fit = least_squares(lambda q: predicted(q) - observed, [0., (low+high)/2],
                        bounds=([-6., low-4], [6., high+4]), ftol=1e-11, gtol=1e-11)
    ltau, lka = fit.x
    yh = predicted(fit.x)
    out["predicted"] = (basal + (maximum-basal)*yh).tolist()
    out["residual"] = (y - np.array(out["predicted"])).tolist()
    out["tested_M"] = [float(pos.min()), float(pos.max())]
    out["audit"] = {"log10_tau": float(ltau), "log10_KA_M": float(lka)}
    if not fit.success or np.any(fit.active_mask) or np.linalg.cond(fit.jac) > 1e6:
        reasons.append("operational parameters weakly identified")
    if not low <= lka <= high:
        reasons.append("KA outside tested positive range")
    groups = curve.groupby("dose_M").response.mean()
    if groups.iloc[-1] <= groups.iloc[0] or np.ptp(yh) < .05:
        reasons.append("no supported increasing response")
    if reasons:
        return out
    df = len(y) - 2
    covariance = np.linalg.inv(fit.jac.T @ fit.jac) * (fit.fun @ fit.fun) / df
    for name, contrast, transform in [("tau", [1., 0.], True), ("KA_M", [0., 1.], True),
                                      ("log10_tau_KA", [1., -1.], False)]:
        v = np.array(contrast)
        value = float(v @ fit.x)
        width = float(t.ppf(.975, df)*np.sqrt(max(0., v @ covariance @ v)))
        if not np.isfinite(width) or width > 2.:
            reasons.append(f"{name} uncertainty exceeds two log10 units on either side")
            out["estimates"] = {}
            return out
        vals = np.array([value, value-width, value+width])
        if transform:
            vals = 10.**vals
        out["estimates"][name] = {"value": float(vals[0]), "ci95": vals[1:].tolist()}
    out["status"] = "reported"
    return out


def analyze_bias(data, pathways, ligands, systems):
    reference, test = ligands
    fits, contrasts, reasons = [], [], []
    for experiment, part in data.groupby("experiment", sort=False):
        delta = {}
        for pathway in pathways:
            estimates = {}
            for ligand in ligands:
                curve = part[(part.pathway == pathway) & (part.ligand == ligand)]
                fit = fit_curve(curve, systems[pathway])
                fits.append({"experiment": experiment, "pathway": pathway, "ligand": ligand,
                             "observations": curve.to_dict("records"), **fit})
                if fit["status"] == "reported":
                    estimates[ligand] = fit["estimates"]["log10_tau_KA"]["value"]
                else:
                    reasons.append(f"{experiment}/{pathway}/{ligand}: " + ", ".join(fit["diagnostics"]))
            if len(estimates) == 2:
                delta[pathway] = estimates[test] - estimates[reference]
        if len(delta) == 2:
            contrasts.append({"experiment": experiment, "pathway_deltas": delta,
                              "difference": delta[pathways[0]]-delta[pathways[1]]})
    if len(contrasts) < 3:
        reasons.append("fewer than three complete independent paired experiments")
    out = {"status": "withheld", "diagnostics": reasons, "estimates": {}, "fits": fits,
           "experiment_contrasts": contrasts}
    if reasons:
        return out
    values = np.array([r["difference"] for r in contrasts])
    m = float(values.mean())
    width = float(t.ppf(.975, len(values)-1)*np.std(values, ddof=1)/np.sqrt(len(values)))
    if width < 1e-12 or abs(m)+width > 300:
        reasons.append("between-experiment uncertainty unresolved")
        return out
    out.update(status="reported", estimates={
        "delta_delta_log10_tau_KA": {"value": m, "ci95": [m-width, m+width]},
        "bias_factor": {"value": 10.**m, "ci95": [10.**(m-width), 10.**(m+width)]}})
    return out
