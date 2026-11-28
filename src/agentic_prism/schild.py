"""Within-experiment global Gaddum/Schild fits on independent, replicated response units."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import least_squares
from scipy.special import expit

from .enzyme_kinetics import MOLAR
from .evidence_schild_0160 import CALIBRATION

DESIGN = {"agonist", "antagonist", "agonist_unit", "antagonist_unit", "response_unit",
          "endpoint", "independent_unit", "independence_rationale", "equilibrium_rationale",
          "shared_shape_rationale"}
COLUMNS = ["experiment", "unit_id", "agonist", "antagonist", "response"]
LN10 = np.log(10.)


def resolve_config(raw):
    required = {"analysis_type", "input", "source", "design", "slope_mode", "slope_rationale"}
    if required - raw.keys() or raw.keys() - required - {"report", "schema_version"}:
        raise ValueError("Declare the Schild configuration fields in the input contract")
    design = raw["design"]
    if not isinstance(design, dict) or set(design) != DESIGN:
        raise ValueError("Declare all assay and independence fields in design")
    for key, v in {**design, **{k: raw[k] for k in ("source", "input", "slope_rationale")}}.items():
        if not isinstance(v, str) or not v.strip():
            raise ValueError(f"Declare {key}")
    if raw.get("schema_version", 1) != 1 or raw["analysis_type"] != "schild_gaddum":
        raise ValueError("Unsupported Schild schema")
    if design["independent_unit"] != "one_independent_preparation_per_row":
        raise ValueError("Each preparation must contribute one endpoint at one dose combination")
    if any(design[k] not in MOLAR for k in ("agonist_unit", "antagonist_unit")):
        raise ValueError("Declare linear molar concentration units")
    if raw["slope_mode"] not in ("free", "fixed_one"):
        raise ValueError("Declare free or fixed_one prospectively")
    report = raw.get("report", {"plot_style": "prism_like"})
    if not isinstance(report, dict) or set(report) != {"plot_style"} or report["plot_style"] not in ("standard", "prism_like"):
        raise ValueError("Unsupported plot style")
    return dict(raw, schema_version=1, report=report)


def load_data(path, cfg):
    data = pd.read_csv(path, dtype=str, keep_default_na=False)
    if set(data) != set(COLUMNS) or data.empty:
        raise ValueError("Provide one row per independent unit with exactly the documented columns")
    for key in ("experiment", "unit_id"):
        if data[key].str.strip().eq("").any() or not data[key].eq(data[key].str.strip()).all():
            raise ValueError(f"Blank or padded {key}")
    if data.duplicated(["experiment", "unit_id"]).any():
        raise ValueError("Repeated unit_id within experiment; repeated measurements are unsupported")
    for key in ("agonist", "antagonist", "response"):
        data[key] = pd.to_numeric(data[key], errors="raise").astype(float)
        if not np.isfinite(data[key]).all():
            raise ValueError(f"Nonfinite {key}")
    for key in ("agonist", "antagonist"):
        if data[key].lt(0).any():
            raise ValueError("Concentrations must be nonnegative and on the linear scale")
        data[key] *= MOLAR[cfg["design"][key + "_unit"]]
    return data


def _log_dose(values):
    result = np.full(len(values), -np.inf)
    np.log10(values, where=values > 0, out=result)
    return result


def _shift(log_b, pa2, slope):
    return np.logaddexp(0, LN10 * slope * (log_b + pa2)) / LN10


def fit_experiment(d, mode):
    a, b, y = (d[k].to_numpy(float) for k in ("agonist", "antagonist", "response"))
    by_b = d.groupby("antagonist", sort=True)
    bpos = np.unique(b[b > 0])
    groups = d.groupby(["agonist", "antagonist"]).response
    pure_df = len(d) - groups.ngroups
    out = {"status": "withheld", "estimates": {}, "diagnostics": [], "n_units": len(d)}
    reasons = out["diagnostics"]
    if not np.any(b == 0) or len(bpos) < 3:
        reasons.append("requires control and three distinct positive antagonist levels")
    if any(g.agonist[g.agonist > 0].nunique() < 5 for _, g in by_b):
        reasons.append("requires five distinct positive agonist concentrations on every curve")
    if pure_df < 1:
        reasons.append("independent replication at a dose combination required for pure error")
    scale = np.ptp(y)
    if scale == 0:
        reasons.append("constant response")
    if reasons:
        return out

    la, lb = _log_dose(a), _log_dose(b)
    amin, amax = la[a > 0].min(), la.max()
    low_b, high_b = np.log10(bpos[[0, -1]])
    offset = y.min()
    yn = (y - offset) / scale
    lower = [-3, .001, amin - 3, -4, -high_b - 3]
    upper = [2, 6, amax + 3, 4, -low_b + 3]
    control = d[d.antagonist == 0].groupby("agonist").response.mean()
    control = control[control.index > 0]
    ec_start = np.log10((control - (offset + .5 * scale)).abs().idxmin())
    start = [0, 1, ec_start, 0, -(low_b + high_b) / 2]
    if mode == "free":
        start.append(0.)
        lower.append(-4.)
        upper.append(4.)

    def predict(q):
        slope = np.exp(q[5]) if mode == "free" else 1.
        mid = q[2] + _shift(lb, q[4], slope)
        return q[0] + q[1] * expit(LN10 * np.exp(q[3]) * (la - mid))

    fit = least_squares(lambda q: predict(q) - yn, start, bounds=(lower, upper),
                        ftol=1e-11, xtol=1e-11, gtol=1e-11)
    q = fit.x
    slope = float(np.exp(q[5])) if mode == "free" else 1.
    fitted = predict(q) * scale + offset
    df = len(y) - len(q)
    rss = float(fit.fun @ fit.fun)
    pure = float(np.sum(((d.response - groups.transform("mean")) / scale) ** 2))
    lack_df = groups.ngroups - len(q)
    out["audit_fit"] = {"bottom": float(offset + scale * q[0]), "top": float(offset + scale * (q[0] + q[1])),
                        "control_log10_ec50_M": float(q[2]), "hill_slope": float(np.exp(q[3])),
                        "pA2": float(q[4]), "schild_slope": slope}
    out["predicted"] = fitted.tolist()
    out["residuals"] = (y - fitted).tolist()
    out["ranges_M"] = [{"antagonist": float(level), "agonist": [float(part.agonist.min()), float(part.agonist.max())]}
                       for level, part in by_b]
    if not fit.success or np.any(fit.active_mask):
        reasons.append("optimizer did not converge in the parameter interior")
    if not -high_b <= q[4] <= -low_b:
        reasons.append("twofold shift outside measured positive antagonist range")
    for level, part in by_b:
        logec = q[2] + _shift(_log_dose(np.array([level])), q[4], slope)[0]
        if not np.log10(part.agonist[part.agonist > 0].min()) <= logec <= np.log10(part.agonist.max()):
            reasons.append(f"EC50 outside measured positive agonist range at {level:g} M")
    p = None
    if pure <= 1e-24 or lack_df <= 0:
        reasons.append("lack-of-fit test unavailable")
    else:
        f_value = max(0., rss - pure) / lack_df / (pure / pure_df)
        p = float(stats.f.sf(f_value, lack_df, pure_df))
        if p < .01:
            reasons.append("replicate lack-of-fit F test p < 0.01")
    out["lack_of_fit"] = {"df": [lack_df, pure_df], "p_value": p, "alpha": .01}
    if np.linalg.cond(fit.jac) > 1e8:
        reasons.append("unstable parameter information")
    if reasons:
        return out
    _, singular, vt = np.linalg.svd(fit.jac, full_matrices=False)
    se = np.sqrt(np.sum((vt.T / singular) ** 2, axis=1) * rss / df)
    width = stats.t.ppf(.975, df) * se
    pa_ci = [float(q[4] - width[4]), float(q[4] + width[4])]
    slope_ci = None
    if mode == "free":
        limits = np.array([q[5] - width[5], q[5] + width[5]])
        if limits[0] < -4 or limits[1] > 4:
            reasons.append("slope uncertainty extends beyond numerical support")
            return out
        slope_ci = np.exp(limits).tolist()
    if pa_ci[0] < lower[4] or pa_ci[1] > upper[4]:
        reasons.append("pA2 uncertainty extends beyond numerical support")
        return out
    out.update(status="reported", estimates={"pA2": {"value": float(q[4]), "ci95": pa_ci},
               "schild_slope": {"value": slope, "ci95": slope_ci, "mode": mode}})
    return out


def compute(data, cfg):
    primary, details, failing = {}, [], []
    notes = ["pA2 is the negative log10 molar antagonist concentration for a twofold agonist EC50 shift.",
             f"Schild slope mode {cfg['slope_mode']} was declared: {cfg['slope_rationale']}",
             "Equal-weight fits and approximate 95% t intervals apply within each experiment only.",
             "This functional fit alone does not establish competitive binding or equilibrium affinity."]
    scenario = next(row for row in CALIBRATION["scenarios"]
                    if row["mode"] == cfg["slope_mode"] and not row["falling_plateau"])
    coverage = scenario["coverage_given_reported"]["pA2"]
    notes.append(f"Registered simulation: conditional pA2 interval coverage was {coverage['count']}/"
                 f"{coverage['denominator']} ({coverage['rate']:.1%}) under this slope mode. "
                 "Coverage depends on the design and reporting gates.")
    notes.append("The published Figure 5B global estimate has not been reproduced from original observations.")
    for experiment, part in data.groupby("experiment", sort=False):
        fit = fit_experiment(part, cfg["slope_mode"])
        primary[experiment] = {k: fit[k] for k in ("status", "estimates", "diagnostics", "n_units")}
        if fit["diagnostics"]:
            failing.append(experiment)
            notes.append(f"{experiment}: estimates withheld. " + "; ".join(fit["diagnostics"]))
        details.append({"experiment": experiment, "observations_M": part[COLUMNS[1:]].to_dict("records"), **fit})
    return {"analysis_type": "schild_gaddum", "primary": primary, "experiments": details,
            "validation_evidence": {"calibration": CALIBRATION, "published_example": "unmet"},
            "must_mention": notes, "failing_items": failing, "limitations": [
                "Independent, constant-variance response errors and common plateaus/Hill slope assumed.",
                "A non-significant lack-of-fit test cannot establish parallelism.",
                "The published Figure 5B estimate has not been reproduced from original observations."]}


def render(run, result, style):
    import matplotlib.pyplot as plt
    from . import plot_style
    from .report import font_setup

    run = Path(run)
    cfg = json.loads((run / "config.resolved.json").read_text())
    token = plot_style.THEMES[style]
    out = run / "figures"
    out.mkdir(exist_ok=True)
    names = []
    with plt.rc_context(plot_style.rc(token, *font_setup())):
        for i, fit in enumerate(result["experiments"]):
            frame = pd.DataFrame(fit["observations_M"])
            frame["prediction"] = fit.get("predicted", np.nan)
            fig, ax = plt.subplots(figsize=(5.4, 3.7), layout="constrained")
            for j, (level, group) in enumerate(frame.groupby("antagonist")):
                color = plot_style.color(token, j)
                ax.scatter(group.agonist, group.response, s=12, color=color, alpha=.65, label=f"{level:g} M")
                curve = group.drop_duplicates("agonist").sort_values("agonist")
                if fit["status"] == "reported":
                    ax.plot(curve.agonist, curve.prediction, color=color)
            pos = frame.agonist[frame.agonist > 0]
            if len(pos):
                if (frame.agonist == 0).any():
                    ax.set_xscale("symlog", linthresh=pos.min())
                else:
                    ax.set_xscale("log")
            ax.set(xlabel="Agonist (M)", ylabel=cfg["design"]["response_unit"],
                   title=f"{fit['experiment']} — {fit['status']}")
            ax.legend(title="Antagonist", fontsize=7)
            name = f"schild_{i+1}"
            plot_style.save(fig, out / name, token, 300)
            names.append(name)
    return names
