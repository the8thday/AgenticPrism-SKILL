"""Opt-in nonlinear tumor and right-censored survival routes in the existing Skills."""

import json
from pathlib import Path

import numpy as np
from . import survival_depth, time_to_event, tumor_growth, tumor_nonlinear
from .survival import kaplan_meier

SURV = "survival_model"
TUMOR = "tumor_growth_model"


def _text(v):
    return isinstance(v, str) and bool(v.strip())


def _number(v):
    return type(v) in (float, int) and np.isfinite(v)


def resolve_config(raw):
    kind = raw["analysis_type"]
    if kind not in (SURV, TUMOR):
        raise ValueError("Unsupported in-vivo extension")
    base = time_to_event if kind == SURV else tumor_growth
    section = "comparison" if kind == SURV else "analysis"
    if not _text(raw.get("source")) or not isinstance(raw.get("model"), dict):
        raise ValueError("Declare source and model")
    old = {k: v for k, v in raw.items() if k != "model"}
    old["analysis_type"] = base.DEFAULTS["analysis_type"]
    m = dict(raw["model"])
    c = base.resolve_config(old)
    a = c[section]
    if len(a["arms"]) != 2 or a["control_arm"] != a["arms"][0]:
        raise ValueError("Declare exactly two ordered arms: control and test")
    if a["confidence_level"] != 0.95:
        raise ValueError("Current extension requires 95% intervals")
    keys = {"method", "rationale"}
    method = m.get("method")
    if not _text(m.get("rationale")):
        raise ValueError("Declare the model choice before fitting")
    if kind == SURV:
        supplied = raw.get(section, {})
        if set(supplied) - {"arms", "control_arm", "covariates", "confidence_level"}:
            raise ValueError(
                "This opt-in route supports arm comparison, covariates and a 95% interval"
            )
        if method not in ("rmst", "weibull", "lognormal", "stratified_cox"):
            raise ValueError("Unknown survival model")
        if set(a["covariates"]) & {"exclude", "exclusion_reason", "intercept", "scale"}:
            raise ValueError("Reserved covariate name")
        if method == "rmst":
            keys.add("horizon")
            if not _number(m.get("horizon")) or m["horizon"] <= 0 or a["covariates"]:
                raise ValueError(
                    "Declare a positive RMST horizon and no regression covariates"
                )
        if method == "stratified_cox":
            keys.add("stratum")
            if not _text(m.get("stratum")) or m["stratum"] in {
                "arm",
                "time",
                "event",
                "subject_id",
                "exclude",
                "exclusion_reason",
                *a["covariates"],
            }:
                raise ValueError("Declare a distinct stratum column")
        # Only retain effective options so saved configs replay with the same contract.
        c[section] = {
            k: a[k] for k in ("arms", "control_arm", "covariates", "confidence_level")
        }
    else:
        if method not in ("gompertz", "exponential_linear") or a["log_offset"] != 0:
            raise ValueError(
                "Declare Gompertz or exponential-linear with positive volume and log_offset=0"
            )
        if not all(_number(a[k]) for k in ("analysis_day", "baseline_day")):
            raise ValueError("Declare finite target and baseline days")
    if set(m) != keys:
        raise ValueError("Unsupported model fields")
    return dict(c, analysis_type=kind, model=m)


def load_data(path, cfg):
    if cfg["analysis_type"] == TUMOR:
        d = tumor_growth.load_data(path, cfg)
        extra = set(d) - {
            "animal_id",
            "arm",
            "day",
            "volume",
            "exclude",
            "exclusion_reason",
        }
    else:
        d = time_to_event.load_data(path, cfg)
        stratum = cfg["model"].get("stratum")
        allowed = {
            "subject_id",
            "arm",
            "time",
            "event",
            "exclude",
            "exclusion_reason",
            *cfg["comparison"]["covariates"],
        }
        if stratum is not None:
            if stratum not in d or d[stratum].str.strip().eq("").any():
                raise ValueError("Provide the declared stratum on every row")
            allowed.add(stratum)
        extra = set(d) - allowed
    if extra:
        raise ValueError(f"Undeclared data columns: {sorted(extra)}")
    return d


def compute(data, cfg):
    m = cfg["model"]
    method = m["method"]
    kind = cfg["analysis_type"]
    used = data.loc[~data.exclude]
    if kind == TUMOR:
        a = cfg["analysis"]
        fit = tumor_nonlinear.fit_growth(
            used, method, a["arms"], a["baseline_day"], a["analysis_day"]
        )
        observations = used[["animal_id", "arm", "day", "volume"]].to_dict("records")
        display = {"observations": observations}
        notes = [
            "Independent animals; random baseline on log volume, independent Gaussian residuals. "
            "The target is the test/control ratio of typical-animal median volumes on the declared day.",
            f"Removal and informative dropout: {cfg['study']['removal_rule']}. {cfg['study']['dropout_rationale']}",
            "Estimates are conditional on the growth law and the MAR assumption. Avoid extrapolating after removal.",
        ]
    else:
        a = cfg["comparison"]
        fit = survival_depth.fit_survival(
            used, method, a["arms"], a["covariates"], m.get("horizon"), m.get("stratum")
        )
        display = {"descriptive_KM": {}}
        for arm, part in used.groupby("arm"):
            km = kaplan_meier(part.time, part.event)
            display["descriptive_KM"][arm] = {
                "time": km["time"].tolist(),
                "survival": km["surv"].tolist(),
                **{
                    key: [float(v) if np.isfinite(v) else None for v in km[key]]
                    for key in ("lower", "upper")
                },
            }
        limits = {
            "rmst": "Difference in restricted mean event-free time and ratio at the prespecified horizon. Greenwood intervals assume independent censoring.",
            "weibull": "Weibull AFT time ratios share a common shape; the covariate effect multiplies event time.",
            "lognormal": "Lognormal AFT time ratios share a common scale; the covariate effect multiplies event time.",
            "stratified_cox": "Common within-stratum hazard ratios require proportional hazards within strata; "
            "the stratifying factor has no fitted hazard ratio. Stratification does not correct clustering.",
        }
        notes = [
            limits[method],
            f"Independent subjects and censoring assumptions: {cfg['study']['censoring_rationale']}",
        ]
    from .evidence_invivo_0161 import EVIDENCE

    e = EVIDENCE[method]
    return {
        "analysis_type": kind,
        "primary": fit,
        "model": method,
        "display": display,
        "validation_evidence": e,
        "must_mention": [*notes, *fit["diagnostics"], *e["notes"]],
        "failing_items": fit["diagnostics"],
        "limitations": [
            m["rationale"],
            "The registered calibration applies only to its stated simulation design.",
        ],
        "exclusions": {"n_excluded": int(data.exclude.sum()), "n_included": len(used)},
    }


def render(run, result, style):
    import matplotlib.pyplot as plt
    import pandas as pd
    from . import plot_style
    from .report import font_setup

    run = Path(run)
    out = run / "figures"
    out.mkdir(exist_ok=True)
    cfg = json.loads((run / "config.resolved.json").read_text())
    fig_name = (
        "survival_observed" if result["analysis_type"] == SURV else "tumor_trajectories"
    )
    token = plot_style.THEMES[style]
    with plt.rc_context(plot_style.rc(token, *font_setup())):
        fig, ax = plt.subplots(figsize=(5.4, 3.7), layout="constrained")
        if result["analysis_type"] == SURV:
            for j, (arm, curve) in enumerate(
                result["display"]["descriptive_KM"].items()
            ):
                ax.step(
                    [0, *curve["time"]],
                    [1, *curve["survival"]],
                    where="post",
                    label=arm,
                    color=plot_style.color(token, j),
                )
                if cfg["report"]["show_confidence_bands"]:
                    ax.fill_between(
                        [0, *curve["time"]],
                        np.array([1, *curve["lower"]], float),
                        np.array([1, *curve["upper"]], float),
                        step="post",
                        alpha=0.12,
                        color=plot_style.color(token, j),
                    )
            if cfg["model"]["method"] == "rmst":
                ax.axvline(
                    cfg["model"]["horizon"], color="grey", ls="--", label="RMST horizon"
                )
            ax.set(
                xlabel=cfg["study"]["time_unit"],
                ylabel="Event-free probability",
                title="Observed Kaplan–Meier curves",
                ylim=(-0.02, 1.02),
            )
        else:
            frame = pd.DataFrame(result["display"]["observations"])
            for j, (arm, rows) in enumerate(frame.groupby("arm")):
                color = plot_style.color(token, j)
                for i, (_, animal) in enumerate(rows.groupby("animal_id")):
                    animal = animal.sort_values("day")
                    ax.plot(
                        animal.day,
                        animal.volume,
                        ".-",
                        lw=0.6,
                        alpha=0.35,
                        color=color,
                        label=arm if i == 0 else None,
                    )
                fit = result["primary"]["by_arm"][arm]
                if fit["status"] == "reported":
                    ax.plot(
                        fit["curve"]["days"],
                        fit["curve"]["median_volume"],
                        lw=2,
                        color=color,
                    )
            ax.set(
                xlabel=cfg["study"]["time_unit"],
                ylabel=cfg["study"]["volume_unit"],
                title=result["model"].replace("_", " ").capitalize() + " growth",
            )
            primary = result["primary"]
            ratio = primary["estimates"].get("median_volume_ratio")
            if ratio is not None:
                lo, hi = ratio["ci95"]
                caption = (
                    f"Median test/control at {primary['target_day']:g} {cfg['study']['time_unit']}: "
                    f"{ratio['value']:.3g} (95% CI {lo:.3g}–{hi:.3g})"
                )
            else:
                caption = "Target-day volume ratio withheld; see diagnostics."
            fig.supxlabel(caption, fontsize=8)
        ax.legend(fontsize=8)
        plot_style.save(fig, out / fig_name, token, 300)
    return [fig_name]
