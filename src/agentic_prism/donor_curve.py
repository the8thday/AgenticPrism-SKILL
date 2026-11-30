"""Paired donor concentration-response designs and directly observed contrasts."""

import re

import numpy as np
import pandas as pd
from scipy.stats import t

from .dose_schema import DOSE_UNITS

KIND = "donor_curve"
DESIGN = {
    "reference",
    "candidate",
    "endpoint",
    "timepoint",
    "concentration_scale",
    "concentration_unit",
    "response_type",
    "response_unit",
    "direction",
    "independent_unit",
    "independence_rationale",
    "pairing_rationale",
    "model_rationale",
}
IDENTIFIERS = ["donor_id", "day", "plate_id", "well_id", "drug"]
DOSE_CELL = ["donor_id", "arm", "concentration"]


def _text(value):
    return isinstance(value, str) and bool(value) and value.strip() == value


def resolve_config(raw):
    required = {"analysis_type", "input", "source", "design"}
    optional = {"schema_version", "report", "contrast_dose"}
    if (
        not isinstance(raw, dict)
        or required - raw.keys()
        or raw.keys() - required - optional
    ):
        raise ValueError(
            "Declare input, source and design using the donor_curve contract"
        )
    version = raw.get("schema_version", 1)
    if type(version) is not int or version != 1 or raw["analysis_type"] != KIND:
        raise ValueError("Expected schema 1 and analysis_type=donor_curve")
    if not _text(raw["input"]) or not _text(raw["source"]):
        raise ValueError("Provide the input file and its source")
    design = raw["design"]
    if (
        not isinstance(design, dict)
        or set(design) != DESIGN
        or not all(map(_text, design.values()))
    ):
        raise ValueError(
            f"Declare all donor design fields as nonempty strings: {sorted(DESIGN)}"
        )
    if design["candidate"] == design["reference"]:
        raise ValueError("Candidate and reference must be distinct drug labels")
    if design["concentration_scale"] != "linear" or design[
        "concentration_unit"
    ] not in DOSE_UNITS.keys() - {"source_unit"}:
        raise ValueError(
            "Declare linear concentrations in one supported molar or mass/volume unit"
        )
    if (
        design["direction"] not in {"increasing", "decreasing"}
        or design["response_type"] != "continuous"
    ):
        raise ValueError(
            "Declare a continuous response and an increasing or decreasing direction"
        )
    if design["independent_unit"] != "donor":
        raise ValueError("The independent biological unit must be the donor")
    if "contrast_dose" in raw:
        dose = raw["contrast_dose"]
        if type(dose) not in (int, float) or not np.isfinite(dose) or dose < 0:
            raise ValueError(
                "If requested, contrast_dose must be a finite nonnegative concentration"
            )
    report = raw.get("report", {"plot_style": "prism_like"})
    if (
        not isinstance(report, dict)
        or set(report) != {"plot_style"}
        or report["plot_style"] not in ("standard", "prism_like")
    ):
        raise ValueError("Specify plot_style=standard or prism_like")
    return dict(raw, schema_version=1, report=report)


def _well_key(label):
    # A01 and a1 refer to the same physical well on a conventional lettered plate.
    match = re.fullmatch(r"([a-zA-Z]+)0*([1-9][0-9]*)", label)
    return (match[1].upper(), match[2]) if match else label


def load_data(path, cfg):
    data = pd.read_csv(path, dtype=str, keep_default_na=False)
    required = set(IDENTIFIERS) | {"concentration", "response"}
    declared = {"concentration_unit", "response_unit", "timepoint", "endpoint"}
    if data.empty or required - set(data) or set(data) - required - declared:
        raise ValueError(
            f"Expected donor-curve columns {sorted(required)} and optional {sorted(declared)}"
        )
    design = cfg["design"]
    for key in declared.intersection(data):
        if not data[key].eq(design[key]).all():
            raise ValueError(f"Mixed or undeclared {key} in input rows")
    for key in IDENTIFIERS:
        if not data[key].map(_text).all():
            raise ValueError(f"Every {key} must be nonempty and unpadded")
    physical = data[["day", "plate_id"]].assign(well=data.well_id.map(_well_key))
    if physical.duplicated().any():
        raise ValueError("Duplicate physical well within the same day and plate")
    roles = {design["reference"]: "reference", design["candidate"]: "candidate"}
    if not data.drug.isin(roles).all():
        raise ValueError(
            "Observed drug differs from the declared candidate and reference"
        )
    data["arm"] = data.drug.map(roles)
    for field in ("concentration", "response"):
        data[field] = pd.to_numeric(data[field], errors="raise").astype(float)
        if not np.isfinite(data[field]).all():
            raise ValueError(f"Non-finite {field}")
    if (data.concentration < 0).any():
        raise ValueError("Negative concentration on a linear scale")
    return data


def _withheld(reasons):
    return {
        "status": "withheld",
        "estimate": None,
        "ci95": None,
        "reasons": list(reasons),
    }


def _paired_blocks(frame):
    reasons = []
    for donor, group in frame.groupby("donor_id", sort=True):
        if group.arm.nunique() != 2:
            reasons.append(f"{donor}: missing candidate or reference")
        if len(group[["day", "plate_id"]].drop_duplicates()) != 1:
            reasons.append(
                f"{donor}: candidate and reference require one shared day/plate block"
            )
    return reasons


def _curve_design_reasons(data, cells):
    reasons = _paired_blocks(data)
    if data.donor_id.nunique() < 4:
        reasons.append("Joint curves require at least four independent paired donors")
    if cells.n_wells.nunique() != 1:
        reasons.append(
            "Unequal technical-well counts per cell under the equal-variance cell-mean model"
        )
    for donor, donor_cells in cells.groupby("donor_id", sort=True):
        levels = {}
        for arm, arm_cells in donor_cells.groupby("arm", sort=True):
            doses = set(arm_cells.concentration)
            levels[arm] = doses
            if len(doses) < 5 or sum(dose > 0 for dose in doses) < 4:
                reasons.append(
                    f"{donor}/{arm}: require five distinct doses including four positive levels"
                )
        if len(levels) == 2 and levels["candidate"] != levels["reference"]:
            reasons.append(f"{donor}: dose grids do not match between arms")
    return reasons


def observed_dose_difference(cells, dose):
    """Direct paired comparison on measured cell means, one difference per donor."""
    all_donors = sorted(cells.donor_id.unique())
    target = cells.loc[cells.concentration.eq(dose), DOSE_CELL + ["response"]]
    pairs = target.pivot(index="donor_id", columns="arm", values="response").reindex(
        index=all_donors, columns=["reference", "candidate"]
    )
    observed, missing = [], []
    for donor, pair in pairs.iterrows():
        if pair.isna().any():
            missing.append(str(donor))
            continue
        observed.append(
            {
                "donor_id": donor,
                "reference_mean": float(pair.reference),
                "candidate_mean": float(pair.candidate),
                "difference": float(pair.candidate - pair.reference),
            }
        )
    summary = {
        "concentration": dose,
        "n_donors": len(all_donors),
        "n_paired": len(observed),
        "by_donor": observed,
        "missing_donors": missing,
        "method": "Equal-donor arithmetic mean of paired candidate minus reference cell means; two-sided 95% t interval",
    }
    differences = np.array([pair["difference"] for pair in observed])
    summary["counts"] = {
        "candidate_higher": int(sum(differences > 0)),
        "candidate_lower": int(sum(differences < 0)),
        "equal_measured_means": int(sum(differences == 0)),
    }
    if missing:
        return dict(
            _withheld(["Both arms must measure the specified dose for every donor"]),
            **summary,
        )
    if len(differences) < 2:
        return dict(
            _withheld(["At least two complete independent donors required"]), **summary
        )
    se = differences.std(ddof=1) / np.sqrt(len(differences))
    if not np.isfinite(se) or se == 0:
        return dict(
            _withheld(
                [
                    "Between-donor sample variance of paired differences is zero or non-finite"
                ]
            ),
            **summary,
        )
    mean = float(differences.mean())
    margin = float(t.ppf(0.975, len(differences) - 1) * se)
    return dict(
        status="reported",
        estimate=mean,
        ci95=[mean - margin, mean + margin],
        reasons=[],
        df=len(differences) - 1,
        **summary,
    )


def _target_result(data, cells, dose):
    if dose is None:
        return {
            "status": "not_requested",
            "estimate": None,
            "ci95": None,
            "reasons": [],
        }
    # Check day/plate pairing at this dose independently of overall curve coverage.
    measured = data.loc[data.concentration.eq(dose)]
    layout_reasons = [
        f"{donor}: requested dose spans more than one day/plate block"
        for donor, rows in measured.groupby("donor_id", sort=True)
        if len(rows[["day", "plate_id"]].drop_duplicates()) > 1
    ]
    if layout_reasons:
        return dict(_withheld(layout_reasons), concentration=dose)
    return observed_dose_difference(cells, dose)


def _donor_variability(fit):
    labels = {
        "sd_log_ec50": ("ec50_ratio", "natural-log fold shift"),
        "sd_emax": ("emax_difference", "response units"),
    }
    result = {}
    for key, (endpoint, unit) in labels.items():
        parent = fit["endpoints"][endpoint]
        value = fit["parameters"].get(key)
        if parent["status"] == "reported" and value is not None:
            result[key] = dict(
                status="descriptive", estimate=value, unit=unit, reasons=[]
            )
        else:
            result[key] = dict(
                status="withheld", estimate=None, unit=unit, reasons=parent["reasons"]
            )
    return result


def compute(data, cfg):
    from .donor_curve_fit import fit_donor_curves

    design = cfg["design"]
    cells = data.groupby(DOSE_CELL, as_index=False, sort=True).agg(
        response=("response", "mean"), n_wells=("response", "size")
    )
    if not np.isfinite(cells.response).all():
        raise ValueError("Technical-well averaging produced a non-finite cell mean")
    observed = _target_result(data, cells, cfg.get("contrast_dose"))
    reasons = _curve_design_reasons(data, cells)
    if reasons:
        endpoints = {
            key: _withheld(reasons) for key in ("ec50_ratio", "emax_difference")
        }
        fit = dict(
            endpoints=endpoints,
            donors=[],
            parameters={},
            predictions=[],
            diagnostics={"reasons": reasons},
        )
    else:
        fit = fit_donor_curves(
            cells[DOSE_CELL + ["response"]], design["direction"], display_grid=True
        )
    primary = dict(fit["endpoints"], donor_variability=_donor_variability(fit))
    # Keep donor rows accessible in saved results without flooding the primary facts.
    differences = observed.pop("by_donor", [])
    primary["observed_dose_difference"] = observed
    failing = []
    for key in ("ec50_ratio", "emax_difference", "observed_dose_difference"):
        endpoint = primary[key]
        if endpoint["status"] == "withheld":
            failing.extend(
                f"{key} withheld: {reason}" for reason in endpoint["reasons"]
            )
    counts = {
        "donors": int(data.donor_id.nunique()),
        "wells": len(data),
        "cell_means": len(cells),
        "day_plate_blocks": len(data[["day", "plate_id"]].drop_duplicates()),
        "min_wells_per_cell": int(cells.n_wells.min()),
        "max_wells_per_cell": int(cells.n_wells.max()),
    }
    shared = data.groupby(["day", "plate_id"]).donor_id.nunique().gt(1)
    counts["blocks_shared_by_donors"] = int(shared.sum())
    notes = [
        f"Independent unit: {counts['donors']} paired-design donor IDs declared; "
        f"{counts['wells']} observed wells. Each donor/arm/concentration cell receives equal curve-fitting weight.",
        "Relative EC50 is the halfway concentration between the baseline and that drug's high-dose plateau. "
        "The ratio is candidate/reference. A ratio below one denotes a lower candidate midpoint.",
        f"Emax difference is candidate minus reference in {design['response_unit']} at high concentration. "
        "For a decreasing curve Emax denotes its lower, high-dose response plateau.",
        "Each donor shares a log-EC50 shift and a high-dose-response shift across both drugs. "
        "The model assumes a common drug contrast and cannot estimate heterogeneity of donor-specific drug advantages.",
        "Model intervals are approximate pointwise 95% intervals. Donor SDs are descriptive maximum-likelihood estimates.",
    ]
    if cfg.get("contrast_dose") is not None:
        notes.append(
            "The specified-dose contrast uses observed paired cell means. Sign counts describe measured donor "
            "differences in this experiment. They do not estimate clinical responder rates."
        )
    if shared.any():
        notes.append(
            f"{int(shared.sum())} day/plate block(s) contained multiple donors. Inference assumes independent "
            "donor differences conditional on the recorded plates and negligible unmodeled plate effects. "
            f"Pairing rationale: {design['pairing_rationale']}"
        )
    return {
        "analysis_type": KIND,
        "endpoint": design["endpoint"],
        "timepoint": design["timepoint"],
        "direction": design["direction"],
        "concentration_unit": design["concentration_unit"],
        "response_unit": design["response_unit"],
        "candidate": design["candidate"],
        "reference": design["reference"],
        "primary": primary,
        "counts": counts,
        "observations": data.to_dict("records"),
        "cell_means": cells.to_dict("records"),
        "predictions": fit["predictions"],
        "curve_grid": fit.get("curve_grid", []),
        "donors": fit["donors"],
        "parameters_audit": fit["parameters"],
        "diagnostics": fit["diagnostics"],
        "observed_donor_differences": differences,
        "must_mention": notes + failing,
        "failing_items": failing,
        "limitations": [
            "Single timepoint and continuous endpoint. The likelihood assumes independent Gaussian errors "
            "with a common variance for technical-cell means, a shared baseline and a common Hill slope.",
            "The two donor effects are independent Gaussian shifts. Observed-dose intervals assume "
            "independent donors and approximately normal paired differences. No multiplicity adjustment.",
            "Donor predictions and raw parameter values are audit details when the corresponding endpoint is withheld.",
            f"Independence rationale: {design['independence_rationale']}",
            f"Pairing rationale: {design['pairing_rationale']}",
            f"Model rationale: {design['model_rationale']}",
        ],
    }
