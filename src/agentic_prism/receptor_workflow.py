"""Contracts and saved-result presentation for receptor pharmacology."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from . import competition_association, operational
from .enzyme_kinetics import MOLAR

CURVE = "operational_agonism"
BIAS = "operational_bias"
MM = "competition_association"
KINETIC_FIELDS = {
    "tracer_kon_M_min",
    "tracer_koff_per_min",
    "tracer_concentration_M",
    "tracer_source",
    "simultaneous_addition_rationale",
    "constant_free_ligands_rationale",
}
BIAS_FIELDS = {"pathways", "ligands", "systems", "pairing_rationale"}
COMMON = {"analysis_type", "input", "source", "design", "model"}
DESIGN = {
    "endpoint",
    "response_unit",
    "concentration_unit",
    "independent_unit",
    "independence_rationale",
}


def _text(value):
    return isinstance(value, str) and bool(value.strip())


def _finite(value):
    return type(value) in (int, float) and np.isfinite(value)


def resolve_config(raw):
    kind = raw["analysis_type"]
    if (
        kind not in (BIAS, MM, CURVE)
        or raw.get("schema_version", 1) != 1
        or COMMON - raw.keys()
        or raw.keys() - COMMON - {"report", "schema_version"}
    ):
        raise ValueError("Unsupported receptor pharmacology configuration")
    d, m = raw["design"], raw["model"]
    if not isinstance(d, dict) or set(d) != DESIGN or not all(map(_text, d.values())):
        raise ValueError("Declare endpoint, units and independence in design")
    if (
        not all(_text(raw[k]) for k in ("source", "input"))
        or d["concentration_unit"] not in MOLAR
    ):
        raise ValueError("Provide input, source and linear molar units")
    if d["independent_unit"] != "independent_endpoint_per_row":
        raise ValueError(
            "Repeated reads of the same unit require a correlated-error model"
        )
    if (
        not isinstance(m, dict)
        or set(m)
        != {
            BIAS: BIAS_FIELDS,
            MM: KINETIC_FIELDS,
            CURVE: {"system", "ligand", "pathway"},
        }[kind]
    ):
        raise ValueError("Declare all model fields from the specialist contract")
    if kind == BIAS:
        for key in ("pathways", "ligands"):
            seq = m[key]
            if (
                not isinstance(seq, list)
                or len(seq) != 2
                or not all(map(_text, seq))
                or seq[0] == seq[1]
            ):
                raise ValueError(f"Declare two distinct ordered {key}")
        if (
            not _text(m["pairing_rationale"])
            or not isinstance(m["systems"], dict)
            or set(m["systems"]) != set(m["pathways"])
        ):
            raise ValueError("Declare experiment pairing and a system for each pathway")
    if kind == CURVE and not all(_text(m[k]) for k in ("ligand", "pathway")):
        raise ValueError("Declare ligand and functional pathway")
    if kind in (CURVE, BIAS):
        systems = [m["system"]] if kind == CURVE else m["systems"].values()
        for system in systems:
            if (
                not isinstance(system, dict)
                or set(system) != {"basal", "maximum", "slope", "source"}
                or not _text(system["source"])
                or not all(_finite(system[k]) for k in ("basal", "maximum", "slope"))
                or system["maximum"] <= system["basal"]
                or system["slope"] <= 0
            ):
                raise ValueError(
                    "Each pathway needs sourced basal, higher system maximum and positive slope"
                )
    elif not all(
        _finite(m[k]) and m[k] > 0
        for k in ("tracer_kon_M_min", "tracer_koff_per_min", "tracer_concentration_M")
    ) or not all(
        _text(m[k]) for k in KINETIC_FIELDS if k.endswith(("source", "rationale"))
    ):
        raise ValueError(
            "Supply positive same-condition tracer kinetics, concentration and design sources"
        )
    report = raw.get("report", {"plot_style": "prism_like"})
    if (
        not isinstance(report, dict)
        or set(report) != {"plot_style"}
        or report["plot_style"] not in ("prism_like", "standard")
    ):
        raise ValueError("Unsupported report configuration")
    return dict(raw, schema_version=1, report=report)


def load_data(path, cfg):
    bias = cfg["analysis_type"] == BIAS
    ids = ["experiment", "unit_id", *(["pathway", "ligand"] if bias else [])]
    nums = (
        ["dose", "response"]
        if cfg["analysis_type"] != MM
        else ["competitor", "time_min", "response"]
    )
    d = pd.read_csv(path, dtype=str, keep_default_na=False)
    if d.empty or set(d) != set(ids + nums):
        raise ValueError("Empty data or unexpected columns")
    if any(
        d[k].str.strip().eq("").any() or not d[k].eq(d[k].str.strip()).all()
        for k in ids
    ):
        raise ValueError("IDs must be nonempty and unpadded")
    if d.duplicated(["experiment", "unit_id"]).any():
        raise ValueError("Repeated experimental unit ID")
    if bias and (
        set(d.pathway) - set(cfg["model"]["pathways"])
        or set(d.ligand) - set(cfg["model"]["ligands"])
    ):
        raise ValueError("Undeclared ligand or pathway")
    for key in nums:
        d[key] = pd.to_numeric(d[key], errors="raise").astype(float)
        if not np.isfinite(d[key]).all() or (key != "response" and (d[key] < 0).any()):
            raise ValueError(f"Invalid {key}")
    key = nums[0]
    d[key + "_M"] = d.pop(key) * MOLAR[cfg["design"]["concentration_unit"]]
    return d


def compute(data, cfg):
    m = cfg["model"]
    kind = cfg["analysis_type"]
    if kind == CURVE:
        primary, curves, failing = {}, [], []
        for experiment, part in data.groupby("experiment", sort=False):
            fit = operational.fit_curve(part, m["system"])
            primary[experiment] = {
                k: fit[k] for k in ("status", "estimates", "diagnostics")
            }
            observations = part.assign(ligand=m["ligand"]).to_dict("records")
            curves.append(
                dict(
                    fit,
                    experiment=experiment,
                    pathway=m["pathway"],
                    observations=observations,
                )
            )
            failing.extend(f"{experiment}: {s}" for s in fit["diagnostics"])
        notes = [
            "Single ligand and pathway. Tau, KA in M and log10(tau/KA) are conditional on sourced "
            "system constants; intervals apply within experiment. No pathway-bias contrast."
        ]
    elif kind == BIAS:
        fit = operational.analyze_bias(data, m["pathways"], m["ligands"], m["systems"])
        primary = {k: v for k, v in fit.items() if k != "fits"}
        curves = fit["fits"]
        notes = [
            f"Within each pathway subtract {m['ligands'][0]} from {m['ligands'][1]}, then subtract "
            f"{m['pathways'][1]} from {m['pathways'][0]}. Interval uses paired biological experiments.",
            "Operational tau and KA depend on the declared system maximum, basal response and transducer slope. "
            "Functional bias is assay-dependent.",
        ]
        failing = fit["diagnostics"]
    else:
        primary, curves, failing = {}, [], []
        for experiment, part in data.groupby("experiment", sort=False):
            fit = competition_association.fit_experiment(
                part,
                m["tracer_kon_M_min"],
                m["tracer_koff_per_min"],
                m["tracer_concentration_M"],
            )
            primary[experiment] = {
                k: fit[k] for k in ("status", "estimates", "diagnostics")
            }
            curves.append(
                dict(fit, experiment=experiment, observations=part.to_dict("records"))
            )
            failing.extend(f"{experiment}: {s}" for s in fit["diagnostics"])
        notes = [
            "Competitor kon (M^-1 min^-1), koff (min^-1) and their ratio KD (M) are conditional on "
            "declared tracer kinetics, constant free concentrations and simultaneous addition.",
            "Approximate 95% log-scale intervals use independent endpoint errors within each experiment.",
        ]
    from .evidence_receptor_0160 import EVIDENCE

    if kind == CURVE:
        from .evidence_invivo_0161 import EVIDENCE as curve_evidence

        evidence = curve_evidence[kind]
    else:
        evidence = EVIDENCE[kind]
    return {
        "analysis_type": kind,
        "primary": primary,
        "curves": curves,
        "must_mention": notes + failing + evidence["notes"],
        "failing_items": failing,
        "limitations": [
            "Equal-weight least squares; diagnostic withholding applies.",
            "No automatic model selection or inference of assay units.",
        ],
        "validation_evidence": evidence,
    }


def render(run, result, style):
    import matplotlib.pyplot as plt
    from . import plot_style
    from .report import font_setup

    run = Path(run)
    cfg = json.loads((run / "config.resolved.json").read_text())
    bias = result["analysis_type"] != MM
    x = "dose_M" if bias else "time_min"
    color_key = "ligand" if bias else "competitor_M"
    groups = {}
    for curve in result["curves"]:
        key = (curve["experiment"], curve.get("pathway", ""))
        rows = pd.DataFrame(curve["observations"])
        if rows.empty:
            continue
        rows["fitted"] = (
            curve.get("predicted", np.nan) if curve["status"] == "reported" else np.nan
        )
        groups.setdefault(key, []).append(rows)
    out = run / "figures"
    out.mkdir(exist_ok=True)
    token = plot_style.THEMES[style]
    names = []
    with plt.rc_context(plot_style.rc(token, *font_setup())):
        for idx, (key, pieces) in enumerate(groups.items(), 1):
            frame = pd.concat(pieces)
            fig, ax = plt.subplots(figsize=(5, 3.5), layout="constrained")
            for j, (label, g) in enumerate(frame.groupby(color_key)):
                color = plot_style.color(token, j)
                ax.scatter(
                    g[x], g.response, color=color, s=12, alpha=0.65, label=str(label)
                )
                g = g.drop_duplicates(x).sort_values(x)
                ax.plot(g[x], g.fitted, color=color)
            if bias and (frame[x] > 0).any():
                ax.set_xscale("symlog", linthresh=frame.loc[frame[x] > 0, x].min())
            ax.set(
                xlabel="Agonist (M)" if bias else "Time (min)",
                ylabel=cfg["design"]["response_unit"],
                title=" ".join(key).strip(),
            )
            ax.legend(title="Ligand" if bias else "Competitor (M)", fontsize=7)
            name = f"receptor_{idx}"
            plot_style.save(fig, out / name, token, 300)
            names.append(name)
    return names
