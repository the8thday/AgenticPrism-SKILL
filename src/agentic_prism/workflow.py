"""Analysis artifacts are independent of render artifacts and Agent prose."""
from datetime import datetime, timezone
from pathlib import Path
import csv
import hashlib
import importlib.metadata
import json
import platform
import re
import stat
import shutil
import numpy as np
import pandas as pd
from . import __version__
from .schema import resolve_config, load_data
from .fit import fit_curve, response, summarize, sensitivity


def dump(path, obj):
    Path(path).write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def implementation_hash():
    root = Path(__file__).parent
    return {p.name: sha(p) for p in sorted(root.glob("*.py"))}


def analyze(config_path, output, render=True):
    try:
        requested = json.loads(Path(config_path).read_text())
    except (OSError, ValueError):
        requested = None
    from .extension_workflow import TYPES, analyze_extension
    if isinstance(requested, dict) and requested.get("analysis_type") in TYPES:
        return analyze_extension(config_path, output, render)
    if isinstance(requested, dict) and (requested.get("analysis_type") == "cell_binding" or
            (requested.get("analysis_type", "equilibrium_binding") == "equilibrium_binding" and
             requested.get("model") in ("one_site_depletion", "solution_equilibrium_titration", "competition_exact"))):
        from .affinity_workflow import analyze_affinity
        return analyze_affinity(config_path, output, render)
    if isinstance(requested, dict) and requested.get("analysis_type") in ("stability", "potency_assay", "comparability", "specification"):
        from .cmc_workflow import analyze_cmc
        return analyze_cmc(config_path, output, render)
    if isinstance(requested, dict) and requested.get("analysis_type") == "variance_components":
        from .precision_workflow import analyze_precision
        return analyze_precision(config_path, output, render)
    if isinstance(requested, dict) and requested.get("analysis_type") == "ada_cut_point":
        from .ada_workflow import analyze_ada
        return analyze_ada(config_path, output, render)
    if isinstance(requested, dict) and requested.get("analysis_type") == "method_validation":
        from .method_validation_workflow import analyze_method_validation
        return analyze_method_validation(config_path, output, render)
    if isinstance(requested, dict) and requested.get("analysis_type") in ("ada_sensitivity", "ada_drug_tolerance"):
        from .ada_performance import analyze_ada_performance
        return analyze_ada_performance(config_path, output, render)
    if isinstance(requested, dict) and requested.get("analysis_type") == "binding_kinetics":
        from .kinetics_workflow import analyze_kinetics
        return analyze_kinetics(config_path, output, render)
    if isinstance(requested, dict) and requested.get("analysis_type") == "dose_response_4pl":
        from .dose_workflow import analyze_dose
        return analyze_dose(config_path, output, render)
    if isinstance(requested, dict) and requested.get("analysis_type") in ("elisa_quantification", "group_comparison", "multi_group_comparison", "nonparametric", "mmrm", "repeated_measures", "time_to_event", "tumor_growth"):
        from .simple_workflow import analyze_simple
        return analyze_simple(config_path, output, render)
    config_path, out = Path(config_path).resolve(), Path(output).resolve()
    if out.exists():
        raise FileExistsError(f"Output already exists; choose a new run directory: {out}")
    out.mkdir(parents=True)
    try:
        raw = json.loads(config_path.read_text())
        cfg = resolve_config(raw)
        inp = Path(cfg["input"])
        if not inp.is_absolute():
            inp = config_path.parent / inp
        inp = inp.resolve()
        d = load_data(inp, cfg)
        shutil.copyfile(inp, out / "input.csv")
        cfg["input"] = "input.csv"
        dump(out / "config.resolved.json", cfg)
        d.to_csv(out / "normalized_data.csv", index=False)
        log = {"concentration_conversion": "Original concentration and unit retained; internal M.",
               "excluded_observations": d.loc[d.exclude, ["observation_id", "exclusion_reason"]].to_dict("records"),
               "baseline": cfg["fit"]["baseline_mode"],
               "automatic_outlier_removal": False,
               "response_aggregation_before_fit": "none; supplied rows fit as supplied",
               "replicate_policy": cfg["replicates"], "source": cfg["source"]}
        dump(out / "preprocessing_log.json", log)
        fits, preds, residuals, sens = [], [], [], []
        for cid, g in d.groupby("curve_id", sort=False):
            ft = fit_curve(g, cfg)
            fits.append(ft)
            if not g.loc[~g.exclude].empty:
                sens.extend(sensitivity(g, cfg, ft))
            if ft["kd_M"] is None:
                continue
            positive = g.loc[g.concentration_M > 0, "concentration_M"]
            grid = np.r_[0., np.geomspace(positive.min(), positive.max(), 160)]
            for c, y in zip(grid, response(grid, ft["kd_M"], ft["amplitude"], ft["baseline"])):
                preds.append({"curve_id": cid, "concentration_M": float(c), "predicted_response": float(y)})
            pred = response(g.concentration_M.to_numpy(), ft["kd_M"], ft["amplitude"], ft["baseline"])
            for (_, row), yy in zip(g.iterrows(), pred):
                valid = row.response > 0 and yy > 0
                included = not row.exclude and not (cfg["fit"]["baseline_mode"] == "zero_control" and row.concentration_M == 0)
                residuals.append({"observation_id": row.observation_id, "curve_id": cid,
                                  "concentration_M": float(row.concentration_M), "predicted_response": float(yy),
                                  "residual_linear": float(row.response - yy),
                                  "residual_log10": float(np.log10(row.response) - np.log10(yy)) if valid else None,
                                  "used_in_objective": included})
        dump(out / "results.json", {"schema_version": 1, "fits": fits, "summaries": summarize(fits, cfg)})
        pd.DataFrame([{**f, "diagnostics": ";".join(f["diagnostics"])} for f in fits]).to_csv(out / "fit_results.csv", index=False)
        pd.DataFrame(summarize(fits, cfg)).to_csv(out / "sample_summary.csv", index=False)
        pd.DataFrame(preds, columns=["curve_id", "concentration_M", "predicted_response"]).to_csv(out / "predictions.csv", index=False)
        pd.DataFrame(residuals, columns=["observation_id", "curve_id", "concentration_M", "predicted_response", "residual_linear", "residual_log10", "used_in_objective"]).to_csv(out / "residuals.csv", index=False)
        pd.DataFrame(sens, columns=["curve_id", "scenario", "status", "kd_M", "ratio_to_primary"]).to_csv(out / "sensitivity.csv", index=False)
        dump(out / "diagnostics.json", {f["curve_id"]: {k:f[k] for k in ("status", "range_status", "identifiability", "ci_status", "diagnostics")} for f in fits})
        (out / "rerun.txt").write_text('agentic-prism analyze --config config.resolved.json --output ../rerun-new\n\nRun from this run directory in the pinned environment. Choose a fresh output directory.\n')
        from .affinity_workflow import write_facts
        write_facts(out)
        dump(out / "manifest.json", {"schema_version": 1, "package_version": __version__, "created_utc": datetime.now(timezone.utc).isoformat(),
             "input_original_path": str(inp), "input_sha256": sha(out / "input.csv"), "source": cfg["source"],
             "python": platform.python_version(), "platform": platform.platform(),
             "dependencies": {p: importlib.metadata.version(p) for p in ("numpy", "scipy", "pandas", "matplotlib")},
             "implementation_sha256": implementation_hash(), "random_seed": None,
             "randomness": "Deterministic multistart grid; no stochastic inference in production.",
             "scientific_artifacts_sha256": {p.name: sha(p) for p in sorted(out.iterdir()) if p.is_file()},
             "n_curves": len(fits), "n_reportable": sum(f["reportable"] for f in fits),
             "prism_numerical_benchmark": "not_completed"})
    except Exception as exc:
        dump(out / "failure.json", {"status": "failed", "exception": type(exc).__name__, "message": str(exc)})
        raise
    if render:
        from .report import render_report
        render_report(out)
    return out


def _scientific_files(run):
    # Inventory from the filesystem first. Only canonical names observed here can
    # be opened or returned to a downstream importer.
    scientific = {}
    def walk_error(error):
        raise error

    for parent, directories, files in run.walk(on_error=walk_error):
        for name in directories + files:
            path = parent / name
            mode = path.lstat()
            if path.is_symlink() or path.is_junction():
                raise ValueError(f"Linked run artifact: {name}")
            if stat.S_ISDIR(mode.st_mode):
                continue
            if not stat.S_ISREG(mode.st_mode) or mode.st_nlink != 1:
                raise ValueError(f"Expected a regular, unlinked run artifact: {name}")
            relative = path.relative_to(run)
            if relative.parts[0] == "figures" or relative.as_posix() in {
                "manifest.json", "render_manifest.json", "report.html"
            } or name == ".DS_Store":
                continue
            canonical = relative.as_posix()
            if "\\" in canonical:
                raise ValueError(f"Ambiguous scientific artifact name: {canonical}")
            scientific[canonical] = path
    return scientific


def _required_artifacts(kind, release, config):
    required = {"results.json", "config.resolved.json"}
    if kind not in ("sample_size", "fih_dose"):
        required.add("input.csv")
    # Most later methods shipped with facts. Six original modules gained them
    # in later releases; the first facts for longitudinal runs shipped in 0.8.1.
    first_facts = {
        "equilibrium_binding": (0, 11, 0), "binding_kinetics": (0, 12, 0),
        "group_comparison": (0, 11, 1), "multi_group_comparison": (0, 11, 1),
        "dose_response_4pl": (0, 13, 0), "elisa_quantification": (0, 13, 0),
    }
    if release >= first_facts.get(kind, (0, 8, 1)):
        required.add("interpretation_facts.json")
    table_workflows = {"dose_response_4pl", "binding_kinetics", "equilibrium_binding",
                       "cell_binding", "elisa_quantification", "group_comparison",
                       "multi_group_comparison", "nonparametric", "mmrm", "repeated_measures",
                       "tumor_growth", "time_to_event"}
    if kind in table_workflows:
        required.update({"normalized_data.csv", "preprocessing_log.json", "rerun.txt"})
    if kind in {"equilibrium_binding", "cell_binding", "binding_kinetics", "dose_response_4pl"}:
        required.add("predictions.csv")
    if kind == "equilibrium_binding" and config.get("model") == "one_site_with_baseline":
        required.update({"residuals.csv", "sample_summary.csv", "sensitivity.csv",
                         "fit_results.csv", "diagnostics.json"})
    if kind == "dose_response_4pl":
        required.update({"curve_grid.csv", "fit_results.csv", "diagnostics.json"})
        if "effect_levels" in config:
            required.update({"effect_endpoints.csv", "endpoint_summaries.csv"})
        if release >= (0, 4, 0):
            required.add("sample_summary.csv")
        if config.get("comparisons") and config.get("comparison_settings", {}).get("parallelism_method") == "equivalence":
            required.add("parallelism_equivalence.csv")
        if config.get("comparisons"):
            required.update({"comparisons.csv", "comparison_grid.csv", "potency_summary.csv"})
    if kind == "binding_kinetics" and config.get("steady_state", {}).get("enabled"):
        required.add("steady_state.json")
    if kind in {"binding_kinetics", "dose_response_4pl"} and config.get("provenance"):
        required.add("source_provenance.json")
    if kind == "potency_assay" and config.get("input_mode") == "dose_runs":
        required.update({"input.original.csv", "per_run_import.json"})
    return required


def _verify_dose_snapshots(run, hashes):
    with (run / "input.csv").open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream)
        if "dose_run" not in (rows.fieldnames or ()):
            raise ValueError("Missing upstream snapshot column")
        snapshots = {row["dose_run"].replace("\\", "/") for row in rows}
    if not snapshots:
        raise ValueError("Missing upstream dose snapshots")
    for name in snapshots:
        if not re.fullmatch(r"upstream/(0|[1-9][0-9]*)", name) or f"{name}/manifest.json" not in hashes:
            raise ValueError("Missing or invalid upstream dose snapshot")
        verify_run(run / name, expected_type="dose_response_4pl")


def verify_run(run, *, expected_type=None):
    run = Path(run)
    scientific = _scientific_files(run)
    manifest = json.loads((run / "manifest.json").read_text())
    if type(manifest.get("schema_version")) is not int or manifest["schema_version"] != 1:
        raise ValueError("Unsupported scientific manifest schema")
    version = manifest.get("package_version")
    if not isinstance(version, str) or not re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+", version):
        raise ValueError("Invalid package version in scientific manifest")
    hashes = manifest.get("scientific_artifacts_sha256")
    if not isinstance(hashes, dict):
        raise ValueError("Missing scientific artifact hashes")
    # A Windows v1 manifest can be verified after transfer to a POSIX host.
    hashes = {name.replace("\\", "/"): digest for name, digest in hashes.items()}
    if len(hashes) != len(manifest["scientific_artifacts_sha256"]):
        raise ValueError("Ambiguous scientific artifact name")
    if set(hashes) != scientific.keys():
        mismatch = sorted(set(hashes).symmetric_difference(scientific))[0]
        raise ValueError(f"Scientific artifact inventory changed: {mismatch}")
    if missing := {"results.json", "config.resolved.json"}.difference(hashes):
        raise ValueError(f"Missing required scientific artifacts: {sorted(missing)}")
    kind = manifest.get("analysis_type", "equilibrium_binding")
    if expected_type is not None and kind != expected_type:
        raise ValueError(f"Expected a verified {expected_type} analysis")
    release = tuple(map(int, version.split(".")))
    for name, path in scientific.items():
        if sha(path) != hashes[name]:
            raise ValueError(f"Scientific artifact changed: {name}")
    config = json.loads(scientific["config.resolved.json"].read_text())
    if config.get("analysis_type", "equilibrium_binding") != kind:
        raise ValueError("Scientific manifest and configuration disagree on analysis type")
    required = _required_artifacts(kind, release, config)
    if missing := required.difference(hashes):
        raise ValueError(f"Missing required scientific artifacts: {sorted(missing)}")
    original = "input.original.csv" if kind == "potency_assay" and config.get("input_mode") == "dose_runs" else "input.csv"
    if manifest.get("input_sha256") != hashes.get(original) or (original != "input.csv" and original not in hashes):
        raise ValueError("Scientific input hash changed")
    if original == "input.original.csv":
        _verify_dose_snapshots(run, hashes)
    return manifest
