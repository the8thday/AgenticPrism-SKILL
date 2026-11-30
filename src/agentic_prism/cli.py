import argparse
import json
import sys
from pathlib import Path
from . import __version__


def _add_prism_source_arguments(parser):
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--run", type=Path, help="Verified donor_curve run directory")
    source.add_argument("--csv", type=Path, help="UTF-8 CSV with named columns")
    parser.add_argument("--x", help="Numeric X column for an XY table")
    parser.add_argument("--y", action="append", help="Numeric Y column (repeat for multiple data sets)")
    parser.add_argument("--row-titles", help="Text column to use as row titles")
    parser.add_argument("--title", help="CSV table title (defaults to the source filename stem)")


def main():
    p = argparse.ArgumentParser(description="AgenticPrism: validated module entry points")
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="command", required=True)
    a = sub.add_parser("analyze", help="Run a supported analysis (see the module registry for analysis_type values)")
    a.add_argument("--config", required=True)
    a.add_argument("--output", required=True)
    a.add_argument("--no-render", action="store_true")
    r = sub.add_parser("render", help="Render saved results, without fitting")
    r.add_argument("--run", required=True)
    r.add_argument("--style", choices=["standard", "prism_like"])
    r.add_argument("--annotate-significance", action="store_true",
                   help="Group plots only: draw brackets and stars from saved adjusted p values (no new tests)")
    v = sub.add_parser("verify", help="Verify analysis artifact hashes")
    v.add_argument("--run", required=True)
    imp = sub.add_parser("import-octet", help="Import verified Octet Results.txt layout with explicit metadata")
    imp.add_argument("--manifest", required=True)
    imp.add_argument("--output", required=True)
    surface = sub.add_parser("import-surface", help="Import verified T200 or Carterra XY export with declared metadata")
    surface.add_argument("--manifest", required=True)
    surface.add_argument("--output", required=True)
    plate = sub.add_parser("import-plate", help="Convert plate-reader grid CSVs and plate-map layers to a long table")
    plate.add_argument("--manifest", required=True)
    plate.add_argument("--output", required=True)
    inspect = sub.add_parser("inspect-prism", help="Inventory .prism/.pzfx data without writing or fitting")
    inspect.add_argument("--input", required=True)
    prism = sub.add_parser("import-prism", help="Preserve Prism stored values, metadata and source hashes")
    prism.add_argument("--input", required=True)
    prism.add_argument("--output", required=True)
    prism_verify = sub.add_parser("verify-prism", help="Verify extraction hashes, not scientific validity")
    prism_verify.add_argument("--run", required=True)
    export = sub.add_parser("export-prism", help="Write editable GraphPad data tables from a saved run or CSV")
    _add_prism_source_arguments(export)
    export.add_argument("--output", required=True, type=Path, help="New .pzfx file or native .prism file")
    export.add_argument("--template", type=Path, help="Matching .pzfx project to retain existing graph/layout settings")
    export.add_argument("--prism-app", type=Path, help="Installed GraphPad Prism application for native output")
    check_export = sub.add_parser("verify-prism-export", help="Compare a saved GraphPad project with its source tables")
    _add_prism_source_arguments(check_export)
    check_export.add_argument("--input", required=True, type=Path, help="Project to compare, including native Save As copies")
    doc = sub.add_parser("doctor", help="Report runtime version, Python, dependency pins and collection match")
    doc.add_argument("--collection", help="Skill collection root to compare against (the folder holding skills/)")
    args = p.parse_args()
    try:
        if args.command == "analyze":
            from .workflow import analyze
            out = analyze(args.config, args.output, not args.no_render)
            result = json.loads((out / "results.json").read_text())
            if result.get("analysis_type") == "variance_components":
                print(json.dumps({"output": str(out), "status": result["status"],
                                  "interpretation": "Precision estimates do not establish SOP acceptance"}))
                return 0
            if result.get("analysis_type") in ("method_validation", "ada_sensitivity", "ada_drug_tolerance", "stability", "potency_assay", "comparability", "specification"):
                facts = json.loads((out / "interpretation_facts.json").read_text())
                print(json.dumps({"output": str(out), "analysis_type": result["analysis_type"], "primary": facts["primary"],
                                  "must_mention": facts["must_mention"],
                                  "interpretation": "Meeting declared criteria is part of a validation, not regulatory acceptance"}, ensure_ascii=False))
                return 0
            if result.get("analysis_type") == "population_pk":
                p = result["primary"]
                print(json.dumps({"output": str(out), "analysis_type": "population_pk", "structural_model": p["structural_model"],
                                  "parameters": {k: v["status"] for k, v in p["parameters"].items()}, "covariance": p["covariance"]["status"],
                                  "interpretation": "Read must_mention; withheld parameters are not results and comparison models are descriptive"}, ensure_ascii=False))
                return 0
            if result.get("analysis_type") == "pk_nca":
                dp = result["primary"].get("dose_proportionality") or {"parameters": {}}
                print(json.dumps({"output": str(out), "analysis_type": "pk_nca", "counts": result["primary"]["counts"],
                                  "dose_proportionality": {k: v.get("conclusion", v["status"]) for k, v in dp["parameters"].items()},
                                  "interpretation": "Read per-subject status and must_mention; withheld terminal parameters are not reportable"}, ensure_ascii=False))
                return 0
            if result.get("analysis_type") in ("epitope_binning", "drug_combination", "hts_qc", "sample_size", "thermal_unfolding", "competing_risks", "nested_comparison", "ancova", "curve_auc", "standard_curve", "qpcr_relative", "nonlinear_fit", "location_test", "generalized_regression", "roc_analysis", "rater_agreement", "outlier_screen", "censored_comparison", "potency_ranking", "growth_rate_inhibition", "panel_comparison", "enzyme_inhibition", "receptor_occupancy", "pca", "clustering", "fih_dose", "quantal_dose_response", "ordinal_regression", "schild_gaddum", "operational_agonism", "operational_bias", "competition_association", "survival_model", "tumor_growth_model", "donor_curve"):
                print(json.dumps({"output": str(out), "analysis_type": result["analysis_type"], "primary": result["primary"]}, ensure_ascii=False))
                return
            failed = sum(f["status"] == "failed" for f in result["fits"])
            counts = ({"n_fit_groups": len(result["fits"]),
                       "n_sensorgrams": sum(f["n_curves"] for f in result["fits"])}
                      if result.get("analysis_type") == "binding_kinetics" else
                      {"n_plates": len(result["fits"]), "n_unknown_wells": len(result["wells"])}
                      if result.get("analysis_type") == "elisa_quantification" else
                      {"n_comparisons": 1} if result.get("analysis_type") == "group_comparison" else
                      {"n_groups": result["fits"][0]["n_groups"], "n_contrasts": len(result["contrasts"])}
                      if result.get("analysis_type") in ("multi_group_comparison", "nonparametric", "mmrm", "repeated_measures", "time_to_event", "tumor_growth") else
                      {"n_curves": len(result["fits"])})
            unreportable = sum(not f.get("reportable", f["status"] != "failed") for f in result["fits"])
            withheld = sum(w["status"] != "quantified" for w in result.get("wells", []))
            print(json.dumps({"run": str(out), **counts, "n_failed": failed,
                              "n_unreportable_fits": unreportable, "n_withheld_wells": withheld,
                              "interpretation": "Read reportable/status and diagnostics; exit zero means execution completed, not scientific validation"}, ensure_ascii=False))
            return 3 if failed else 0
        if args.command == "render":
            from .workflow import verify_run
            verify_run(args.run)
            cfg = json.loads((Path(args.run)/"config.resolved.json").read_text())
            from .extension_workflow import TYPES, render_extension
            if cfg["analysis_type"] in TYPES:
                print(render_extension(Path(args.run), args.style))
            elif cfg["analysis_type"] == "cell_binding" or (cfg["analysis_type"] == "equilibrium_binding" and cfg["model"] != "one_site_with_baseline"):
                from .affinity_workflow import render_affinity
                print(render_affinity(Path(args.run), args.style))
            elif cfg["analysis_type"] in ("stability", "potency_assay", "comparability", "specification"):
                from .cmc_workflow import render_cmc
                print(render_cmc(Path(args.run), args.style))
            elif cfg["analysis_type"] == "variance_components":
                from .precision_workflow import render_precision
                print(render_precision(Path(args.run), args.style))
            elif cfg["analysis_type"] == "ada_cut_point":
                from .ada_workflow import render_ada
                print(render_ada(Path(args.run), args.style))
            elif cfg["analysis_type"] == "method_validation":
                from .method_validation_workflow import render_method_validation
                print(render_method_validation(Path(args.run), args.style))
            elif cfg["analysis_type"] in ("ada_sensitivity", "ada_drug_tolerance"):
                from .ada_performance import render_ada_performance
                print(render_ada_performance(Path(args.run), args.style))
            elif cfg["analysis_type"] == "binding_kinetics":
                if cfg.get("model", "one_to_one") != "one_to_one":
                    from .advanced_kinetics_workflow import render_advanced
                    print(render_advanced(Path(args.run), args.style))
                else:
                    from .kinetics_report import render_kinetics
                    print(render_kinetics(Path(args.run), args.style))
            elif cfg["analysis_type"] == "dose_response_4pl":
                from .dose_report import render_dose
                print(render_dose(Path(args.run), args.style))
            elif cfg["analysis_type"] in ("elisa_quantification", "group_comparison", "multi_group_comparison", "nonparametric", "mmrm", "repeated_measures", "time_to_event", "tumor_growth"):
                from .simple_report import render_simple
                print(render_simple(Path(args.run), args.style, args.annotate_significance))
            else:
                from .report import render_report
                print(render_report(Path(args.run), args.style))
        elif args.command == "doctor":
            from .doctor import doctor
            report = doctor(args.collection)
            print(json.dumps(report, ensure_ascii=False, indent=2))
            return 1 if report["status"] == "error" else 0
        elif args.command == "inspect-prism":
            from .prism_import import read_prism, summarize
            print(json.dumps(summarize(read_prism(args.input)), ensure_ascii=False, indent=2))
        elif args.command == "import-prism":
            from .prism_import import import_prism
            out = import_prism(args.input, args.output)
            print(json.dumps({"output": str(out), "report": str(out / "import_report.json"),
                              "status": "extracted_with_limits", "scientific_inference": "not_performed"}))
        elif args.command == "verify-prism":
            from .prism_import import verify_prism_import
            verify_prism_import(args.run)
            print("Extraction artifact hashes verified; scientific validity not assessed")
        elif args.command in {"export-prism", "verify-prism-export"}:
            from .prism_export import export_prism, source_tables, verify_export
            source = dict(run=args.run, csv_path=args.csv, title=args.title,
                          x_column=args.x, y_columns=args.y, row_title_column=args.row_titles)
            if args.command == "export-prism":
                receipt = export_prism(args.output, template=args.template, prism_app=args.prism_app, **source)
            else:
                tables = source_tables(**source)
                digest = verify_export(args.input, tables, args.input.suffix.lower().lstrip("."), ordered=False)
                receipt = {"input": str(args.input), "data_tables": len(tables),
                           "verification": "data_sheets_read_back", "sha256": digest}
            print(json.dumps(receipt, ensure_ascii=False, indent=2))
        elif args.command == "import-surface":
            from .surface_import import import_surface
            print(import_surface(args.manifest, args.output))
        elif args.command == "import-plate":
            from .plate_import import import_plates
            print(import_plates(args.manifest, args.output))
        elif args.command == "import-octet":
            from .octet_import import import_octet
            print(import_octet(args.manifest,args.output))
        else:
            from .workflow import verify_run
            verify_run(args.run)
            print("Scientific artifact hashes verified")
        return 0
    except Exception as exc:
        print(f"{type(exc).__name__}: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
