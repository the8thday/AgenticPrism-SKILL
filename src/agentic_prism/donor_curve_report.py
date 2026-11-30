"""Display saved wells and conditional predictions by donor. Rendering never fits a model."""

from pathlib import Path

import pandas as pd

from . import plot_style
from .report import font_setup


def _caption(primary, key, label):
    endpoint = primary[key]
    if endpoint["status"] != "reported":
        return f"{label} withheld"
    lo, hi = endpoint["ci95"]
    return f"{label} {endpoint['estimate']:.3g} (95% CI {lo:.3g} to {hi:.3g})"


def render(run, result, style):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    output = Path(run) / "figures"
    output.mkdir(exist_ok=True)
    wells = pd.DataFrame(result["observations"])
    donor_ids = list(wells["donor_id"].unique())
    predictions = pd.DataFrame(result["curve_grid"])
    primary = result["primary"]
    draw_lines = not predictions.empty and any(
        primary[key]["status"] == "reported"
        for key in ("ec50_ratio", "emax_difference")
    )
    theme = plot_style.THEMES[style]
    arms = ("reference", "candidate")
    positive = wells.loc[wells.concentration > 0, "concentration"]
    caption = (
        _caption(primary, "ec50_ratio", "EC50 candidate/reference")
        + "\n"
        + _caption(primary, "emax_difference", "High-dose candidate − reference")
    )
    names = []
    with plt.rc_context(plot_style.rc(theme, *font_setup())):
        for start in range(0, len(donor_ids), 6):
            page = donor_ids[start : start + 6]
            ncols = min(3, len(page))
            nrows = (len(page) + ncols - 1) // ncols
            fig, axes = plt.subplots(
                nrows,
                ncols,
                sharex=True,
                sharey=True,
                squeeze=False,
                figsize=(3.15 * ncols + 0.5, 2.35 * nrows + 1.9),
            )
            for ax, donor in zip(axes.flat, page):
                for j, arm in enumerate(arms):
                    points = wells[(wells.donor_id == donor) & (wells.arm == arm)]
                    ax.plot(
                        points.concentration,
                        points.response,
                        alpha=0.56,
                        **plot_style.point_style(theme, j, size=3.2),
                    )
                    if draw_lines:
                        curve = predictions[
                            (predictions.donor_id == donor) & (predictions.arm == arm)
                        ].sort_values("concentration")
                        ax.plot(
                            curve.concentration,
                            curve.predicted,
                            color=plot_style.color(theme, j),
                            lw=1.4,
                        )
                if not positive.empty:
                    if (wells.concentration == 0).any():
                        ax.set_xscale("symlog", linthresh=float(positive.min()))
                    else:
                        ax.set_xscale("log")
                ax.set_title(str(donor), parse_math=False)
            for ax in list(axes.flat)[len(page) :]:
                ax.set_visible(False)
            handles = [
                Line2D(
                    [],
                    [],
                    color=plot_style.color(theme, j),
                    marker=plot_style.marker(theme, j),
                    linestyle="-" if draw_lines else "none",
                    label=result[arm],
                )
                for j, arm in enumerate(arms)
            ]
            legend = fig.legend(
                handles=handles, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 0.945)
            )
            for label in legend.get_texts():
                label.set_parse_math(False)
            legend_text = (
                "Wells and conditional fitted responses"
                if draw_lines
                else "Observed wells"
            )
            fig.suptitle(legend_text, y=0.99, fontsize=12)
            fig.text(
                0.52,
                0.16,
                f"Concentration ({result['concentration_unit']})",
                ha="center",
                parse_math=False,
            )
            fig.text(
                0.015,
                0.52,
                f"Response ({result['response_unit']})",
                va="center",
                rotation=90,
                parse_math=False,
            )
            fig.text(0.52, 0.04, caption, ha="center", fontsize=8.5)
            fig.subplots_adjust(
                left=0.12, right=0.98, top=0.82, bottom=0.25, hspace=0.45, wspace=0.2
            )
            name = f"donor_curves_{start // 6 + 1}"
            plot_style.save(fig, output / name, theme, 200)
            names.append(name)
    return names


def write_tables(out, result):
    for filename, key in (
        ("donor_predictions.csv", "predictions"),
        ("observed_donor_differences.csv", "observed_donor_differences"),
    ):
        if result[key]:
            pd.DataFrame(result[key]).to_csv(out / filename, index=False)


def primary_table(result, source):
    """Format the saved endpoint states and their original direction and units."""
    from html import escape
    from . import report_shell as shell

    endpoints = result["primary"]
    counts = result["counts"]
    obs = endpoints["observed_dose_difference"]
    labels = {
        "ec50_ratio": "EC50 比（候选物 / 参照物）",
        "emax_difference": "高剂量平台差（候选物 − 参照物）",
    }
    if obs["status"] != "not_requested":
        dose = shell.fmt(obs["concentration"])
        labels["observed_dose_difference"] = (
            f"{dose} {result['concentration_unit']} 实测配对差"
        )
    rows = []
    for key, label in labels.items():
        item = endpoints[key]
        if item["status"] == "reported":
            value = shell.fmt(item["estimate"])
            interval = " – ".join(map(shell.fmt, item["ci95"]))
        else:
            value, interval = "暂缓报告", "—"
        unit = "倍" if key == "ec50_ratio" else escape(result["response_unit"])
        rows.append(
            f"<tr><th>{escape(label)}</th><td>{value}</td><td>{interval}</td><td>{unit}</td></tr>"
        )
    elements = [
        f"<p>{escape(result['candidate'])} 与 {escape(result['reference'])} · "
        f"{escape(result['endpoint'])} · {escape(result['timepoint'])} · "
        f"{counts['donors']} 位供体、{counts['wells']} 个孔</p>",
        shell.table_wrap(
            "<table><thead><tr><th>比较</th><th>估计值</th><th>逐项 95% 区间</th>"
            "<th>单位</th></tr></thead><tbody>" + "".join(rows) + "</tbody></table>"
        ),
    ]
    if obs["status"] == "reported":
        signs = obs["counts"]
        elements.append(
            f"<p>在指定浓度下，候选物读数较高、较低和相等的供体数分别为 "
            f"{signs['candidate_higher']}、{signs['candidate_lower']} 和 "
            f"{signs['equal_measured_means']}。方向以原始响应量表为准。</p>"
        )
    spreads = endpoints["donor_variability"]
    elements.append(
        "<p>供体间标准差（描述性估计）：log EC50 为 "
        f"{shell.fmt(spreads['sd_log_ec50']['estimate'])}，高剂量响应为 "
        f"{shell.fmt(spreads['sd_emax']['estimate'])} {escape(result['response_unit'])}。</p>"
    )
    elements.append(f"<p>数据来源：{escape(source)}</p>")
    return "".join(elements)
