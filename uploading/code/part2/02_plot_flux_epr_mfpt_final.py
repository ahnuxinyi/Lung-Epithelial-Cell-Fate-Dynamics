# -*- coding: utf-8 -*-
import warnings
warnings.filterwarnings("ignore")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from config_flux_epr_mfpt import DISPLAY_NAMES, OUTPUT_DIR


SCRIPT_VERSION = "2026-07-30_stats_panel_and_single_flux"

FIGURE_DIR = OUTPUT_DIR / "关系图"
SINGLE_FLUX_DIR = FIGURE_DIR / "单路径Flux_MFPT"
ORIGIN_DIR = OUTPUT_DIR / "Origin数据"
SINGLE_ORIGIN_DIR = ORIGIN_DIR / "单路径Flux_MFPT"

for folder in [FIGURE_DIR, SINGLE_FLUX_DIR, ORIGIN_DIR, SINGLE_ORIGIN_DIR]:
    folder.mkdir(parents=True, exist_ok=True)


FLUX_FIGURES = {
    "Flux_MFPT_AT2_Krt8_vs_club_Krt8": [
        "activated_AT2_to_Krt8_ADI",
        "activated_club_to_Krt8_ADI",
    ],
    "Flux_MFPT_AT2_AT1_vs_AT2_Krt8": [
        "activated_AT2_to_AT1",
        "activated_AT2_to_Krt8_ADI",
    ],
    "Flux_MFPT_three_transitions": [
        "activated_AT2_to_Krt8_ADI",
        "activated_club_to_Krt8_ADI",
        "activated_AT2_to_AT1",
    ],
}

EPR_FIGURES = {
    "EPR_MFPT_AT2_Krt8_vs_club_Krt8": [
        "activated_AT2_to_Krt8_ADI",
        "activated_club_to_Krt8_ADI",
    ],
    "EPR_MFPT_club_three_transitions": [
        "activated_club_to_goblet",
        "activated_club_to_ciliated",
        "activated_club_to_Krt8_ADI",
    ],
}

# 六条路径分别绘制一张 Flux–MFPT 图。
SINGLE_FLUX_TRANSITIONS = [
    "activated_AT2_to_Krt8_ADI",
    "Krt8_ADI_to_AT1",
    "activated_club_to_Krt8_ADI",
    "activated_club_to_ciliated",
    "activated_club_to_goblet",
    "activated_AT2_to_AT1",
]

MARKERS = ["o", "s", "^", "D", "v", "P"]


def format_p_value(p_value):
    if p_value < 0.001:
        return f"{p_value:.2e}"
    return f"{p_value:.3f}"


def fit_line_with_ci(x, y, n_line=200):
    result = stats.linregress(x, y)
    x_line = np.linspace(np.min(x), np.max(x), n_line)
    y_line = result.intercept + result.slope * x_line

    residual = y - (result.intercept + result.slope * x)
    dof = len(x) - 2
    sxx = np.sum((x - np.mean(x)) ** 2)

    if dof <= 0 or sxx <= 0:
        return result, x_line, y_line, np.full_like(x_line, np.nan)

    residual_std = np.sqrt(np.sum(residual ** 2) / dof)
    mean_se = residual_std * np.sqrt(
        1.0 / len(x) + (x_line - np.mean(x)) ** 2 / sxx
    )
    t_value = stats.t.ppf(0.975, dof)
    ci = t_value * mean_se
    return result, x_line, y_line, ci


def add_statistics_panel(fig, ax, statistics_lines, single_transition):
    statistics_text = "\n\n".join(statistics_lines)

    if single_transition:
        ax.text(
            0.03,
            0.97,
            statistics_text,
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=9,
            linespacing=1.25,
            bbox={
                "boxstyle": "round,pad=0.45",
                "facecolor": "white",
                "edgecolor": "0.5",
                "alpha": 0.92,
            },
        )
    else:
        # 统计量放在坐标轴右侧，避免被图例或数据点遮挡。
        fig.subplots_adjust(right=0.68)
        ax.text(
            1.03,
            1.00,
            statistics_text,
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=8,
            linespacing=1.25,
            clip_on=False,
            bbox={
                "boxstyle": "round,pad=0.45",
                "facecolor": "white",
                "edgecolor": "0.5",
                "alpha": 0.92,
            },
        )


def draw_relation(
    data,
    figure_name,
    transitions,
    x_column,
    x_label,
    relation_name,
    figure_dir,
    origin_dir,
):
    single_transition = len(transitions) == 1
    figsize = (6.2, 4.8) if single_transition else (8.8, 4.8)
    fig, ax = plt.subplots(figsize=figsize)

    regression_rows = []
    origin_rows = []
    statistics_lines = []

    for index, transition_id in enumerate(transitions):
        part = data.loc[data["transition_id"] == transition_id].copy()
        part = part.sort_values("D")

        if part.empty:
            raise ValueError(f"没有找到路径数据：{transition_id}")

        x_raw = part[x_column].to_numpy(dtype=float)
        y = part["log_relative_MFPT"].to_numpy(dtype=float)
        D = part["D"].to_numpy(dtype=float)

        if np.any(x_raw <= 0):
            raise ValueError(f"{transition_id} 的 {x_column} 存在非正值，不能取对数。")

        x = np.log(x_raw)

        if np.any(~np.isfinite(x)) or np.any(~np.isfinite(y)):
            raise ValueError(f"{transition_id} 存在非有限对数输入。")

        fit, x_line, y_line, ci = fit_line_with_ci(x, y)
        r_squared = fit.rvalue ** 2
        p_value = fit.pvalue
        p_text = format_p_value(p_value)

        display_name = DISPLAY_NAMES.get(transition_id, transition_id)
        marker = MARKERS[index % len(MARKERS)]

        line = ax.plot(
            x,
            y,
            marker=marker,
            markersize=5,
            linewidth=1.2,
            label=display_name,
        )[0]

        ax.plot(
            x_line,
            y_line,
            linestyle="--",
            linewidth=1.2,
            color=line.get_color(),
        )

        if np.all(np.isfinite(ci)):
            ax.fill_between(
                x_line,
                y_line - ci,
                y_line + ci,
                alpha=0.16,
                color=line.get_color(),
            )

        for x_value, y_value, d_value in zip(x, y, D):
            ax.annotate(
                f"D={d_value:.2f}",
                (x_value, y_value),
                xytext=(4, 4),
                textcoords="offset points",
                fontsize=7,
            )

        statistics_lines.append(
            f"{display_name}\n"
            f"R² = {r_squared:.3f}\n"
            f"P = {p_text}"
        )

        regression_rows.append({
            "relation": relation_name,
            "figure_name": figure_name,
            "transition_id": transition_id,
            "n": len(x),
            "slope": fit.slope,
            "intercept": fit.intercept,
            "R_squared": r_squared,
            "Pearson_r": fit.rvalue,
            "p_value": p_value,
            "slope_stderr": fit.stderr,
        })

        for d_value, x_value, y_value, raw_value, mfpt_value in zip(
            D,
            x,
            y,
            x_raw,
            part["relative_MFPT"].to_numpy(dtype=float),
        ):
            origin_rows.append({
                "figure_name": figure_name,
                "transition_id": transition_id,
                "display_name": display_name,
                "D": d_value,
                "x": x_value,
                "y": y_value,
                "x_raw": raw_value,
                "relative_MFPT": mfpt_value,
                "R_squared": r_squared,
                "p_value": p_value,
            })

    ax.set_xlabel(x_label)
    ax.set_ylabel("ln(Relative MFPT)")
    ax.set_title(figure_name.replace("_", " "))
    ax.tick_params(direction="in")
    ax.legend(frameon=False, fontsize=8, loc="best")

    add_statistics_panel(
        fig=fig,
        ax=ax,
        statistics_lines=statistics_lines,
        single_transition=single_transition,
    )

    if single_transition:
        fig.tight_layout()
    else:
        fig.subplots_adjust(left=0.10, bottom=0.13, top=0.90)

    for extension in ["png", "pdf", "svg"]:
        fig.savefig(
            figure_dir / f"{figure_name}.{extension}",
            dpi=600 if extension == "png" else None,
            bbox_inches="tight",
        )
    plt.close(fig)

    pd.DataFrame(origin_rows).to_csv(
        origin_dir / f"{figure_name}_Origin.csv",
        index=False,
        encoding="utf-8-sig",
    )
    return regression_rows


def main():
    print("running plotting script version:", SCRIPT_VERSION)

    metrics_path = OUTPUT_DIR / "all_D_six_paths_metrics.csv"
    data = pd.read_csv(metrics_path)

    required_columns = {
        "D",
        "transition_id",
        "path_flux_forward",
        "EPR_paper_interior",
        "log_relative_MFPT",
        "relative_MFPT",
    }
    missing_columns = required_columns.difference(data.columns)
    if missing_columns:
        raise KeyError(f"汇总表缺少列：{sorted(missing_columns)}")

    regression_rows = []

    # 原有三张组合 Flux–MFPT 图。
    for figure_name, transitions in FLUX_FIGURES.items():
        regression_rows.extend(
            draw_relation(
                data=data,
                figure_name=figure_name,
                transitions=transitions,
                x_column="path_flux_forward",
                x_label="ln(Path forward flux)",
                relation_name="Flux–MFPT",
                figure_dir=FIGURE_DIR,
                origin_dir=ORIGIN_DIR,
            )
        )

    # 新增：六条路径分别绘制一张 Flux–MFPT 图。
    for transition_id in SINGLE_FLUX_TRANSITIONS:
        figure_name = f"Flux_MFPT_single_{transition_id}"
        regression_rows.extend(
            draw_relation(
                data=data,
                figure_name=figure_name,
                transitions=[transition_id],
                x_column="path_flux_forward",
                x_label="ln(Path forward flux)",
                relation_name="Flux–MFPT single",
                figure_dir=SINGLE_FLUX_DIR,
                origin_dir=SINGLE_ORIGIN_DIR,
            )
        )

    # 原有两张组合 EPR–MFPT 图。
    for figure_name, transitions in EPR_FIGURES.items():
        regression_rows.extend(
            draw_relation(
                data=data,
                figure_name=figure_name,
                transitions=transitions,
                x_column="EPR_paper_interior",
                x_label="ln(EPR)",
                relation_name="EPR–MFPT",
                figure_dir=FIGURE_DIR,
                origin_dir=ORIGIN_DIR,
            )
        )

    regression_df = pd.DataFrame(regression_rows)
    regression_df.to_csv(
        OUTPUT_DIR / "relationship_regression_results.csv",
        index=False,
        encoding="utf-8-sig",
    )

    version_path = OUTPUT_DIR / "绘图代码版本.txt"
    version_path.write_text(
        f"SCRIPT_VERSION={SCRIPT_VERSION}\n"
        f"script_file={__file__}\n",
        encoding="utf-8",
    )

    print("combined figures saved to:", FIGURE_DIR)
    print("single-path Flux–MFPT figures saved to:", SINGLE_FLUX_DIR)
    print("Origin data saved to:", ORIGIN_DIR)
    print("version record saved to:", version_path)


if __name__ == "__main__":
    main()
