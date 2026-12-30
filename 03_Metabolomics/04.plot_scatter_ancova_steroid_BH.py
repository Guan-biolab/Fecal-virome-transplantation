#!/usr/bin/env python3
"""Publication-ready ANCOVA contribution analysis for A23_k149_1012 and metabolites.

Run from the A23 root folder:
    python 03_code/plot_scatter_ancova_steroid_BH_revised.py AB --virus matched_AB.tsv
    python 03_code/plot_scatter_ancova_steroid_BH_revised.py CD --virus matched_CD.tsv
    python 03_code/plot_scatter_ancova_steroid_BH_revised.py AB --virus matched_AB.tsv --log1p

Statistical framework (per metabolite):
  1) Virus unique contribution conditional on group:
       reduced: metabolite ~ group
       full:    metabolite ~ group + virus
  2) Group unique contribution conditional on virus:
       reduced: metabolite ~ virus
       full:    metabolite ~ virus + group
  3) Homogeneity of regression slopes diagnostic:
       interaction: metabolite ~ group * virus

BH correction scope:
  AB: all metabolites displayed in Fig3D.
  CD: steroid-derived metabolites only (non-missing corr_q_steroid_family).
"""

import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import f as f_dist, pearsonr

# Reuse the original input-reading functions.
from pearson_optional import A23, read_edges, read_metabolites, read_virus

ROOT = Path(__file__).resolve().parent.parent
REPRO = ROOT / "04_reproduced"
PANEL = {"AB": "3D", "CD": "7D"}

# Exact sample-to-treatment mapping.
# AB (B_vs_A): A = PBS; B = K. pneumoniae.
# CD (D_vs_C): C = Vehicle; D = FVT.
SAMPLE_GROUPS = {
    # FVT samples (D in CD)
    "A23": "FVT", "A33": "FVT", "A47": "FVT", "A48": "FVT", "A49": "FVT", "A50": "FVT",
    # PBS samples (A in AB)
    "A25": "PBS", "A27": "PBS", "A28": "PBS", "A30": "PBS", "A34": "PBS", "A38": "PBS",
    # K. pneumoniae samples (B in AB)
    "B23": "K. pneumoniae", "B27": "K. pneumoniae", "B34": "K. pneumoniae",
    "B38": "K. pneumoniae", "B47": "K. pneumoniae", "B48": "K. pneumoniae",
    # Vehicle samples (C in CD)
    "B25": "Vehicle", "B28": "Vehicle", "B30": "Vehicle",
    "B33": "Vehicle", "B49": "Vehicle", "B50": "Vehicle",
}

EXPECTED_GROUPS = {
    "AB": ("PBS", "K. pneumoniae"),
    "CD": ("Vehicle", "FVT"),
}

GROUP_COLORS = {
    "PBS": "#4C78A8",
    "K. pneumoniae": "#E45756",
    "Vehicle": "#72B7B2",
    "FVT": "#F58518",
}

# Formal italic formatting for legend display only.
GROUP_DISPLAY_LABELS = {
    "PBS": "PBS",
    "K. pneumoniae": r"$\it{K.\ pneumoniae}$",
    "Vehicle": "Vehicle",
    "FVT": "FVT",
}


def fmt_num(val, fmt=".3g"):
    """Format finite numbers cleanly; render NaN/None as NA."""
    return f"{val:{fmt}}" if pd.notna(val) and np.isfinite(val) else "NA"


def fmt_p(val):
    """Publication-style P/q value formatting."""
    if not (pd.notna(val) and np.isfinite(val)):
        return "NA"
    if val < 0.001:
        return f"{val:.2e}"
    return f"{val:.3f}"


def bh_adjust(p_values):
    """Benjamini-Hochberg adjustment; NaN values remain NaN."""
    p_values = np.asarray(p_values, dtype=float)
    q_values = np.full(p_values.shape, np.nan, dtype=float)
    valid = np.isfinite(p_values)
    p = p_values[valid]
    if p.size == 0:
        return q_values

    order = np.argsort(p)
    ranked = p[order]
    m = len(ranked)
    adjusted = ranked * m / np.arange(1, m + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)

    valid_indices = np.flatnonzero(valid)
    q_values[valid_indices[order]] = adjusted
    return q_values


def fit_ols_rss(y, design):
    """Fit OLS by least squares and return RSS, rank, coefficients and R²."""
    y = np.asarray(y, dtype=float)
    design = np.asarray(design, dtype=float)

    beta, _, rank, _ = np.linalg.lstsq(design, y, rcond=None)
    residuals = y - design @ beta
    rss = float(np.dot(residuals, residuals))
    tss = float(np.sum((y - y.mean()) ** 2))
    r2 = np.nan if tss <= 0 else 1.0 - rss / tss
    return rss, int(rank), beta, r2


def nested_f_test(y, reduced_design, full_design):
    """Partial F test for nested OLS models; returns NaNs if not estimable."""
    n = len(y)
    rss_reduced, rank_reduced, _, r2_reduced = fit_ols_rss(y, reduced_design)
    rss_full, rank_full, _, r2_full = fit_ols_rss(y, full_design)

    df_num = rank_full - rank_reduced
    df_den = n - rank_full

    if df_num < 1 or df_den < 1:
        return {
            "F": np.nan, "df1": df_num, "df2": df_den, "p": np.nan,
            "delta_r2": np.nan, "partial_r2": np.nan,
            "r2_reduced": r2_reduced, "r2_full": r2_full,
            "rss_reduced": rss_reduced, "rss_full": rss_full,
            "status": "not_estimable_rank_or_residual_df",
        }

    rss_diff = rss_reduced - rss_full
    tolerance = 1e-10 * max(1.0, abs(rss_reduced), abs(rss_full))
    if rss_diff < -tolerance:
        return {
            "F": np.nan, "df1": df_num, "df2": df_den, "p": np.nan,
            "delta_r2": np.nan, "partial_r2": np.nan,
            "r2_reduced": r2_reduced, "r2_full": r2_full,
            "rss_reduced": rss_reduced, "rss_full": rss_full,
            "status": "invalid_non_nested_models",
        }

    rss_diff = max(0.0, rss_diff)
    mse_full = rss_full / df_den
    if mse_full <= 0:
        f_stat = np.inf if rss_diff > 0 else np.nan
        p_value = 0.0 if np.isinf(f_stat) else np.nan
    else:
        f_stat = (rss_diff / df_num) / mse_full
        p_value = float(f_dist.sf(f_stat, df_num, df_den))

    delta_r2 = r2_full - r2_reduced
    partial_r2 = rss_diff / rss_reduced if rss_reduced > 0 else np.nan

    return {
        "F": float(f_stat), "df1": df_num, "df2": df_den, "p": p_value,
        "delta_r2": float(delta_r2), "partial_r2": float(partial_r2),
        "r2_reduced": float(r2_reduced), "r2_full": float(r2_full),
        "rss_reduced": rss_reduced, "rss_full": rss_full,
        "status": "ok",
    }


def ancova_contribution(x, y, groups, group_order=None):
    """Estimate unique virus and group contributions using nested-model F tests."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    groups = np.asarray(groups, dtype=object)

    group_levels = (
        list(group_order)
        if group_order is not None
        else list(dict.fromkeys(groups.tolist()))
    )
    if len(group_levels) != 2:
        raise ValueError(
            f"Expected exactly two groups within a comparison; found {group_levels}"
        )

    group_dummy = (groups == group_levels[1]).astype(float)
    x_centered = x - x.mean()

    intercept = np.ones(len(y))
    design_group = np.column_stack([intercept, group_dummy])
    design_virus = np.column_stack([intercept, x_centered])
    design_full = np.column_stack([intercept, group_dummy, x_centered])
    design_interaction = np.column_stack([
        intercept, group_dummy, x_centered, group_dummy * x_centered
    ])

    virus_test = nested_f_test(y, design_group, design_full)
    group_test = nested_f_test(y, design_virus, design_full)
    interaction_test = nested_f_test(y, design_full, design_interaction)

    _, _, beta_full, r2_full = fit_ols_rss(y, design_full)

    return {
        "group_levels": group_levels,
        "virus_test": virus_test,
        "group_test": group_test,
        "interaction_test": interaction_test,
        "beta_full": beta_full,
        "r2_full": r2_full,
    }


def plot_and_analyze(comp: str, virus_path: Path, use_log1p: bool = False):
    edge_file = REPRO / f"Fig{PANEL[comp]}_edges.tsv"
    fig_edges = pd.read_csv(edge_file, sep="\t", encoding="utf-8-sig")
    wanted = set(zip(fig_edges["ion_mode"], fig_edges["metabolite_id"]))

    _, viruses, _ = read_edges(comp)
    samples, met_matrix = read_metabolites(comp, wanted, headers_only=False)
    abundance = read_virus(virus_path, samples, viruses)
    if A23 not in abundance:
        raise ValueError(f"Input file lacks {A23} / A23_k149_1012.")
    x_all = np.asarray(abundance[A23], dtype=float)

    groups = [SAMPLE_GROUPS.get(s) for s in samples]
    if any(g is None for g in groups):
        missing = [s for s, g in zip(samples, groups) if g is None]
        raise ValueError(f"Samples missing from SAMPLE_GROUPS: {missing}")

    expected_groups = EXPECTED_GROUPS[comp]
    observed_groups = set(groups)
    if observed_groups != set(expected_groups):
        counts = {name: groups.count(name) for name in sorted(observed_groups)}
        raise ValueError(
            f"{comp}: expected exactly {expected_groups}, but observed "
            f"{sorted(observed_groups)} (counts={counts}). Check workbook sample IDs "
            "and SAMPLE_GROUPS."
        )
    for group_name in expected_groups:
        count = groups.count(group_name)
        if count != 6:
            raise ValueError(
                f"{comp}: expected 6 samples in {group_name}, found {count}."
            )

    # Publication-ready Matplotlib defaults.
    plt.rcParams.update({
        "font.family": "Arial",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.linewidth": 1.0,
        "xtick.major.width": 0.9,
        "ytick.major.width": 0.9,
        "xtick.major.size": 3.5,
        "ytick.major.size": 3.5,
        "mathtext.default": "regular",
    })

    n_met = len(fig_edges)
    ncols = 4 if n_met > 9 else 3
    nrows = math.ceil(n_met / ncols)
    fig, axes = plt.subplots(
        nrows, ncols, figsize=(4.3 * ncols, 3.8 * nrows), facecolor="white"
    )
    axes = np.atleast_1d(axes).ravel()

    q_col_src = "corr_q_global" if comp == "AB" else "corr_q_steroid_family"
    q_col_out = "Original_Pearson_q_Global" if comp == "AB" else "Original_Pearson_q_Steroid_Family"
    scale_label = "log1p" if use_log1p else "raw"

    results = []
    plot_items = []

    for row in fig_edges.itertuples():
        key = (row.ion_mode, row.metabolite_id)
        y_all = np.asarray(met_matrix[key], dtype=float)

        valid = np.isfinite(x_all) & np.isfinite(y_all)
        x = x_all[valid]
        y = y_all[valid]
        g = np.asarray(groups, dtype=object)[valid]
        if len(y) < 5 or len(set(g.tolist())) != 2:
            raise ValueError(
                f"{key}: insufficient complete observations or one group absent."
            )

        if use_log1p:
            if np.any(x < 0) or np.any(y < 0):
                raise ValueError(
                    f"{key}: negative values found; log1p requires non-negative abundances."
                )
            x = np.log1p(x)
            y = np.log1p(y)

        if np.ptp(x) == 0 or np.ptp(y) == 0:
            raise ValueError(f"{key}: virus or metabolite abundance is constant.")

        ancova = ancova_contribution(x, y, g, group_order=EXPECTED_GROUPS[comp])
        pearson_r, pearson_p = pearsonr(x, y)

        orig_q = getattr(row, q_col_src, np.nan)
        shared_r2 = (
            ancova["r2_full"]
            - ancova["virus_test"]["delta_r2"]
            - ancova["group_test"]["delta_r2"]
            if np.isfinite(ancova["r2_full"])
            and np.isfinite(ancova["virus_test"]["delta_r2"])
            and np.isfinite(ancova["group_test"]["delta_r2"])
            else np.nan
        )

        # Publication-ready, standardized column names.
        record = {
            "Comparison": comp,
            "Abundance_Scale": scale_label,
            "Viral_Contig": "A23_k149_1012",
            "Ion_Mode": row.ion_mode,
            "Metabolite_ID": row.metabolite_id,
            "Metabolite_Name": row.display_label,
            "Total_n": len(y),
            "Group_1": ancova["group_levels"][0],
            "Group_1_n": int(np.sum(g == ancova["group_levels"][0])),
            "Group_2": ancova["group_levels"][1],
            "Group_2_n": int(np.sum(g == ancova["group_levels"][1])),
            "Pearson_r_Unadjusted": pearson_r,
            "Pearson_P_Unadjusted": pearson_p,
            q_col_out: orig_q,
            "Full_Model_R2": ancova["r2_full"],
            "Shared_Variance_R2": shared_r2,
            "Virus_Unique_Delta_R2": ancova["virus_test"]["delta_r2"],
            "Virus_Partial_R2": ancova["virus_test"]["partial_r2"],
            "Virus_F": ancova["virus_test"]["F"],
            "Virus_df1": ancova["virus_test"]["df1"],
            "Virus_df2": ancova["virus_test"]["df2"],
            "Virus_ANCOVA_P": ancova["virus_test"]["p"],
            "Group_Unique_Delta_R2": ancova["group_test"]["delta_r2"],
            "Group_Partial_R2": ancova["group_test"]["partial_r2"],
            "Group_F": ancova["group_test"]["F"],
            "Group_df1": ancova["group_test"]["df1"],
            "Group_df2": ancova["group_test"]["df2"],
            "Group_ANCOVA_P": ancova["group_test"]["p"],
            "Slope_Homogeneity_F": ancova["interaction_test"]["F"],
            "Slope_Homogeneity_df1": ancova["interaction_test"]["df1"],
            "Slope_Homogeneity_df2": ancova["interaction_test"]["df2"],
            "Slope_Homogeneity_P": ancova["interaction_test"]["p"],
            "Virus_Test_Status": ancova["virus_test"]["status"],
            "Group_Test_Status": ancova["group_test"]["status"],
        }
        results.append(record)
        plot_items.append((row, x, y, g, ancova, pearson_r, pearson_p))

    result_df = pd.DataFrame(results)

    if comp == "AB":
        result_df["Virus_BH_q"] = bh_adjust(result_df["Virus_ANCOVA_P"].to_numpy())
        result_df["Group_BH_q"] = bh_adjust(result_df["Group_ANCOVA_P"].to_numpy())
        print(f"\n========== AB BH correction check ({scale_label}) ==========")
        print(f"Metabolites included in virus/group BH: {len(result_df)}")

    elif comp == "CD":
        steroid_mask = result_df[q_col_out].notna()
        n_steroid = int(steroid_mask.sum())
        if n_steroid == 0:
            raise ValueError(
                f"No steroid-derived metabolites identified (all {q_col_out} are NA)."
            )

        result_df["Virus_BH_q"] = np.nan
        result_df["Group_BH_q"] = np.nan
        result_df.loc[steroid_mask, "Virus_BH_q"] = bh_adjust(
            result_df.loc[steroid_mask, "Virus_ANCOVA_P"].to_numpy()
        )
        result_df.loc[steroid_mask, "Group_BH_q"] = bh_adjust(
            result_df.loc[steroid_mask, "Group_ANCOVA_P"].to_numpy()
        )
        print(f"\n========== CD steroid-specific BH check ({scale_label}) ==========")
        print(
            f"Total: {len(result_df)}, Steroid (BH): {n_steroid}, "
            f"Non-steroid (NA): {len(result_df) - n_steroid}"
        )

    # Order BH q columns directly alongside their respective P columns.
    ordered_cols = [
        "Comparison", "Abundance_Scale", "Viral_Contig", "Ion_Mode",
        "Metabolite_ID", "Metabolite_Name", "Total_n",
        "Group_1", "Group_1_n", "Group_2", "Group_2_n",
        "Pearson_r_Unadjusted", "Pearson_P_Unadjusted", q_col_out,
        "Full_Model_R2", "Shared_Variance_R2",
        "Virus_Unique_Delta_R2", "Virus_Partial_R2",
        "Virus_F", "Virus_df1", "Virus_df2", "Virus_ANCOVA_P", "Virus_BH_q",
        "Group_Unique_Delta_R2", "Group_Partial_R2",
        "Group_F", "Group_df1", "Group_df2", "Group_ANCOVA_P", "Group_BH_q",
        "Slope_Homogeneity_F", "Slope_Homogeneity_df1",
        "Slope_Homogeneity_df2", "Slope_Homogeneity_P",
        "Virus_Test_Status", "Group_Test_Status",
    ]
    result_df = result_df[ordered_cols]
    results = result_df.to_dict(orient="records")

    # Plot each metabolite panel with publication-ready styling and bottom-right stats box.
    for ax, item, result in zip(axes, plot_items, results):
        row, x, y, g, ancova, pearson_r, pearson_p = item

        for group_name in ancova["group_levels"]:
            mask = g == group_name
            ax.scatter(
                x[mask], y[mask],
                label=GROUP_DISPLAY_LABELS[group_name],
                color=GROUP_COLORS[group_name],
                s=58, alpha=0.92, edgecolors="#222222", linewidths=0.65, zorder=3,
            )

        beta = ancova["beta_full"]
        for group_index, group_name in enumerate(ancova["group_levels"]):
            mask = g == group_name
            x_line = np.linspace(x[mask].min(), x[mask].max(), 80)
            group_indicator = 1.0 if group_index == 1 else 0.0
            y_line = beta[0] + beta[1] * group_indicator + beta[2] * (x_line - x.mean())
            ax.plot(
                x_line, y_line, color=GROUP_COLORS[group_name],
                linestyle="--", linewidth=1.35, zorder=2,
            )

        # Focused, publication-ready annotation placed in the bottom-right corner.
        stat_text = (
            f"Pearson $\\it{{r}}$ = {fmt_num(pearson_r, '.3f')}, "
            f"$\\it{{P}}$ = {fmt_p(pearson_p)}\n"
            f"Virus: $\\Delta R^2$ = {fmt_num(result['Virus_Unique_Delta_R2'], '.3f')}, "
            f"$\\it{{q}}_{{\\mathrm{{BH}}}}$ = {fmt_p(result['Virus_BH_q'])}\n"
            f"Group: $\\Delta R^2$ = {fmt_num(result['Group_Unique_Delta_R2'], '.3f')}, "
            f"$\\it{{q}}_{{\\mathrm{{BH}}}}$ = {fmt_p(result['Group_BH_q'])}\n"
            f"Slope int. $\\it{{P}}$ = {fmt_p(result['Slope_Homogeneity_P'])}"
        )
        ax.text(
            0.97, 0.04, stat_text,
            transform=ax.transAxes, va="bottom", ha="right", fontsize=7.6,
            linespacing=1.32,
            bbox=dict(
                boxstyle="round,pad=0.32", facecolor="white",
                alpha=0.88, edgecolor="#bdbdbd", linewidth=0.7,
            ),
            zorder=4,
        )

        ax.set_title(row.display_label, fontsize=10.5, fontweight="bold", pad=8)
        xlabel = (
            r"log$_{1p}$(A23_k149_1012 abundance)"
            if use_log1p else "A23_k149_1012 abundance"
        )
        ylabel = (
            rf"log$_{{1p}}$({row.metabolite_id} abundance)"
            if use_log1p else f"{row.metabolite_id} abundance"
        )
        ax.set_xlabel(xlabel, fontsize=9, fontweight="bold")
        ax.set_ylabel(ylabel, fontsize=9, fontweight="bold")
        ax.tick_params(labelsize=8.2)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    for ax in axes[n_met:]:
        ax.axis("off")

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles, labels, loc="upper center", ncol=len(labels),
        frameon=False, fontsize=10.5, bbox_to_anchor=(0.5, 1.015),
        handletextpad=0.4, columnspacing=1.8,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.97))

    out_dir = REPRO / "plots"
    out_dir.mkdir(parents=True, exist_ok=True)
    suffix = "_log1p" if use_log1p else ""

    result_path = out_dir / f"Fig{PANEL[comp]}_ANCOVA_contribution{suffix}_final.tsv"
    result_df.to_csv(
        result_path, sep="\t", index=False, na_rep="NA", encoding="utf-8-sig"
    )

    for ext, dpi in (("pdf", 300), ("png", 600)):
        out_path = out_dir / f"Fig{PANEL[comp]}_scatter_final_ANCOVA{suffix}.{ext}"
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    print(f"Saved ANCOVA table: {result_path}")
    print(f"Saved ANCOVA scatter plots: {out_dir}/Fig{PANEL[comp]}_scatter_ANCOVA{suffix}_final.[pdf|png]")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("comparison", choices=["AB", "CD"])
    parser.add_argument(
        "--virus", type=Path, required=True,
        help="Sample-level virus abundance TSV/CSV, matched by exact sample_id",
    )
    parser.add_argument(
        "--log1p", action="store_true",
        help="Apply log1p transformation to both virus and metabolite abundances",
    )
    args = parser.parse_args()
    plot_and_analyze(args.comparison, args.virus, use_log1p=args.log1p)


if __name__ == "__main__":
    main()
