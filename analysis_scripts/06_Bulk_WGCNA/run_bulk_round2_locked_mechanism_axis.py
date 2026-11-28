from __future__ import annotations

import math
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


ROOT = Path(__import__("os").environ.get("BIBA_PROJECT_ROOT", "."))
OUT = ROOT / "results" / "_Bulk_round2_locked_mechanism_axis"

DIRS = {
    "audit": OUT / "00_audit",
    "coverage": OUT / "01_gene_coverage",
    "score": OUT / "02_module_score",
    "trend": OUT / "03_condition_trend",
    "targets": OUT / "04_target_expression",
    "deg": OUT / "05_DEG_overlap",
    "wgcna": OUT / "06_WGCNA_overlap",
    "priority": OUT / "07_bulk_priority",
    "figure": OUT / "08_figure_candidate",
    "summary": OUT / "09_summary",
}
for d in DIRS.values():
    d.mkdir(parents=True, exist_ok=True)

GENE_SET_FILE = ROOT / "results" / "_Mechanism_axis_lock" / "05_gene_set" / "Biba_MASLD_locked_mechanism_gene_set.csv"
MATRIX_FILE = ROOT / "results" / "_bulk_GSE135251_round2_preparation" / "03_expression_matrix" / "GSE135251_log2CPM_matrix.csv"
COUNT_FILE = ROOT / "results" / "_bulk_GSE135251_round2_preparation" / "03_expression_matrix" / "GSE135251_gene_symbol_count_matrix.csv"
META_FILE = ROOT / "results" / "_bulk_GSE135251_round2_preparation" / "02_metadata" / "GSE135251_metadata_clean.csv"
ROUND2_FORMAL = ROOT / "results" / "_bulk_GSE135251_round2_formal_validation"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})

PALETTE = {
    "Control": "#7897a8",
    "NAFLD": "#c9b8a5",
    "Mild_F0_F1": "#8fa7a0",
    "Intermediate_F2": "#d3a551",
    "Advanced_F3_F4": "#b76555",
}

TIER1_ORDER = [
    "MAPK14", "MAPK8", "PIK3R1", "PTK2", "ROCK2",
    "SMAD3", "EGFR", "JAK1", "NR3C1", "NR3C2", "PDE3B", "PPARG",
    "AHR", "ALDH1A1", "EPHX1", "NFE2L2",
]


def fdr_bh(pvals):
    p = np.array([np.nan if x is None else x for x in pvals], dtype=float)
    out = np.full_like(p, np.nan)
    valid = np.where(~np.isnan(p))[0]
    if len(valid) == 0:
        return out
    pv = p[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * len(ranked) / (np.arange(len(ranked)) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.minimum(q, 1)
    out[valid[order]] = q
    return out


def savefig(fig, stem: Path):
    for ext in ("png", "pdf", "svg"):
        fig.savefig(stem.with_suffix(f".{ext}"), dpi=360 if ext == "png" else None, bbox_inches="tight", facecolor="white")


def read_matrix(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    gene_col = df.columns[0]
    df[gene_col] = df[gene_col].astype(str).str.upper()
    df = df.groupby(gene_col, as_index=True).mean(numeric_only=True)
    return df


def load_inputs():
    gene_set = pd.read_csv(GENE_SET_FILE)
    gene_set["gene"] = gene_set["gene"].astype(str).str.upper()
    expr = read_matrix(MATRIX_FILE)
    counts = read_matrix(COUNT_FILE)
    meta = pd.read_csv(META_FILE)
    meta["sample_id"] = meta["sample_id"].astype(str)
    common = [s for s in meta["sample_id"] if s in expr.columns]
    expr = expr[common]
    counts = counts[common]
    meta = meta[meta["sample_id"].isin(common)].copy()
    meta = meta.set_index("sample_id").loc[common].reset_index()
    return gene_set, expr, counts, meta


def audit_dataset(expr, counts, meta):
    rows = [{
        "dataset": "GSE135251",
        "expression_matrix": str(MATRIX_FILE),
        "metadata": str(META_FILE),
        "group_condition": "disease_group; fibrosis_group; fibrosis_stage; NAS score",
        "disease_stage": "; ".join(sorted(meta["disease_group"].dropna().astype(str).unique())),
        "fibrosis_stage": "; ".join(map(str, sorted(meta["fibrosis_stage"].dropna().astype(int).unique()))),
        "sample_number": meta.shape[0],
        "platform": "bulk RNA-seq processed counts/log2CPM",
        "gene_id_type": "gene symbol",
        "suitable_for_sample_level_analysis": True,
        "notes": "Primary external bulk dataset for locked mechanism-axis scoring; sample-level statistics only.",
    }]
    pd.DataFrame(rows).to_csv(DIRS["audit"] / "bulk_round2_dataset_audit.csv", index=False, encoding="utf-8-sig")
    md = f"""# Bulk Round 2 Dataset Audit

## GSE135251

- Matrix: `{MATRIX_FILE}`
- Metadata: `{META_FILE}`
- Samples used: {meta.shape[0]}
- Genes in log2CPM matrix: {expr.shape[0]}
- Conditions: {', '.join(sorted(meta['disease_group'].dropna().astype(str).unique()))}
- Fibrosis groups: {', '.join(sorted(meta['fibrosis_group'].dropna().astype(str).unique()))}
- Fibrosis stages: {', '.join(map(str, sorted(meta['fibrosis_stage'].dropna().astype(int).unique())))}
- Platform / data type: bulk RNA-seq processed count matrix with log2CPM normalization.
- Suitability: suitable for sample-level locked mechanism-axis scoring and fibrosis/NAS trend analysis.

No scRNA, spatial, ML, or docking analysis was run in this round.
"""
    (DIRS["audit"] / "bulk_round2_dataset_audit.md").write_text(md, encoding="utf-8")


def make_gene_sets(gene_set):
    sets = {
        "full_71_locked_axis": gene_set["gene"].tolist(),
        "Tier1": gene_set.loc[gene_set["tier"] == "Tier 1", "gene"].tolist(),
        "Tier2": gene_set.loc[gene_set["tier"] == "Tier 2", "gene"].tolist(),
        "Tier3": gene_set.loc[gene_set["tier"] == "Tier 3", "gene"].tolist(),
    }
    for cls in sorted({c for x in gene_set["mechanism_class"].dropna() for c in str(x).split(";") if c}):
        sets[f"module_{cls}"] = gene_set.loc[gene_set["mechanism_class"].astype(str).str.contains(re.escape(cls), regex=True), "gene"].tolist()
    return sets


def coverage(gene_sets, expr):
    rows = []
    detected_genes_by_set = {}
    for name, genes in gene_sets.items():
        genes = sorted(set([g.upper() for g in genes]))
        detected = sorted(set(genes) & set(expr.index))
        detected_genes_by_set[name] = detected
        rows.append({
            "dataset": "GSE135251",
            "gene_set": name,
            "input_gene_count": len(genes),
            "detected_gene_count": len(detected),
            "coverage_fraction": len(detected) / len(genes) if genes else np.nan,
            "detected_genes": ";".join(detected),
            "missing_genes": ";".join(sorted(set(genes) - set(detected))),
            "scoreable": len(detected) >= 3,
        })
    df = pd.DataFrame(rows)
    df.to_csv(DIRS["coverage"] / "bulk_locked_gene_set_coverage.csv", index=False, encoding="utf-8-sig")
    md = ["# Locked Gene Set Coverage Summary", "", "Coverage was checked against the GSE135251 gene-symbol log2CPM matrix.", ""]
    for _, r in df.iterrows():
        md.append(f"- **{r.gene_set}**: {int(r.detected_gene_count)}/{int(r.input_gene_count)} detected ({r.coverage_fraction:.1%}); scoreable={r.scoreable}.")
    (DIRS["coverage"] / "bulk_locked_gene_set_coverage_summary.md").write_text("\n".join(md), encoding="utf-8")
    return df, detected_genes_by_set


def mean_z_scores(expr, detected_sets, meta):
    z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1).replace(0, np.nan), axis=0)
    score_rows = []
    sub_rows = []
    for set_name, genes in detected_sets.items():
        if len(genes) < 3:
            continue
        score = z.loc[genes].mean(axis=0, skipna=True)
        for sample, val in score.items():
            row = {
                "sample_id": sample,
                "score_name": set_name,
                "score": val,
                "n_genes_detected": len(genes),
            }
            score_rows.append(row)
            if set_name.startswith("module_"):
                sub_rows.append(row)
    scores = pd.DataFrame(score_rows).merge(meta, on="sample_id", how="left")
    sub = pd.DataFrame(sub_rows).merge(meta, on="sample_id", how="left") if sub_rows else pd.DataFrame()
    scores.to_csv(DIRS["score"] / "bulk_locked_mechanism_module_scores.csv", index=False, encoding="utf-8-sig")
    sub.to_csv(DIRS["score"] / "bulk_locked_mechanism_submodule_scores.csv", index=False, encoding="utf-8-sig")
    return scores, sub


def compare_two_groups(df, score_col, group_col, g1, g2):
    a = df.loc[df[group_col] == g1, score_col].dropna()
    b = df.loc[df[group_col] == g2, score_col].dropna()
    if len(a) < 3 or len(b) < 3:
        return np.nan, np.nan, len(a), len(b), np.nan, np.nan
    stat = stats.mannwhitneyu(a, b, alternative="two-sided")
    effect = float(np.median(b) - np.median(a))
    return effect, float(stat.pvalue), len(a), len(b), float(np.median(a)), float(np.median(b))


def spearman_test(df, x_col, y_col):
    sub = df[[x_col, y_col]].dropna()
    if sub.shape[0] < 5 or sub[x_col].nunique() < 3:
        return np.nan, np.nan, sub.shape[0]
    rho, p = stats.spearmanr(sub[x_col], sub[y_col])
    return float(rho), float(p), sub.shape[0]


def condition_stats(scores):
    rows = []
    for score_name, df in scores.groupby("score_name"):
        effect, p, n1, n2, med1, med2 = compare_two_groups(df, "score", "fibrosis_group", "Mild_F0_F1", "Advanced_F3_F4")
        rows.append({
            "score_name": score_name,
            "analysis": "Advanced_F3_F4_vs_Mild_F0_F1",
            "effect_size": effect,
            "p_value": p,
            "n_reference": n1,
            "n_comparison": n2,
            "median_reference": med1,
            "median_comparison": med2,
            "direction": "higher_in_advanced" if pd.notna(effect) and effect > 0 else "lower_in_advanced",
        })
        effect, p, n1, n2, med1, med2 = compare_two_groups(df, "score", "disease_group", "Control", "NAFLD")
        rows.append({
            "score_name": score_name,
            "analysis": "NAFLD_vs_Control_exploratory",
            "effect_size": effect,
            "p_value": p,
            "n_reference": n1,
            "n_comparison": n2,
            "median_reference": med1,
            "median_comparison": med2,
            "direction": "higher_in_NAFLD" if pd.notna(effect) and effect > 0 else "lower_in_NAFLD",
        })
        rho, p, n = spearman_test(df, "fibrosis_stage", "score")
        rows.append({
            "score_name": score_name,
            "analysis": "fibrosis_stage_spearman",
            "effect_size": rho,
            "p_value": p,
            "n_reference": n,
            "n_comparison": n,
            "median_reference": np.nan,
            "median_comparison": np.nan,
            "direction": "positive_trend" if pd.notna(rho) and rho > 0 else "negative_trend",
        })
        rho, p, n = spearman_test(df, "nas_score", "score")
        rows.append({
            "score_name": score_name,
            "analysis": "NAS_score_spearman",
            "effect_size": rho,
            "p_value": p,
            "n_reference": n,
            "n_comparison": n,
            "median_reference": np.nan,
            "median_comparison": np.nan,
            "direction": "positive_trend" if pd.notna(rho) and rho > 0 else "negative_trend",
        })
    stats_df = pd.DataFrame(rows)
    stats_df["fdr"] = stats_df.groupby("analysis")["p_value"].transform(lambda x: fdr_bh(x.tolist()))
    overall = stats_df[~stats_df["score_name"].str.startswith("module_")].copy()
    sub = stats_df[stats_df["score_name"].str.startswith("module_")].copy()
    overall.to_csv(DIRS["trend"] / "bulk_locked_axis_condition_stats.csv", index=False, encoding="utf-8-sig")
    sub.to_csv(DIRS["trend"] / "bulk_locked_submodule_condition_stats.csv", index=False, encoding="utf-8-sig")
    return stats_df


def plot_scores(scores, stats_df):
    main_names = ["full_71_locked_axis", "Tier1", "Tier2"]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.4), sharey=False)
    for ax, name in zip(axes, main_names):
        df = scores[scores["score_name"] == name].copy()
        groups = ["Mild_F0_F1", "Intermediate_F2", "Advanced_F3_F4"]
        data = [df.loc[df["fibrosis_group"] == g, "score"].dropna() for g in groups]
        bp = ax.boxplot(data, labels=["Mild", "F2", "Advanced"], patch_artist=True, widths=0.55)
        for patch, g in zip(bp["boxes"], groups):
            patch.set_facecolor(PALETTE.get(g, "#cccccc"))
            patch.set_alpha(0.8)
        ax.set_title(name.replace("_", " "))
        ax.set_ylabel("Mean z-score" if ax is axes[0] else "")
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Locked mechanism-axis scores by fibrosis group", y=1.04, fontsize=12, fontweight="bold")
    savefig(fig, DIRS["score"] / "Fig_bulk_overall_locked_axis_score_by_group")
    plt.close(fig)

    modules = sorted([x for x in scores["score_name"].unique() if x.startswith("module_")])
    fig, axes = plt.subplots(2, 3, figsize=(12.5, 6.4))
    axes = axes.ravel()
    for ax, name in zip(axes, modules):
        df = scores[scores["score_name"] == name].copy()
        groups = ["Mild_F0_F1", "Intermediate_F2", "Advanced_F3_F4"]
        data = [df.loc[df["fibrosis_group"] == g, "score"].dropna() for g in groups]
        bp = ax.boxplot(data, labels=["Mild", "F2", "Advanced"], patch_artist=True, widths=0.55)
        for patch, g in zip(bp["boxes"], groups):
            patch.set_facecolor(PALETTE.get(g, "#cccccc"))
            patch.set_alpha(0.8)
        ax.set_title(name.replace("module_", "").replace("_", " "))
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axes[len(modules):]:
        ax.axis("off")
    fig.suptitle("Locked mechanism submodule scores by fibrosis group", y=1.02, fontsize=12, fontweight="bold")
    savefig(fig, DIRS["score"] / "Fig_bulk_5_submodule_scores_by_group")
    plt.close(fig)


def trend_figures(scores, stats_df):
    axis = scores[scores["score_name"] == "full_71_locked_axis"].copy()
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    stages = sorted(axis["fibrosis_stage"].dropna().unique())
    data = [axis.loc[axis["fibrosis_stage"] == s, "score"].dropna() for s in stages]
    bp = ax.boxplot(data, labels=[f"F{int(s)}" for s in stages], patch_artist=True)
    colors = ["#7897a8", "#8fa7a0", "#d3a551", "#c97f5d", "#b76555"]
    for patch, c in zip(bp["boxes"], colors):
        patch.set_facecolor(c)
        patch.set_alpha(0.78)
    rho_row = stats_df[(stats_df["score_name"] == "full_71_locked_axis") & (stats_df["analysis"] == "fibrosis_stage_spearman")]
    txt = ""
    if not rho_row.empty:
        txt = f"Spearman rho={rho_row.iloc[0].effect_size:.2f}, FDR={rho_row.iloc[0].fdr:.2e}"
    ax.text(0.02, 0.98, txt, transform=ax.transAxes, va="top", ha="left", fontsize=8)
    ax.set_ylabel("Locked axis score")
    ax.set_xlabel("Fibrosis stage")
    ax.set_title("Disease-progression trend of locked mechanism axis")
    ax.spines[["top", "right"]].set_visible(False)
    savefig(fig, DIRS["trend"] / "Fig_bulk_locked_axis_disease_trend")
    plt.close(fig)

    sub = stats_df[(stats_df["score_name"].str.startswith("module_")) & (stats_df["analysis"].isin(["Advanced_F3_F4_vs_Mild_F0_F1", "fibrosis_stage_spearman", "NAS_score_spearman"]))].copy()
    pivot = sub.pivot(index="score_name", columns="analysis", values="effect_size")
    fig, ax = plt.subplots(figsize=(7.8, 4.4))
    im = ax.imshow(pivot.values, cmap="RdBu_r", vmin=-max(abs(np.nanmin(pivot.values)), abs(np.nanmax(pivot.values))), vmax=max(abs(np.nanmin(pivot.values)), abs(np.nanmax(pivot.values))))
    ax.set_xticks(range(pivot.shape[1]))
    ax.set_xticklabels([c.replace("_", " ") for c in pivot.columns], rotation=25, ha="right")
    ax.set_yticks(range(pivot.shape[0]))
    ax.set_yticklabels([i.replace("module_", "").replace("_", " ") for i in pivot.index])
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            val = pivot.values[i, j]
            ax.text(j, i, "" if pd.isna(val) else f"{val:.2f}", ha="center", va="center", fontsize=8)
    fig.colorbar(im, ax=ax, fraction=0.035, pad=0.03, label="Effect / rho")
    ax.set_title("Submodule disease-progression effect matrix")
    savefig(fig, DIRS["trend"] / "Fig_bulk_submodule_disease_trend_heatmap")
    plt.close(fig)


def target_expression(expr, meta, gene_set):
    genes = [g for g in TIER1_ORDER if g in expr.index]
    tier12 = gene_set[gene_set["tier"].isin(["Tier 1", "Tier 2"])]["gene"].tolist()
    rows = []
    for g in sorted(set(tier12)):
        available = g in expr.index
        if not available:
            rows.append({"gene": g, "tier": gene_set.loc[gene_set.gene == g, "tier"].iloc[0], "available": False})
            continue
        df = pd.DataFrame({"sample_id": expr.columns, "expression": expr.loc[g].values}).merge(meta, on="sample_id", how="left")
        effect, p, n1, n2, med1, med2 = compare_two_groups(df, "expression", "fibrosis_group", "Mild_F0_F1", "Advanced_F3_F4")
        rho_f, p_f, n_f = spearman_test(df, "fibrosis_stage", "expression")
        rho_n, p_n, n_n = spearman_test(df, "nas_score", "expression")
        rows.append({
            "gene": g,
            "tier": gene_set.loc[gene_set.gene == g, "tier"].iloc[0],
            "available": True,
            "median_mild": med1,
            "median_advanced": med2,
            "advanced_minus_mild_log2CPM": effect,
            "advanced_vs_mild_p": p,
            "fibrosis_stage_spearman_rho": rho_f,
            "fibrosis_stage_p": p_f,
            "NAS_score_spearman_rho": rho_n,
            "NAS_score_p": p_n,
            "direction": "higher_in_advanced" if pd.notna(effect) and effect > 0 else "lower_in_advanced",
        })
    df = pd.DataFrame(rows)
    for col in ["advanced_vs_mild_p", "fibrosis_stage_p", "NAS_score_p"]:
        if col in df.columns:
            df[col.replace("_p", "_fdr")] = fdr_bh(df[col].tolist())
    def classify(r):
        if not r.get("available", False):
            return "not detected"
        pos = 0
        if pd.notna(r.get("advanced_minus_mild_log2CPM")) and r["advanced_minus_mild_log2CPM"] > 0 and r.get("advanced_vs_mild_fdr", 1) < 0.05:
            pos += 1
        if pd.notna(r.get("fibrosis_stage_spearman_rho")) and r["fibrosis_stage_spearman_rho"] > 0 and r.get("fibrosis_stage_fdr", 1) < 0.05:
            pos += 1
        if pd.notna(r.get("NAS_score_spearman_rho")) and r["NAS_score_spearman_rho"] > 0 and r.get("NAS_score_fdr", 1) < 0.05:
            pos += 1
        if pos >= 2:
            return "strong bulk support"
        if pos == 1:
            return "moderate/trend bulk support"
        return "not supported or opposite direction"
    df["bulk_support_class"] = df.apply(classify, axis=1)
    df[df["tier"] == "Tier 1"].to_csv(DIRS["targets"] / "bulk_Tier1_target_expression_stats.csv", index=False, encoding="utf-8-sig")
    df.to_csv(DIRS["targets"] / "bulk_Tier1_Tier2_expression_trend.csv", index=False, encoding="utf-8-sig")
    priority = df[df["tier"] == "Tier 1"].copy()
    priority["bulk_priority_score"] = priority["bulk_support_class"].map({"strong bulk support": 3, "moderate/trend bulk support": 2, "not supported or opposite direction": 0, "not detected": 0}).fillna(0)
    priority.to_csv(DIRS["targets"] / "bulk_Tier1_target_priority_bulk_support.csv", index=False, encoding="utf-8-sig")
    return df, priority


def plot_targets(expr, meta, target_df):
    genes = [g for g in TIER1_ORDER if g in expr.index]
    means = []
    groups = ["Mild_F0_F1", "Intermediate_F2", "Advanced_F3_F4"]
    for g in genes:
        vals = []
        for gr in groups:
            samples = meta.loc[meta["fibrosis_group"] == gr, "sample_id"].tolist()
            vals.append(expr.loc[g, samples].median())
        means.append(vals)
    mat = np.array(means)
    mat_z = (mat - np.nanmean(mat, axis=1, keepdims=True)) / np.nanstd(mat, axis=1, keepdims=True)
    fig, ax = plt.subplots(figsize=(5.2, 6.4))
    im = ax.imshow(mat_z, cmap="RdBu_r", vmin=-1.5, vmax=1.5)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(["Mild", "F2", "Advanced"])
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Row z-score")
    ax.set_title("Tier 1 target expression across fibrosis groups")
    savefig(fig, DIRS["targets"] / "Fig_bulk_Tier1_target_expression_heatmap")
    plt.close(fig)

    plotdf = target_df[target_df["tier"] == "Tier 1"].copy()
    plotdf["gene"] = pd.Categorical(plotdf["gene"], categories=TIER1_ORDER, ordered=True)
    plotdf = plotdf.sort_values("gene")
    fig, ax = plt.subplots(figsize=(7.5, 5.2))
    colors = plotdf["bulk_support_class"].map({"strong bulk support": "#b76555", "moderate/trend bulk support": "#d3a551", "not supported or opposite direction": "#c8c8c8", "not detected": "#eeeeee"}).fillna("#eeeeee")
    ax.scatter(plotdf["advanced_minus_mild_log2CPM"], plotdf["gene"].astype(str), s=110, c=colors, edgecolor="#555555", linewidth=0.5)
    ax.axvline(0, color="#999999", lw=0.8)
    ax.set_xlabel("Advanced minus mild median log2CPM")
    ax.set_ylabel("")
    ax.set_title("Tier 1 target expression direction in GSE135251")
    ax.spines[["top", "right"]].set_visible(False)
    savefig(fig, DIRS["targets"] / "Fig_bulk_Tier1_target_expression_dotplot")
    plt.close(fig)


def compute_deg(expr, meta, gene_set):
    mild = meta.loc[meta["fibrosis_group"] == "Mild_F0_F1", "sample_id"].tolist()
    adv = meta.loc[meta["fibrosis_group"] == "Advanced_F3_F4", "sample_id"].tolist()
    rows = []
    for g in expr.index:
        a = expr.loc[g, mild].dropna()
        b = expr.loc[g, adv].dropna()
        if len(a) < 3 or len(b) < 3:
            continue
        try:
            p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
        except Exception:
            p = np.nan
        rows.append({"gene": g, "advanced_minus_mild_log2CPM": float(np.median(b) - np.median(a)), "p_value": p})
    deg = pd.DataFrame(rows)
    deg["fdr"] = fdr_bh(deg["p_value"].tolist())
    deg["significant_DEG"] = (deg["fdr"] < 0.05) & (deg["advanced_minus_mild_log2CPM"].abs() >= 0.25)
    deg_genes = set(deg.loc[deg["significant_DEG"], "gene"])
    gene_set = gene_set.copy()
    rows = []
    groups = {"full_71_locked_axis": gene_set["gene"].tolist()}
    groups.update({tier: gene_set.loc[gene_set["tier"] == tier, "gene"].tolist() for tier in ["Tier 1", "Tier 2", "Tier 3"]})
    for cls in sorted({c for x in gene_set["mechanism_class"].dropna() for c in str(x).split(";") if c}):
        groups[f"module_{cls}"] = gene_set.loc[gene_set["mechanism_class"].astype(str).str.contains(re.escape(cls), regex=True), "gene"].tolist()
    for name, genes in groups.items():
        genes = set(genes)
        detected = genes & set(deg["gene"])
        hit = detected & deg_genes
        rows.append({
            "gene_set": name,
            "input_genes": len(genes),
            "detected_genes": len(detected),
            "DEG_overlap_count": len(hit),
            "DEG_overlap_fraction_detected": len(hit) / len(detected) if detected else np.nan,
            "up_in_advanced_count": int((deg.set_index("gene").loc[list(hit), "advanced_minus_mild_log2CPM"] > 0).sum()) if hit else 0,
            "overlap_genes": ";".join(sorted(hit)),
        })
    ov = pd.DataFrame(rows)
    ov.to_csv(DIRS["deg"] / "bulk_DEG_locked_gene_set_overlap.csv", index=False, encoding="utf-8-sig")
    md = ["# Bulk DEG Locked Gene Set Overlap Summary", "", "DEG was computed from GSE135251 log2CPM as an exploratory Advanced_F3_F4 vs Mild_F0_F1 sample-level comparison using Wilcoxon statistics. This is used for overlap support, not as a replacement for a full DESeq2 model.", ""]
    for _, r in ov.iterrows():
        md.append(f"- **{r.gene_set}**: {int(r.DEG_overlap_count)}/{int(r.detected_genes)} detected genes overlap DEG; up in advanced={int(r.up_in_advanced_count)}.")
    (DIRS["deg"] / "bulk_DEG_locked_gene_set_overlap_summary.md").write_text("\n".join(md), encoding="utf-8")
    return deg, ov


def plot_deg(deg, ov, gene_set):
    fig, ax = plt.subplots(figsize=(8, 4.5))
    plot = ov.sort_values("DEG_overlap_count", ascending=True)
    ax.barh(plot["gene_set"].str.replace("module_", "").str.replace("_", " "), plot["DEG_overlap_count"], color="#b76555")
    ax.set_xlabel("DEG overlap count")
    ax.set_title("Locked gene set overlap with GSE135251 Advanced-vs-Mild DEG")
    ax.spines[["top", "right"]].set_visible(False)
    savefig(fig, DIRS["deg"] / "Fig_bulk_DEG_locked_gene_overlap_barplot")
    plt.close(fig)

    tier1 = set(gene_set.loc[gene_set["tier"] == "Tier 1", "gene"])
    deg["is_tier1"] = deg["gene"].isin(tier1)
    fig, ax = plt.subplots(figsize=(6.4, 5.0))
    ax.scatter(deg["advanced_minus_mild_log2CPM"], -np.log10(deg["p_value"].clip(lower=1e-300)), s=4, c="#d5d5d5", alpha=0.55)
    t = deg[deg["is_tier1"]]
    ax.scatter(t["advanced_minus_mild_log2CPM"], -np.log10(t["p_value"].clip(lower=1e-300)), s=35, c="#b76555", edgecolor="#333333", linewidth=0.4)
    for _, r in t.iterrows():
        ax.text(r["advanced_minus_mild_log2CPM"], -np.log10(max(r["p_value"], 1e-300)) + 0.08, r["gene"], fontsize=6.6, ha="center")
    ax.axvline(0, color="#888888", lw=0.7)
    ax.set_xlabel("Advanced minus mild median log2CPM")
    ax.set_ylabel("-log10 P")
    ax.set_title("Tier 1 targets in GSE135251 Advanced-vs-Mild comparison")
    ax.spines[["top", "right"]].set_visible(False)
    savefig(fig, DIRS["deg"] / "Fig_bulk_DEG_Tier1_volcano_label")
    plt.close(fig)


def wgcna_overlap():
    files = list((ROOT / "results").rglob("*WGCNA*")) + list((ROOT / "results").rglob("*wgcna*"))
    rows = []
    for f in files:
        if f.is_file():
            rows.append({"file_path": str(f), "size_bytes": f.stat().st_size, "usable_for_overlap": False, "notes": "WGCNA-like file found; no standard module gene table was used automatically."})
    if not rows:
        rows.append({"file_path": "", "size_bytes": 0, "usable_for_overlap": False, "notes": "No existing bulk WGCNA module gene table found; WGCNA not forced in this round."})
    pd.DataFrame(rows).to_csv(DIRS["wgcna"] / "bulk_WGCNA_locked_gene_set_overlap.csv", index=False, encoding="utf-8-sig")
    md = "# Bulk WGCNA Locked Gene Set Overlap Summary\n\nNo existing usable bulk WGCNA module-gene table was identified for automatic overlap. WGCNA was not newly constructed because this round is restricted to mechanism-axis scoring and target prioritization.\n"
    (DIRS["wgcna"] / "bulk_WGCNA_locked_gene_set_overlap_summary.md").write_text(md, encoding="utf-8")


def priority_table(gene_set, target_df, deg, ov):
    spatial = gene_set[["gene", "tier", "is_Biba_predicted_target", "mechanism_class", "scRNA_support", "spatial_support", "docking_candidate"]].copy()
    stats_df = target_df[["gene", "available", "advanced_minus_mild_log2CPM", "advanced_vs_mild_fdr", "fibrosis_stage_spearman_rho", "fibrosis_stage_fdr", "NAS_score_spearman_rho", "NAS_score_fdr", "bulk_support_class"]].copy()
    deg_small = deg[["gene", "advanced_minus_mild_log2CPM", "fdr", "significant_DEG"]].rename(columns={"advanced_minus_mild_log2CPM": "DEG_advanced_minus_mild", "fdr": "DEG_fdr"})
    out = spatial.merge(stats_df, on="gene", how="left").merge(deg_small, on="gene", how="left")
    def score(r):
        s = 0
        if r["tier"] == "Tier 1": s += 3
        elif r["tier"] == "Tier 2": s += 1
        if str(r.get("scRNA_support", "")).lower().find("within-state") >= 0: s += 1
        if str(r.get("spatial_support", "")).lower().find("strong") >= 0: s += 2
        if r.get("bulk_support_class") == "strong bulk support": s += 3
        elif r.get("bulk_support_class") == "moderate/trend bulk support": s += 2
        if bool(r.get("significant_DEG")) and pd.notna(r.get("DEG_advanced_minus_mild")) and r["DEG_advanced_minus_mild"] > 0: s += 1
        return s
    out["bulk_integrated_priority_score"] = out.apply(score, axis=1)
    def loc(r):
        bulk_class = str(r.get("bulk_support_class", ""))
        if r["tier"] == "Tier 1" and bulk_class in ["strong bulk support", "moderate/trend bulk support"]:
            return "bulk-supported Tier1 candidate"
        if r["tier"] == "Tier 1" and r["bulk_integrated_priority_score"] >= 6:
            return "multi-omics candidate; bulk support limited"
        if r["tier"] in ["Tier 1", "Tier 2"] and r["bulk_integrated_priority_score"] >= 3:
            return "supplement / backup candidate"
        return "mechanism signature only"
    out["recommended_use"] = out.apply(loc, axis=1)
    out.sort_values(["bulk_integrated_priority_score", "tier"], ascending=[False, True]).to_csv(DIRS["priority"] / "bulk_locked_target_priority_table.csv", index=False, encoding="utf-8-sig")
    out[out["tier"] == "Tier 1"].sort_values("bulk_integrated_priority_score", ascending=False).to_csv(DIRS["priority"] / "bulk_Tier1_target_priority_for_ML_docking.csv", index=False, encoding="utf-8-sig")
    return out


def plot_priority(priority):
    top = priority[priority["tier"].isin(["Tier 1", "Tier 2"])].sort_values("bulk_integrated_priority_score", ascending=False).head(18).copy()
    cols = ["is_Biba_predicted_target", "scRNA_support", "spatial_support", "bulk_support_class", "significant_DEG", "docking_candidate"]
    mat = []
    for _, r in top.iterrows():
        mat.append([
            1 if bool(r["is_Biba_predicted_target"]) else 0,
            1 if "within-state" in str(r["scRNA_support"]) else 0,
            2 if "Strong" in str(r["spatial_support"]) else (1 if str(r["spatial_support"]).strip() else 0),
            2 if r["bulk_support_class"] == "strong bulk support" else (1 if r["bulk_support_class"] == "moderate/trend bulk support" else 0),
            1 if bool(r["significant_DEG"]) else 0,
            1 if "yes" in str(r["docking_candidate"]) else 0,
        ])
    fig, ax = plt.subplots(figsize=(7.4, 5.4))
    im = ax.imshow(np.array(mat), cmap=plt.matplotlib.colors.ListedColormap(["#eeeeee", "#d3a551", "#b76555"]), vmin=0, vmax=2)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(["Biba\ntarget", "scRNA", "spatial", "bulk\ntrend", "DEG", "docking\nprecheck"], rotation=0, ha="center")
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels(top["gene"])
    ax.set_title("Bulk-informed target priority matrix (top candidates)")
    savefig(fig, DIRS["priority"] / "Fig_bulk_target_priority_matrix")
    plt.close(fig)


def figure_candidate():
    def crop_whitespace(img):
        from PIL import ImageChops
        bg = Image.new(img.mode, img.size, (255, 255, 255))
        diff = ImageChops.difference(img, bg).convert("L")
        bbox = diff.point(lambda p: 255 if p > 8 else 0).getbbox()
        if not bbox:
            return img
        pad = 14
        left = max(bbox[0] - pad, 0)
        top = max(bbox[1] - pad, 0)
        right = min(bbox[2] + pad, img.size[0])
        bottom = min(bbox[3] + pad, img.size[1])
        return img.crop((left, top, right, bottom))

    sources = [
        DIRS["score"] / "Fig_bulk_overall_locked_axis_score_by_group.png",
        DIRS["score"] / "Fig_bulk_5_submodule_scores_by_group.png",
        DIRS["targets"] / "Fig_bulk_Tier1_target_expression_heatmap.png",
        DIRS["deg"] / "Fig_bulk_DEG_locked_gene_overlap_barplot.png",
        DIRS["priority"] / "Fig_bulk_target_priority_matrix.png",
    ]
    from PIL import Image
    imgs = [crop_whitespace(Image.open(p).convert("RGB")) for p in sources if p.exists()]
    fig = plt.figure(figsize=(13.8, 11.0), facecolor="white")
    gs = fig.add_gridspec(3, 4, height_ratios=[1.0, 1.05, 1.25], left=0.035, right=0.985, top=0.93, bottom=0.055, wspace=0.20, hspace=0.32)
    axes = [
        fig.add_subplot(gs[0, 0:2]),
        fig.add_subplot(gs[0, 2:4]),
        fig.add_subplot(gs[1, 0:2]),
        fig.add_subplot(gs[1, 2:4]),
        fig.add_subplot(gs[2, 0:4]),
    ]
    labels = [
        "A. Locked axis score",
        "B. Five submodules",
        "C. Tier 1 target expression",
        "D. DEG overlap",
        "E. Target priority matrix",
    ]
    for ax, img, lab in zip(axes, imgs, labels):
        ax.imshow(img)
        ax.axis("off")
        ax.text(0.0, 1.02, lab, transform=ax.transAxes, ha="left", va="bottom", fontsize=11, fontweight="bold")
    fig.suptitle("Figure 6 bulk support candidate: locked mechanism axis", fontsize=14, fontweight="bold", y=0.985)
    fig.text(0.035, 0.018, "Bulk transcriptomic support only; not ML, docking, or experiment-backed evidence.", fontsize=9, color="#555555")
    savefig(fig, DIRS["figure"] / "Figure6_bulk_locked_mechanism_support_candidate")
    plt.close(fig)


def summaries(gene_set, cov, scores, stats_df, target_priority, ov):
    # trend summary
    full = stats_df[stats_df["score_name"] == "full_71_locked_axis"]
    sub = stats_df[stats_df["score_name"].str.startswith("module_")]
    best_sub = sub[sub["analysis"] == "fibrosis_stage_spearman"].sort_values("effect_size", ascending=False).head(3)
    trend_md = ["# Bulk Locked Axis Trend Summary", ""]
    for _, r in full.iterrows():
        trend_md.append(f"- {r.analysis}: effect/rho={r.effect_size:.3f}, p={r.p_value:.2e}, FDR={r.fdr:.2e}, direction={r.direction}.")
    trend_md += ["", "Top fibrosis-stage submodule trends:"]
    for _, r in best_sub.iterrows():
        trend_md.append(f"- {r.score_name.replace('module_','')}: rho={r.effect_size:.3f}, FDR={r.fdr:.2e}.")
    (DIRS["trend"] / "bulk_locked_axis_trend_summary.md").write_text("\n".join(trend_md), encoding="utf-8")

    tier1_supported = target_priority[(target_priority["tier"] == "Tier 1") & (target_priority["bulk_support_class"].isin(["strong bulk support", "moderate/trend bulk support"]))]
    summary = f"""# Bulk Round 2 Locked Mechanism Axis Summary

## 1. Is bulk suitable for this mechanism-axis support analysis?

Yes. GSE135251 provides a usable human liver bulk RNA-seq matrix with sample-level metadata, fibrosis stage, fibrosis group, NAS score, and disease group. It is suitable for external transcriptomic support of the locked mechanism axis.

## 2. Coverage of the 71-gene set

The locked gene set contains {len(gene_set)} genes. In GSE135251, the full set coverage is {int(cov.loc[cov.gene_set == 'full_71_locked_axis', 'detected_gene_count'].iloc[0])}/{int(cov.loc[cov.gene_set == 'full_71_locked_axis', 'input_gene_count'].iloc[0])}. Tier 1 coverage is {int(cov.loc[cov.gene_set == 'Tier1', 'detected_gene_count'].iloc[0])}/{int(cov.loc[cov.gene_set == 'Tier1', 'input_gene_count'].iloc[0])}; Tier 2 coverage is {int(cov.loc[cov.gene_set == 'Tier2', 'detected_gene_count'].iloc[0])}/{int(cov.loc[cov.gene_set == 'Tier2', 'input_gene_count'].iloc[0])}.

## 3. Is the overall locked-axis score associated with disease/fibrosis staging?

{format_full_axis_result(full)}

## 4. Which submodules are most stable?

The strongest positive fibrosis-stage trends are: {', '.join(best_sub['score_name'].str.replace('module_', '').str.replace('_', ' ').tolist())}.

## 5. Which Tier 1 genes obtain bulk support?

Tier 1 genes with bulk support or trend support: {', '.join(tier1_supported['gene'].tolist()) if not tier1_supported.empty else 'none under the current positive-direction criteria'}.

## 6. DEG/WGCNA support

DEG overlap was evaluated using a sample-level GSE135251 Advanced_F3_F4 vs Mild_F0_F1 Wilcoxon screen on log2CPM values. The full locked gene set overlaps {int(ov.loc[ov.gene_set == 'full_71_locked_axis', 'DEG_overlap_count'].iloc[0])} DEG genes. No existing usable bulk WGCNA module-gene table was identified, so WGCNA was not newly constructed in this round.

## 7. Should the project enter ML now?

Not yet. Although this round provides useful external transcriptomic support, ML should wait until feature count, endpoint consistency, independent validation design, and leakage control are explicitly locked.

## 8. If not ML, why?

The current result is mechanism-axis support and candidate prioritization. ML would require a separate design decision: fixed endpoint, compact features, training/validation split, and ideally an independent dataset.

## 9. Which targets can move toward downstream docking candidate review?

Only Tier 1 genes with Biba predicted-target status, bulk support/trend, and source-checked compound-target pairs should be considered. This round provides target bulk support, not compound-target binding evidence.

## 10. Link to Figure 2 and Figure 3

Figure 2 provides hepatocyte clean-state localization and within-state target support. Figure 3 provides spatial hotspot/niche and mechanism co-localization support. This bulk round adds external transcriptomic support for the locked mechanism axis and helps prioritize targets for Figure 6.

## Safe interpretation

Use: bulk transcriptomic support, external transcriptomic support, mechanism-axis consistency, candidate target prioritization.

Avoid: target validation, mechanism confirmation, treatment-effect claims, causal claims, or direct drug-action claims.
"""
    (DIRS["summary"] / "Bulk_round2_locked_mechanism_axis_summary.md").write_text(summary, encoding="utf-8")


def format_full_axis_result(full):
    bits = []
    for _, r in full.iterrows():
        bits.append(f"{r.analysis}: effect/rho={r.effect_size:.3f}, FDR={r.fdr:.2e}, direction={r.direction}")
    return "; ".join(bits) + "."


def main():
    gene_set, expr, counts, meta = load_inputs()
    audit_dataset(expr, counts, meta)
    gene_sets = make_gene_sets(gene_set)
    cov, detected_sets = coverage(gene_sets, expr)
    scores, sub = mean_z_scores(expr, detected_sets, meta)
    stats_df = condition_stats(scores)
    plot_scores(scores, stats_df)
    trend_figures(scores, stats_df)
    target_df, target_priority = target_expression(expr, meta, gene_set)
    plot_targets(expr, meta, target_df)
    deg, ov = compute_deg(expr, meta, gene_set)
    plot_deg(deg, ov, gene_set)
    wgcna_overlap()
    priority = priority_table(gene_set, target_df, deg, ov)
    plot_priority(priority)
    figure_candidate()
    summaries(gene_set, cov, scores, stats_df, priority, ov)
    print(f"Bulk round2 locked mechanism-axis complete: {OUT}")


if __name__ == "__main__":
    main()
