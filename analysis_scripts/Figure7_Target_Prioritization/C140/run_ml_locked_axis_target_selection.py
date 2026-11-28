from pathlib import Path
import os
import warnings
import json

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.linear_model import LogisticRegression, LogisticRegressionCV
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC, LinearSVC
from sklearn.feature_selection import RFECV
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import (
    roc_curve, auc, confusion_matrix, accuracy_score,
    recall_score
)


warnings.filterwarnings("ignore")

ROOT = Path(os.environ.get("BIBA_PROJECT_ROOT", "."))
OUT = ROOT / "results/_ML_locked_axis_target_selection"

DIRS = {
    "audit": OUT / "00_audit",
    "feature": OUT / "01_feature_matrix",
    "lasso": OUT / "02_LASSO",
    "rf": OUT / "03_RF",
    "svm": OUT / "04_SVM_RFE",
    "perf": OUT / "05_model_performance",
    "final": OUT / "06_final_core_targets",
    "figure": OUT / "07_figure_candidate",
    "summary": OUT / "08_summary",
}
for d in DIRS.values():
    d.mkdir(parents=True, exist_ok=True)

MATRIX_FILE = ROOT / "results/_bulk_GSE135251_round2_preparation/03_expression_matrix/GSE135251_log2CPM_matrix.csv"
META_FILE = ROOT / "results/_bulk_GSE135251_round2_preparation/02_metadata/GSE135251_metadata_clean.csv"
BULK_AUDIT_FILE = ROOT / "results/_Bulk_round2_locked_mechanism_axis/00_audit/bulk_round2_dataset_audit.csv"
BULK_STATS_FILE = ROOT / "results/_Bulk_round2_locked_mechanism_axis/04_target_expression/bulk_Tier1_target_expression_stats.csv"
MULTIOMICS_FILE = ROOT / "results/_Multiomics_locked_axis_consistency/05_priority/multiomics_Tier1_priority_for_ML_docking.csv"
GENESET_FILE = ROOT / "results/_Mechanism_axis_lock/05_gene_set/Biba_MASLD_locked_mechanism_gene_set.csv"

CANDIDATE_GENES = [
    "MAPK14", "NR3C1", "AHR", "ALDH1A1", "EGFR", "JAK1", "PPARG", "PTK2",
    "ROCK2", "SMAD3", "PIK3R1", "NFE2L2", "NR3C2", "PDE3B", "EPHX1", "MAPK8"
]

COLORS = {
    "brick": "#b96d5d",
    "ochre": "#d6a35d",
    "blue": "#6f8fa8",
    "grey": "#d9d9d6",
    "dark": "#333333",
    "green": "#8ea47b",
}


def savefig(fig, base, w=7, h=5):
    fig.set_size_inches(w, h)
    for ext in ["png", "pdf", "svg"]:
        fig.savefig(f"{base}.{ext}", dpi=320 if ext == "png" else None, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def clean_axis(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="both", labelsize=8, width=0.5)
    for s in ax.spines.values():
        s.set_linewidth(0.5)


def read_matrix():
    expr = pd.read_csv(MATRIX_FILE)
    first = expr.columns[0]
    expr = expr.rename(columns={first: "gene"})
    expr["gene"] = expr["gene"].astype(str).str.upper()
    expr = expr.drop_duplicates("gene").set_index("gene")
    expr.columns = expr.columns.astype(str)
    return expr


def choose_endpoint(md):
    md = md.copy()
    md["endpoint"] = np.nan
    md.loc[md["fibrosis_group"].eq("Mild_F0_F1"), "endpoint"] = "Mild_F0_F1"
    md.loc[md["fibrosis_group"].eq("Advanced_F3_F4"), "endpoint"] = "Advanced_F3_F4"
    used = md[md["endpoint"].notna()].copy()
    used["y"] = used["endpoint"].map({"Mild_F0_F1": 0, "Advanced_F3_F4": 1}).astype(int)
    return used


def specificity_score(y_true, y_pred):
    cm = confusion_matrix(y_true, y_pred, labels=[0, 1])
    tn, fp, fn, tp = cm.ravel()
    return tn / (tn + fp) if (tn + fp) else np.nan


def metrics_from_scores(y, pred, prob):
    fpr, tpr, _ = roc_curve(y, prob)
    cm = confusion_matrix(y, pred, labels=[0, 1])
    return {
        "AUC": auc(fpr, tpr),
        "accuracy": accuracy_score(y, pred),
        "sensitivity": recall_score(y, pred, pos_label=1),
        "specificity": specificity_score(y, pred),
        "confusion_matrix": cm,
        "fpr": fpr,
        "tpr": tpr,
    }


def main():
    expr = read_matrix()
    md = pd.read_csv(META_FILE)
    md["sample_id"] = md["sample_id"].astype(str)
    used = choose_endpoint(md)

    available = [g for g in CANDIDATE_GENES if g in expr.index]
    missing = [g for g in CANDIDATE_GENES if g not in expr.index]
    sample_cols = [s for s in used["sample_id"] if s in expr.columns]
    used = used[used["sample_id"].isin(sample_cols)].copy()

    X_raw = expr.loc[available, used["sample_id"]].T
    X_raw.index.name = "sample_id"
    scaler = StandardScaler()
    X = pd.DataFrame(scaler.fit_transform(X_raw), index=X_raw.index, columns=X_raw.columns)
    y = used.set_index("sample_id").loc[X.index, "y"].astype(int)

    # Task 1: audit
    audit_rows = []
    for g in CANDIDATE_GENES:
        vals = expr.loc[g, sample_cols] if g in expr.index else pd.Series(dtype=float)
        audit_rows.append({
            "dataset": "GSE135251",
            "endpoint": "Advanced_F3_F4 vs Mild_F0_F1",
            "total_samples_in_metadata": len(md),
            "samples_used_for_endpoint": len(used),
            "mild_samples": int((y == 0).sum()),
            "advanced_samples": int((y == 1).sum()),
            "disease_group_available": "disease_group" in md.columns,
            "fibrosis_group_available": "fibrosis_group" in md.columns,
            "fibrosis_stage_available": "fibrosis_stage" in md.columns,
            "NAS_score_available": "nas_score" in md.columns,
            "can_do_Mild_vs_Advanced": True,
            "can_do_F0F1_vs_F2F3F4": True,
            "can_do_NAFLD_NASH_progression": "limited; NAFLD spectrum without separate NASH endpoint",
            "gene": g,
            "gene_detected_in_bulk": g in available,
            "median_log2CPM_endpoint_samples": float(np.nanmedian(vals)) if len(vals) else np.nan,
        })
    pd.DataFrame(audit_rows).to_csv(DIRS["audit"] / "ML_input_audit.csv", index=False)

    audit_md = [
        "# ML input audit",
        "",
        "- Dataset used: GSE135251 external bulk RNA-seq log2CPM matrix.",
        "- Endpoint selected: Advanced_F3_F4 vs Mild_F0_F1.",
        f"- Samples used: {len(used)} total; Mild_F0_F1 n={(y == 0).sum()}, Advanced_F3_F4 n={(y == 1).sum()}.",
        f"- Candidate genes detected: {len(available)}/{len(CANDIDATE_GENES)}.",
        f"- Missing candidate genes: {', '.join(missing) if missing else 'none'}.",
        "- Rationale: this endpoint best matches the locked mechanism-axis bulk round2 fibrosis-focused evidence.",
        "- Interpretation boundary: this is exploratory ML-assisted target prioritization, not a clinical prediction model.",
    ]
    (DIRS["audit"] / "ML_input_audit.md").write_text("\n".join(audit_md), encoding="utf-8")

    # Task 3: feature matrix
    feat = X.copy()
    feat.insert(0, "endpoint_label", y.map({0: "Mild_F0_F1", 1: "Advanced_F3_F4"}))
    feat.insert(0, "sample_id", feat.index)
    feat.to_csv(DIRS["feature"] / "ML_Tier1_expression_matrix.csv", index=False)
    used.to_csv(DIRS["feature"] / "ML_sample_metadata_used.csv", index=False)

    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

    # Task 4: LASSO logistic regression
    Cs = np.logspace(-3, 2, 60)
    lasso_cv = LogisticRegressionCV(
        Cs=Cs, cv=cv, penalty="l1", solver="liblinear", scoring="roc_auc",
        max_iter=5000, class_weight="balanced", random_state=42, refit=True
    )
    lasso_cv.fit(X, y)
    lasso_coef = pd.Series(lasso_cv.coef_[0], index=X.columns)
    lasso_selected = lasso_coef[lasso_coef.abs() > 1e-8].sort_values(key=np.abs, ascending=False)
    lasso_df = pd.DataFrame({
        "gene": lasso_coef.index,
        "coefficient": lasso_coef.values,
        "abs_coefficient": np.abs(lasso_coef.values),
        "selected_by_LASSO": lasso_coef.abs().values > 1e-8,
        "best_C": float(lasso_cv.C_[0]),
    }).sort_values("abs_coefficient", ascending=False)
    lasso_df.to_csv(DIRS["lasso"] / "LASSO_selected_genes.csv", index=False)

    mean_scores = lasso_cv.scores_[1].mean(axis=0)
    sd_scores = lasso_cv.scores_[1].std(axis=0)
    fig, ax = plt.subplots()
    ax.errorbar(np.log10(Cs), mean_scores, yerr=sd_scores, color=COLORS["brick"], marker="o", ms=3, lw=1)
    ax.axvline(np.log10(lasso_cv.C_[0]), color=COLORS["dark"], ls="--", lw=0.8)
    ax.set_xlabel("log10(C)")
    ax.set_ylabel("Cross-validated AUC")
    ax.set_title("LASSO logistic regression CV")
    clean_axis(ax)
    savefig(fig, DIRS["lasso"] / "Fig_LASSO_cv_curve", 5.3, 4)

    coef_path = []
    for c in Cs:
        m = LogisticRegression(penalty="l1", solver="liblinear", C=c, class_weight="balanced", max_iter=5000, random_state=42)
        m.fit(X, y)
        for gene, coef in zip(X.columns, m.coef_[0]):
            coef_path.append({"C": c, "log10C": np.log10(c), "gene": gene, "coefficient": coef})
    coef_path = pd.DataFrame(coef_path)
    fig, ax = plt.subplots()
    for gene, d in coef_path.groupby("gene"):
        ax.plot(d["log10C"], d["coefficient"], lw=0.8, alpha=0.8)
    ax.axvline(np.log10(lasso_cv.C_[0]), color=COLORS["dark"], ls="--", lw=0.8)
    ax.set_xlabel("log10(C)")
    ax.set_ylabel("Coefficient")
    ax.set_title("LASSO coefficient path")
    clean_axis(ax)
    savefig(fig, DIRS["lasso"] / "Fig_LASSO_coefficient_path", 5.6, 4.2)

    plot_lasso = lasso_df[lasso_df["selected_by_LASSO"]].copy()
    if plot_lasso.empty:
        plot_lasso = lasso_df.head(8).copy()
    fig, ax = plt.subplots()
    plot_lasso = plot_lasso.sort_values("coefficient")
    ax.barh(plot_lasso["gene"], plot_lasso["coefficient"], color=[COLORS["brick"] if v > 0 else COLORS["blue"] for v in plot_lasso["coefficient"]])
    ax.axvline(0, color="#444444", lw=0.6)
    ax.set_xlabel("LASSO coefficient")
    ax.set_title("LASSO selected genes")
    clean_axis(ax)
    savefig(fig, DIRS["lasso"] / "Fig_LASSO_selected_gene_coefficients", 5.8, 4.5)

    # Task 5: Random forest
    rf = RandomForestClassifier(
        n_estimators=800, random_state=42, class_weight="balanced_subsample",
        oob_score=True, max_features="sqrt", min_samples_leaf=3
    )
    rf.fit(X, y)
    rf_imp = pd.DataFrame({"gene": X.columns, "importance": rf.feature_importances_}).sort_values("importance", ascending=False)
    rf_imp["rank"] = np.arange(1, len(rf_imp) + 1)
    rf_imp.to_csv(DIRS["rf"] / "RF_feature_importance.csv", index=False)
    fig, ax = plt.subplots()
    top_rf = rf_imp.head(12).sort_values("importance")
    ax.barh(top_rf["gene"], top_rf["importance"], color=COLORS["ochre"])
    ax.set_xlabel("Feature importance")
    ax.set_title("Random forest feature importance")
    clean_axis(ax)
    savefig(fig, DIRS["rf"] / "Fig_RF_feature_importance", 5.8, 4.5)

    n_list = [25, 50, 100, 200, 400, 800]
    err_rows = []
    for n in n_list:
        rfi = RandomForestClassifier(
            n_estimators=n, random_state=42, class_weight="balanced_subsample",
            oob_score=True, max_features="sqrt", min_samples_leaf=3
        )
        rfi.fit(X, y)
        err_rows.append({"n_estimators": n, "oob_error": 1 - rfi.oob_score_})
    err_df = pd.DataFrame(err_rows)
    fig, ax = plt.subplots()
    ax.plot(err_df["n_estimators"], err_df["oob_error"], marker="o", color=COLORS["green"], lw=1)
    ax.set_xlabel("Number of trees")
    ax.set_ylabel("OOB error")
    ax.set_title("Random forest error curve")
    clean_axis(ax)
    savefig(fig, DIRS["rf"] / "Fig_RF_error_curve", 5.2, 3.8)

    # Task 6: SVM-RFE
    svm_selected = []
    svm_rank = pd.DataFrame()
    svm_perf_rows = []
    try:
        svc_linear = LinearSVC(C=0.1, class_weight="balanced", max_iter=10000, dual=False, random_state=42)
        rfecv = RFECV(estimator=svc_linear, step=1, cv=cv, scoring="roc_auc", min_features_to_select=3)
        rfecv.fit(X, y)
        svm_rank = pd.DataFrame({
            "gene": X.columns,
            "RFE_rank": rfecv.ranking_,
            "selected_by_SVM_RFE": rfecv.support_,
        }).sort_values(["RFE_rank", "gene"])
        svm_selected = svm_rank.loc[svm_rank["selected_by_SVM_RFE"], "gene"].tolist()
        svm_rank.to_csv(DIRS["svm"] / "SVM_RFE_selected_genes.csv", index=False)
        scores = rfecv.cv_results_.get("mean_test_score", [])
        fig, ax = plt.subplots()
        ax.plot(np.arange(rfecv.min_features_to_select, rfecv.min_features_to_select + len(scores)), scores, marker="o", color=COLORS["blue"], lw=1)
        ax.axvline(rfecv.n_features_, color=COLORS["dark"], ls="--", lw=0.8)
        ax.set_xlabel("Number of selected features")
        ax.set_ylabel("Cross-validated AUC")
        ax.set_title("SVM-RFE performance")
        clean_axis(ax)
        savefig(fig, DIRS["svm"] / "Fig_SVM_RFE_performance", 5.3, 4)
    except Exception as e:
        pd.DataFrame([{"status": "not_run", "reason": str(e)}]).to_csv(DIRS["svm"] / "SVM_RFE_selected_genes.csv", index=False)
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "SVM-RFE not available", ha="center", va="center")
        ax.axis("off")
        savefig(fig, DIRS["svm"] / "Fig_SVM_RFE_performance", 4, 2.5)

    # Task 7: performance by cross-validation
    models = {
        "LASSO": LogisticRegression(penalty="l1", solver="liblinear", C=float(lasso_cv.C_[0]), class_weight="balanced", max_iter=5000, random_state=42),
        "RF": RandomForestClassifier(n_estimators=500, random_state=43, class_weight="balanced_subsample", max_features="sqrt", min_samples_leaf=3),
        "SVM_RFE": SVC(kernel="linear", C=0.1, class_weight="balanced", probability=True, random_state=44)
    }
    perf_rows = []
    roc_data = {}
    cm_data = {}
    for name, model in models.items():
        if name == "SVM_RFE" and len(svm_selected) >= 2:
            X_use = X[svm_selected]
        else:
            X_use = X
        pred = cross_val_predict(model, X_use, y, cv=cv, method="predict")
        try:
            prob = cross_val_predict(model, X_use, y, cv=cv, method="predict_proba")[:, 1]
        except Exception:
            score = cross_val_predict(model, X_use, y, cv=cv, method="decision_function")
            prob = (score - score.min()) / (score.max() - score.min() + 1e-12)
        m = metrics_from_scores(y, pred, prob)
        perf_rows.append({
            "model": name,
            "n_features": X_use.shape[1],
            "AUC": m["AUC"],
            "sensitivity": m["sensitivity"],
            "specificity": m["specificity"],
            "accuracy": m["accuracy"],
            "confusion_matrix_TN_FP_FN_TP": json.dumps(m["confusion_matrix"].ravel().tolist()),
            "interpretation": "exploratory ML-assisted prioritization only"
        })
        roc_data[name] = (m["fpr"], m["tpr"], m["AUC"])
        cm_data[name] = m["confusion_matrix"]
    perf = pd.DataFrame(perf_rows)
    perf.to_csv(DIRS["perf"] / "ML_model_performance_summary.csv", index=False)

    fig, ax = plt.subplots()
    for name, (fpr, tpr, a) in roc_data.items():
        ax.plot(fpr, tpr, lw=1.2, label=f"{name} AUC={a:.2f}")
    ax.plot([0, 1], [0, 1], ls="--", lw=0.7, color="#999999")
    ax.set_xlabel("False positive rate")
    ax.set_ylabel("True positive rate")
    ax.set_title("Exploratory ML ROC comparison")
    ax.legend(frameon=False, fontsize=8)
    clean_axis(ax)
    savefig(fig, DIRS["perf"] / "Fig_ML_ROC_comparison", 5.4, 4.2)

    fig, axes = plt.subplots(1, len(cm_data), figsize=(3.2 * len(cm_data), 3.1))
    if len(cm_data) == 1:
        axes = [axes]
    for ax, (name, cm) in zip(axes, cm_data.items()):
        im = ax.imshow(cm, cmap=LinearSegmentedColormap.from_list("cm", ["#f5f5f2", COLORS["brick"]]))
        for i in range(2):
            for j in range(2):
                ax.text(j, i, str(cm[i, j]), ha="center", va="center", fontsize=10, color="#222222")
        ax.set_xticks([0, 1], ["Mild", "Adv"], fontsize=8)
        ax.set_yticks([0, 1], ["Mild", "Adv"], fontsize=8)
        ax.set_title(name, fontsize=9)
        ax.set_xlabel("Predicted")
        ax.set_ylabel("Observed")
    savefig(fig, DIRS["perf"] / "Fig_ML_confusion_matrix", 8.5, 3.2)

    # Task 8: final target intersections
    bulk = pd.read_csv(BULK_STATS_FILE)
    bulk["gene"] = bulk["gene"].astype(str).str.upper()
    multi = pd.read_csv(MULTIOMICS_FILE)
    multi["gene"] = multi["gene"].astype(str).str.upper()

    final = pd.DataFrame({"gene": available})
    final = final.merge(lasso_df[["gene", "coefficient", "abs_coefficient", "selected_by_LASSO"]], on="gene", how="left")
    final = final.merge(rf_imp[["gene", "importance", "rank"]].rename(columns={"importance": "RF_importance", "rank": "RF_rank"}), on="gene", how="left")
    if not svm_rank.empty and "gene" in svm_rank.columns:
        final = final.merge(svm_rank, on="gene", how="left")
    else:
        final["selected_by_SVM_RFE"] = False
        final["RFE_rank"] = np.nan
    final = final.merge(bulk, on="gene", how="left", suffixes=("", "_bulk"))
    keep_multi = [c for c in [
        "gene", "tier", "is_Biba_predicted_target", "mechanism_class", "bulk_support_class",
        "significant_DEG", "bulk_integrated_priority_score", "scRNA_support_class",
        "spatial_context_support", "multiomics_priority_score", "final_candidate_class"
    ] if c in multi.columns]
    final = final.merge(multi[keep_multi], on="gene", how="left", suffixes=("", "_multiomics"))
    rf_top_cut = min(5, len(final))
    final["selected_by_RF_top5"] = final["RF_rank"] <= rf_top_cut
    final["ML_vote_count"] = final[["selected_by_LASSO", "selected_by_RF_top5", "selected_by_SVM_RFE"]].fillna(False).astype(bool).sum(axis=1)
    final["target_bulk_support"] = final.get("bulk_support_class", final.get("bulk_support_class_multiomics", "")).fillna("")
    final["Biba_predicted_target"] = final.get("is_Biba_predicted_target", False).fillna(False)
    final["priority_score"] = (
        final["ML_vote_count"] * 2
        + final.get("multiomics_priority_score", 0).fillna(0) / 2
        + final["target_bulk_support"].astype(str).str.contains("moderate|strong", case=False, na=False).astype(int)
        + final["Biba_predicted_target"].astype(bool).astype(int)
    )
    final["recommended_location"] = np.where(final["priority_score"] >= final["priority_score"].quantile(0.75), "main Figure 6 candidate", "supplement / supporting table")
    final = final.sort_values(["priority_score", "ML_vote_count", "RF_importance"], ascending=False)
    final.to_csv(DIRS["final"] / "ML_final_core_target_table.csv", index=False)

    top_final = final.head(5).copy()
    (DIRS["final"] / "ML_final_core_targets_for_docking.txt").write_text(
        "\n".join(top_final["gene"].tolist()) + "\n\nNote: candidate genes only; compound-target pair source checking is still required before docking.\n",
        encoding="utf-8"
    )

    inter = final[["gene", "selected_by_LASSO", "selected_by_RF_top5", "selected_by_SVM_RFE"]].copy()
    inter_long = inter.melt(id_vars="gene", var_name="method", value_name="selected")
    inter_long["selected"] = inter_long["selected"].fillna(False).astype(bool)
    fig, ax = plt.subplots()
    mat = inter.set_index("gene").astype(float)
    mat = mat.loc[final["gene"]]
    ax.imshow(mat.values, aspect="auto", cmap=LinearSegmentedColormap.from_list("sel", ["#eeeeee", COLORS["brick"]]), vmin=0, vmax=1)
    ax.set_xticks(range(mat.shape[1]), ["LASSO", "RF top5", "SVM-RFE"], rotation=30, ha="right", fontsize=8)
    ax.set_yticks(range(mat.shape[0]), mat.index, fontsize=8)
    ax.set_title("ML target-selection intersection", fontsize=10, fontweight="bold")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            ax.text(j, i, "●" if mat.values[i, j] else "", ha="center", va="center", fontsize=8)
    savefig(fig, DIRS["final"] / "Fig_ML_core_target_intersection", 4.8, 5.6)

    priority_cols = ["ML_vote_count", "priority_score", "RF_importance", "abs_coefficient"]
    pm = final.set_index("gene")[priority_cols].copy()
    pm = pm.apply(lambda x: (x - x.min()) / (x.max() - x.min() + 1e-12), axis=0)
    fig, ax = plt.subplots()
    im = ax.imshow(pm.values, aspect="auto", cmap=LinearSegmentedColormap.from_list("prio", ["#f5f5f2", "#d6a35d", "#b96d5d"]))
    ax.set_xticks(range(pm.shape[1]), ["ML votes", "Priority", "RF", "LASSO"], rotation=35, ha="right", fontsize=8)
    ax.set_yticks(range(pm.shape[0]), pm.index, fontsize=8)
    ax.set_title("Final core target priority matrix", fontsize=10, fontweight="bold")
    fig.colorbar(im, ax=ax, shrink=0.75, label="Scaled score")
    savefig(fig, DIRS["final"] / "Fig_final_core_target_priority_matrix", 5.2, 5.8)

    # Task 9: Figure 6 candidate
    fig = plt.figure(figsize=(12, 8.2))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.05, 1, 1.1], height_ratios=[1, 1.1], wspace=0.45, hspace=0.55)
    axA = fig.add_subplot(gs[0, 0])
    axA.axis("off")
    steps = ["Tier1\nmulti-omics\ncandidates", "Bulk\nexpression\nmatrix", "Exploratory\nML selection", "Core target\nrefinement"]
    for i, s in enumerate(steps):
        axA.text(0.5, 0.88 - i * 0.23, s, ha="center", va="center", fontsize=9,
                 bbox=dict(boxstyle="round,pad=0.3", fc="#f5f5f2", ec="#999999", lw=0.6))
        if i < len(steps) - 1:
            axA.annotate("", xy=(0.5, 0.77 - i * 0.23), xytext=(0.5, 0.69 - i * 0.23),
                         arrowprops=dict(arrowstyle="->", lw=0.8, color="#555555"))
    axA.set_title("A  ML-assisted workflow", loc="left", fontsize=10, fontweight="bold")

    axB = fig.add_subplot(gs[0, 1])
    plot_l = plot_lasso.sort_values("coefficient")
    axB.barh(plot_l["gene"], plot_l["coefficient"], color=[COLORS["brick"] if v > 0 else COLORS["blue"] for v in plot_l["coefficient"]])
    axB.axvline(0, color="#444444", lw=0.6)
    axB.set_title("B  LASSO selected genes", loc="left", fontsize=10, fontweight="bold")
    axB.set_xlabel("Coefficient", fontsize=8)
    clean_axis(axB)

    axC = fig.add_subplot(gs[0, 2])
    trf = top_rf.sort_values("importance")
    axC.barh(trf["gene"], trf["importance"], color=COLORS["ochre"])
    axC.set_title("C  RF importance", loc="left", fontsize=10, fontweight="bold")
    axC.set_xlabel("Importance", fontsize=8)
    clean_axis(axC)

    axD = fig.add_subplot(gs[1, 0])
    for name, (fpr, tpr, a) in roc_data.items():
        axD.plot(fpr, tpr, lw=1.1, label=f"{name} {a:.2f}")
    axD.plot([0, 1], [0, 1], ls="--", color="#999999", lw=0.7)
    axD.set_title("D  ROC comparison", loc="left", fontsize=10, fontweight="bold")
    axD.set_xlabel("FPR", fontsize=8)
    axD.set_ylabel("TPR", fontsize=8)
    axD.legend(frameon=False, fontsize=7)
    clean_axis(axD)

    axE = fig.add_subplot(gs[1, 1])
    top_pm = pm.head(10)
    im = axE.imshow(top_pm.values, aspect="auto", cmap=LinearSegmentedColormap.from_list("p2", ["#f5f5f2", "#d6a35d", "#b96d5d"]))
    axE.set_xticks(range(top_pm.shape[1]), ["Votes", "Priority", "RF", "LASSO"], rotation=35, ha="right", fontsize=7)
    axE.set_yticks(range(top_pm.shape[0]), top_pm.index, fontsize=7)
    axE.set_title("E  Target priority matrix", loc="left", fontsize=10, fontweight="bold")

    axF = fig.add_subplot(gs[1, 2])
    axF.axis("off")
    axF.set_title("F  Final core targets", loc="left", fontsize=10, fontweight="bold")
    for i, (_, row) in enumerate(top_final.iterrows()):
        axF.text(0.02, 0.9 - i * 0.15, f"{i+1}. {row['gene']}", fontsize=10, fontweight="bold", color=COLORS["dark"])
        axF.text(0.34, 0.9 - i * 0.15, f"ML votes {int(row['ML_vote_count'])}; priority {row['priority_score']:.1f}", fontsize=8, color="#555555")
    axF.text(0.02, 0.08, "Exploratory ML-assisted prioritization; not a clinical model.", fontsize=8, color="#666666")
    savefig(fig, DIRS["figure"] / "Figure6_ML_core_target_selection_candidate", 12, 8.2)

    # Task 10 summary
    lasso_list = lasso_selected.index.tolist()
    rf_list = rf_imp.head(5)["gene"].tolist()
    summary = [
        "# ML locked-axis target selection summary",
        "",
        "## Scope",
        "This run performs bulk-based exploratory ML-assisted target prioritization using the locked Biba-MASLD mechanism axis candidates. It does not re-run scRNA, spatial analysis, docking, or laboratory planning.",
        "",
        "## Endpoint",
        "- Endpoint used: Advanced_F3_F4 vs Mild_F0_F1 in GSE135251.",
        f"- Sample size: {len(used)} total; Mild_F0_F1 n={(y == 0).sum()}, Advanced_F3_F4 n={(y == 1).sum()}.",
        "- Endpoint rationale: fibrosis severity is the most stable round2 bulk endpoint and best matches the locked stress-inflammatory lipid remodeling axis.",
        "",
        "## Model outputs",
        f"- LASSO selected genes: {', '.join(lasso_list) if lasso_list else 'none at selected penalty'}.",
        f"- Random forest top genes: {', '.join(rf_list)}.",
        f"- SVM-RFE selected genes: {', '.join(svm_selected) if svm_selected else 'not available or no stable subset'}.",
        "",
        "## Final Top 3-5 genes",
        f"- Final prioritized targets: {', '.join(top_final['gene'].tolist())}.",
        "",
        "## Interpretation",
        "- The result supports candidate target refinement, not clinical deployment.",
        "- Candidate genes can move to docking consideration only after compound-target pair source checking.",
        "- Candidate genes can be proposed for future wet-lab follow-up as prioritized candidates, not as settled disease drivers.",
        "",
        "## Wording boundaries",
        "- Use: ML-assisted target prioritization; exploratory classifier; candidate target refinement; docking candidates; wet-lab follow-up candidates.",
        "- Avoid wording implying clinical readiness, treatment-level proof, or a one-direction mechanistic chain.",
        "",
        "## Output files",
        "- 00_audit/ML_input_audit.csv",
        "- 01_feature_matrix/ML_Tier1_expression_matrix.csv",
        "- 02_LASSO/LASSO_selected_genes.csv",
        "- 03_RF/RF_feature_importance.csv",
        "- 04_SVM_RFE/SVM_RFE_selected_genes.csv",
        "- 05_model_performance/ML_model_performance_summary.csv",
        "- 06_final_core_targets/ML_final_core_target_table.csv",
        "- 07_figure_candidate/Figure6_ML_core_target_selection_candidate.png/pdf/svg",
    ]
    (DIRS["summary"] / "ML_locked_axis_target_selection_summary.md").write_text("\n".join(summary), encoding="utf-8")


if __name__ == "__main__":
    main()
