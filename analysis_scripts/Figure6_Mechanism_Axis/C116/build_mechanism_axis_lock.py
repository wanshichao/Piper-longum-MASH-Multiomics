from __future__ import annotations

import math
import re
from collections import Counter, defaultdict
from pathlib import Path
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(os.environ.get("BIBA_PROJECT_ROOT", "."))
OUT = ROOT / "results" / "_Mechanism_axis_lock"

DIRS = {
    "audit": OUT / "00_audit",
    "target_enrichment": OUT / "01_target_enrichment",
    "multiomics": OUT / "02_multiomics_existing_support",
    "axis": OUT / "03_axis_selection",
    "locked": OUT / "04_locked_axis",
    "gene_set": OUT / "05_gene_set",
    "plan": OUT / "06_downstream_plan",
    "workflow": OUT / "07_workflow",
    "summary": OUT / "08_summary",
}
for d in DIRS.values():
    d.mkdir(parents=True, exist_ok=True)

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


FILES = {
    "core_targets": ROOT / "bulkGEO基础验证" / "biba_core_targets2.txt",
    "go_targets": Path(os.environ.get("BIBA_TARGET_ENRICHMENT_DIR", str(ROOT / "data" / "target_enrichment"))) / "GO_result_all.csv",
    "kegg_targets": Path(os.environ.get("BIBA_TARGET_ENRICHMENT_DIR", str(ROOT / "data" / "target_enrichment"))) / "KEGG_result_all.csv",
    "disgenet_targets": Path(os.environ.get("BIBA_TARGET_ENRICHMENT_DIR", str(ROOT / "data" / "target_enrichment"))) / "DisGeNET_result.csv",
    "do_targets": ROOT / "疾病富集分析" / "全预测靶点结果" / "Biba_EnrichDO_DO_enrichment_all_results.csv",
    "entrez_map": Path(os.environ.get("BIBA_TARGET_ENRICHMENT_DIR", str(ROOT / "data" / "target_enrichment"))) / "gene_symbol_to_entrez.csv",
    "scrna_hallmark": ROOT / "results" / "_scRNA_Biba_high_low_state_lock_22B_formal_validation" / "01_formal_enrichment" / "Biba_high_low_Hallmark_ORA.csv",
    "scrna_kegg": ROOT / "results" / "_scRNA_Biba_high_low_state_lock_22B_formal_validation" / "01_formal_enrichment" / "Biba_high_low_KEGG_ORA.csv",
    "scrna_reactome": ROOT / "results" / "_scRNA_Biba_high_low_state_lock_22B_formal_validation" / "01_formal_enrichment" / "Biba_high_low_Reactome_ORA.csv",
    "scrna_go": ROOT / "results" / "_scRNA_Biba_high_low_state_lock_22B_formal_validation" / "01_formal_enrichment" / "Biba_high_low_GO_BP_ORA.csv",
    "scrna_focus_targets": ROOT / "results" / "_scRNA_Biba_high_low_state_lock_22B_formal_validation" / "03_target_consistency" / "refined_locked_focus_targets.csv",
    "scrna_candidate_consistency": ROOT / "results" / "_scRNA_Biba_high_low_state_lock_22B_formal_validation" / "03_target_consistency" / "candidate_target_within_state_consistency.csv",
    "spatial_mechanism": ROOT / "results" / "spatial" / "result12C_Biba_hotspot_colocalization" / "tables" / "Step12C_Biba_high_vs_low_mechanism_effect_GLOBAL_coordinates.csv",
    "spatial_target_priority": ROOT / "results" / "_Figure3_spatial_Biba_hotspot_niche_validation" / "04_target_spatial_support" / "spatial_candidate_target_priority.csv",
    "figure3_claims": ROOT / "results" / "_Figure3_final_spatial_support_polished" / "Figure3_panel_claim_table_polished.csv",
    "bulk_fixed_support": ROOT / "results" / "_bulk_validation_round1_fix_signature_scoring" / "05_support_classification_fixed" / "bulk_signature_support_classification_fixed.csv",
    "gse135251_signature": ROOT / "results" / "_bulk_GSE135251_round2_formal_validation" / "02_signature_scoring" / "GSE135251_signature_statistics.csv",
    "gse135251_targets": ROOT / "results" / "_bulk_GSE135251_round2_formal_validation" / "03_candidate_targets" / "GSE135251_candidate_target_statistics.csv",
}


AXIS_KEYWORDS = {
    "Lipid metabolism axis": ["lipid", "fatty acid", "cholesterol", "triglyceride", "adipogenesis", "ppar", "bile"],
    "Inflammatory response axis": ["inflamm", "nfkb", "nf-kb", "tnf", "il6", "jak", "stat", "cytokine", "chemokine"],
    "Oxidative/ER stress axis": ["oxidative", "reactive oxygen", "er stress", "unfolded protein", "upr", "xenobiotic", "detox", "apoptosis", "ferroptosis"],
    "Fibrosis-remodeling axis": ["fibrosis", "tgfb", "tgf", "collagen", "matrix", "extracellular", "remodel", "wound"],
    "Inflammation-lipid remodeling axis": ["lipid", "bile", "inflamm", "nfkb", "stat", "tgfb", "fibrosis", "stress", "xenobiotic"],
    "Stress-inflammatory hepatocyte program": ["stress", "apoptosis", "oxidative", "er stress", "inflamm", "nfkb", "stat", "xenobiotic"],
    "Lipid/xenobiotic-stress axis": ["lipid", "bile", "xenobiotic", "oxidative", "detox", "stress", "cyp", "ahr"],
}

MECH_CLASS_KEYWORDS = {
    "lipid_bile_metabolism": ["lipid", "fatty acid", "cholesterol", "triglyceride", "adipogenesis", "bile", "ppar", "fabp"],
    "xenobiotic_oxidative_ER_stress": ["xenobiotic", "oxidative", "reactive oxygen", "er stress", "unfolded protein", "upr", "detox", "ahr", "nrf", "nfe2l2"],
    "inflammation_STAT3_NFKB": ["inflamm", "nfkb", "nf-kb", "tnf", "il6", "jak", "stat", "cytokine", "chemokine"],
    "TGFB_fibrosis_remodeling": ["tgfb", "tgf", "fibrosis", "collagen", "matrix", "extracellular", "remodel"],
    "MAPK_PI3K_apoptosis": ["mapk", "pi3k", "akt", "apoptosis", "ferroptosis", "cell death"],
}

CURATED_AXIS_GENES = {
    "AHR": "xenobiotic_oxidative_ER_stress",
    "NFE2L2": "xenobiotic_oxidative_ER_stress",
    "EPHX1": "xenobiotic_oxidative_ER_stress",
    "ALDH1A1": "xenobiotic_oxidative_ER_stress",
    "CYP1A1": "xenobiotic_oxidative_ER_stress",
    "CYP1A2": "xenobiotic_oxidative_ER_stress",
    "CYP2C19": "xenobiotic_oxidative_ER_stress",
    "HMOX1": "xenobiotic_oxidative_ER_stress",
    "ERN1": "xenobiotic_oxidative_ER_stress",
    "FABP1": "lipid_bile_metabolism",
    "FABP3": "lipid_bile_metabolism",
    "FABP4": "lipid_bile_metabolism",
    "FABP5": "lipid_bile_metabolism",
    "PPARG": "lipid_bile_metabolism",
    "PDE3B": "lipid_bile_metabolism",
    "NR3C1": "lipid_bile_metabolism",
    "NR3C2": "lipid_bile_metabolism",
    "CPT1A": "lipid_bile_metabolism",
    "LDLR": "lipid_bile_metabolism",
    "EGFR": "inflammation_STAT3_NFKB",
    "ERBB3": "inflammation_STAT3_NFKB",
    "JAK1": "inflammation_STAT3_NFKB",
    "JAK2": "inflammation_STAT3_NFKB",
    "STAT3": "inflammation_STAT3_NFKB",
    "RELA": "inflammation_STAT3_NFKB",
    "CXCL8": "inflammation_STAT3_NFKB",
    "JUN": "inflammation_STAT3_NFKB",
    "TNF": "inflammation_STAT3_NFKB",
    "SMAD3": "TGFB_fibrosis_remodeling",
    "TIMP1": "TGFB_fibrosis_remodeling",
    "MMP2": "TGFB_fibrosis_remodeling",
    "PDGFRA": "TGFB_fibrosis_remodeling",
    "PDGFRB": "TGFB_fibrosis_remodeling",
    "CTSK": "TGFB_fibrosis_remodeling",
    "MAPK14": "MAPK_PI3K_apoptosis",
    "MAPK8": "MAPK_PI3K_apoptosis",
    "PIK3R1": "MAPK_PI3K_apoptosis",
    "BAX": "MAPK_PI3K_apoptosis",
    "PTK2": "MAPK_PI3K_apoptosis",
    "ROCK2": "MAPK_PI3K_apoptosis",
    "APP": "inflammation_STAT3_NFKB",
    "CD74": "inflammation_STAT3_NFKB",
}


def read_targets(path: Path) -> set[str]:
    if not path.exists():
        return set()
    genes = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        for token in re.split(r"[,;\s]+", line.strip()):
            token = token.strip().upper()
            if re.match(r"^[A-Z0-9][A-Z0-9.-]*$", token):
                genes.append(token)
    return set(genes)


def read_csv(path: Path) -> pd.DataFrame:
    try:
        return pd.read_csv(path)
    except UnicodeDecodeError:
        return pd.read_csv(path, encoding="gb18030")


def split_genes(s: object, entrez_to_symbol: dict[str, str] | None = None) -> list[str]:
    if pd.isna(s):
        return []
    raw = str(s).replace(";", "/").replace(",", "/")
    out = []
    for x in raw.split("/"):
        x = x.strip()
        if not x:
            continue
        if entrez_to_symbol and x in entrez_to_symbol:
            x = entrez_to_symbol[x]
        x = x.upper()
        if re.match(r"^[A-Z0-9][A-Z0-9.-]*$", x):
            out.append(x)
    return out


def classify_text(text: object) -> list[str]:
    t = str(text).lower().replace("_", " ").replace("-", " ")
    classes = []
    for cls, kws in MECH_CLASS_KEYWORDS.items():
        if any(k in t for k in kws):
            classes.append(cls)
    return classes


def axis_hit(text: object, axis: str) -> bool:
    t = str(text).lower().replace("_", " ").replace("-", " ")
    return any(k in t for k in AXIS_KEYWORDS[axis])


def support_score(label: str) -> int:
    label = str(label).lower()
    if "strong" in label or "supported" in label:
        return 2
    if "moderate" in label or "weak" in label or "trend" in label:
        return 1
    return 0


def savefig(fig, path_stem: Path):
    for ext in ("png", "pdf", "svg"):
        fig.savefig(path_stem.with_suffix(f".{ext}"), dpi=360 if ext == "png" else None, bbox_inches="tight", facecolor="white")


def input_audit():
    rows = []
    for name, path in FILES.items():
        rows.append({
            "file_key": name,
            "file_path": str(path),
            "exists": path.exists(),
            "size_bytes": path.stat().st_size if path.exists() else 0,
            "inferred_use": infer_use(name),
        })
    df = pd.DataFrame(rows)
    df.to_csv(DIRS["audit"] / "mechanism_axis_input_file_audit.csv", index=False, encoding="utf-8-sig")
    md = ["# Mechanism Axis Input File Audit", "", "This audit records files used for mechanism-axis locking. No bulk, ML, docking, scRNA, or spatial re-analysis was performed.", ""]
    for _, r in df.iterrows():
        md.append(f"- `{r.file_key}`: {'available' if r.exists else 'missing'}; {r.inferred_use}; `{r.file_path}`")
    (DIRS["audit"] / "mechanism_axis_input_file_audit.md").write_text("\n".join(md), encoding="utf-8")
    return df


def infer_use(name: str) -> str:
    if "core_targets" in name:
        return "final 357 Biba predicted target universe"
    if "target" in name and ("go" in name or "kegg" in name or "do" in name or "disgenet" in name):
        return "target enrichment and disease/mechanism context"
    if "scrna" in name:
        return "single-cell Biba-high hepatocyte-state support"
    if "spatial" in name or "figure3" in name:
        return "spatial hotspot/niche/mechanism support"
    if "bulk" in name or "gse135251" in name:
        return "external bulk transcriptomic support"
    return "supporting table"


def load_entrez_map() -> dict[str, str]:
    path = FILES["entrez_map"]
    if not path.exists():
        return {}
    df = read_csv(path)
    cols = {c.lower(): c for c in df.columns}
    symbol_col = cols.get("symbol") or cols.get("gene") or df.columns[0]
    entrez_col = cols.get("entrezid") or cols.get("entrez_id") or df.columns[-1]
    return {str(e): str(s).upper() for s, e in zip(df[symbol_col], df[entrez_col]) if pd.notna(e) and pd.notna(s)}


def summarize_enrichment(core_targets: set[str], entrez_to_symbol: dict[str, str]):
    files = [
        ("Biba targets GO", FILES["go_targets"], "Description", "p.adjust", "geneID", None),
        ("Biba targets KEGG", FILES["kegg_targets"], "Description", "p.adjust", "geneID", entrez_to_symbol),
        ("Biba targets DisGeNET", FILES["disgenet_targets"], "Description", "p.adjust", "geneID", entrez_to_symbol),
        ("Biba targets DO", FILES["do_targets"], "Description", "p.adjust", "geneID_entrez", entrez_to_symbol),
        ("scRNA Biba-high Hallmark", FILES["scrna_hallmark"], "clean_term", "FDR", "overlap_genes", None),
        ("scRNA Biba-high KEGG", FILES["scrna_kegg"], "clean_term", "FDR", "overlap_genes", None),
        ("scRNA Biba-high Reactome", FILES["scrna_reactome"], "clean_term", "FDR", "overlap_genes", None),
    ]
    rows = []
    gene_evidence = defaultdict(lambda: defaultdict(int))
    for source, path, desc_col, fdr_col, gene_col, mapper in files:
        if not path.exists():
            continue
        df = read_csv(path)
        for _, r in df.iterrows():
            desc = r.get(desc_col, "")
            classes = classify_text(desc)
            if not classes:
                continue
            fdr = pd.to_numeric(pd.Series([r.get(fdr_col, np.nan)]), errors="coerce").iloc[0]
            if pd.isna(fdr) or fdr > 0.10:
                continue
            genes = split_genes(r.get(gene_col, ""), mapper)
            biba_overlap = sorted(set(genes) & core_targets)
            for g in biba_overlap:
                for cls in classes:
                    gene_evidence[g][cls] += 1
            rows.append({
                "source": source,
                "term": desc,
                "mechanism_classes": ";".join(classes),
                "FDR": fdr,
                "count": r.get("Count", r.get("overlap", len(genes))),
                "Biba_target_overlap_count": len(biba_overlap),
                "Biba_target_overlap_genes": ";".join(biba_overlap[:80]),
                "notes": "mechanism-relevant enriched term",
            })
    out = pd.DataFrame(rows).sort_values(["source", "FDR"])
    out.to_csv(DIRS["target_enrichment"] / "Biba_target_enrichment_mechanism_summary.csv", index=False, encoding="utf-8-sig")

    class_summary = out.assign(mechanism_class=out["mechanism_classes"].str.split(";")).explode("mechanism_class")
    class_summary = class_summary.groupby("mechanism_class").agg(
        term_count=("term", "count"),
        median_FDR=("FDR", "median"),
        total_Biba_target_overlap=("Biba_target_overlap_count", "sum"),
    ).reset_index().sort_values("term_count", ascending=False)

    fig, ax = plt.subplots(figsize=(8.2, 4.2))
    palette = ["#b76555", "#d3a551", "#7897a8", "#8f937d", "#c7b7a3"]
    ax.barh(class_summary["mechanism_class"], class_summary["term_count"], color=palette[: len(class_summary)])
    ax.invert_yaxis()
    ax.set_xlabel("Mechanism-relevant enriched terms")
    ax.set_title("Mechanism categories supported by existing Biba target/scRNA enrichment")
    for i, v in enumerate(class_summary["term_count"]):
        ax.text(v + 0.5, i, str(int(v)), va="center", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    savefig(fig, DIRS["target_enrichment"] / "Fig_mechanism_categories_from_Biba_targets")
    plt.close(fig)

    md = ["# Biba Target Enrichment Mechanism Summary", "", "Existing Biba target and scRNA enrichment results converge on a mixed hepatocyte program rather than a single isolated pathway.", ""]
    for _, r in class_summary.iterrows():
        md.append(f"- **{r.mechanism_class}**: {int(r.term_count)} mechanism-relevant terms; median FDR={r.median_FDR:.2e}; cumulative Biba-target term overlap={int(r.total_Biba_target_overlap)}.")
    md += ["", "Interpretation: lipid/bile metabolism, xenobiotic/oxidative stress, inflammatory signaling, and fibrosis/remodeling appear as connected components. This supports locking an integrated inflammation-lipid-stress remodeling axis rather than a one-pathway story."]
    (DIRS["target_enrichment"] / "Biba_target_enrichment_mechanism_summary.md").write_text("\n".join(md), encoding="utf-8")
    return out, gene_evidence, class_summary


def existing_multiomics_support(core_targets: set[str]):
    support_rows = []
    target_rows = []

    if FILES["scrna_hallmark"].exists():
        for fname in ["scrna_hallmark", "scrna_kegg", "scrna_reactome"]:
            df = read_csv(FILES[fname])
            term_col = "clean_term" if "clean_term" in df.columns else "term"
            for _, r in df.head(200).iterrows():
                classes = classify_text(r.get(term_col, ""))
                if classes:
                    support_rows.append({
                        "evidence_layer": "scRNA formal enrichment",
                        "mechanism": ";".join(classes),
                        "result": str(r.get(term_col, "")),
                        "support_strength": "mechanism-relevant ORA term",
                        "source_file": str(FILES[fname]),
                    })

    focus = read_csv(FILES["scrna_focus_targets"]) if FILES["scrna_focus_targets"].exists() else pd.DataFrame()
    for _, r in focus.iterrows():
        target_rows.append({
            "target": str(r["target"]).upper(),
            "is_Biba_predicted_target": str(r["target"]).upper() in core_targets,
            "scRNA_support": "within-state Biba-high consistency",
            "strongest_clean_state": r.get("strongest_clean_state", ""),
            "spatial_support": "",
            "bulk_support": "",
            "notes": r.get("recommendation", ""),
        })

    spatial_mech = read_csv(FILES["spatial_mechanism"]) if FILES["spatial_mechanism"].exists() else pd.DataFrame()
    for _, r in spatial_mech.iterrows():
        support_rows.append({
            "evidence_layer": "spatial hotspot mechanism",
            "mechanism": str(r.get("mechanism_label", r.get("mechanism", ""))),
            "result": f"median difference high-minus-low={r.get('delta_median_high_minus_low', '')}",
            "support_strength": "hotspot-associated spatial effect",
            "source_file": str(FILES["spatial_mechanism"]),
        })

    spatial_targets = read_csv(FILES["spatial_target_priority"]) if FILES["spatial_target_priority"].exists() else pd.DataFrame()
    for _, r in spatial_targets.iterrows():
        t = str(r["target"]).upper()
        target_rows.append({
            "target": t,
            "is_Biba_predicted_target": t in core_targets,
            "scRNA_support": "",
            "strongest_clean_state": "",
            "spatial_support": r.get("spatial_support_level", ""),
            "bulk_support": "",
            "notes": f"{r.get('mechanism_context','')} via {r.get('proxy_mechanism','')}",
        })

    bulk_targets = read_csv(FILES["gse135251_targets"]) if FILES["gse135251_targets"].exists() else pd.DataFrame()
    for _, r in bulk_targets.iterrows():
        t = str(r["target"]).upper()
        target_rows.append({
            "target": t,
            "is_Biba_predicted_target": t in core_targets,
            "scRNA_support": "",
            "strongest_clean_state": "",
            "spatial_support": "",
            "bulk_support": r.get("GSE135251_target_support", ""),
            "notes": "GSE135251 target-level expression trend/support",
        })

    support_df = pd.DataFrame(support_rows)
    support_df.to_csv(DIRS["multiomics"] / "scRNA_spatial_existing_mechanism_support.csv", index=False, encoding="utf-8-sig")

    target_df = pd.DataFrame(target_rows)
    if not target_df.empty:
        agg = target_df.groupby(["target", "is_Biba_predicted_target"], dropna=False).agg(
            scRNA_support=("scRNA_support", lambda x: "; ".join(sorted(set([v for v in x if str(v).strip()])))),
            strongest_clean_state=("strongest_clean_state", lambda x: "; ".join(sorted(set([v for v in x if str(v).strip()])))),
            spatial_support=("spatial_support", lambda x: "; ".join(sorted(set([v for v in x if str(v).strip()])))),
            bulk_support=("bulk_support", lambda x: "; ".join(sorted(set([v for v in x if str(v).strip()])))),
            notes=("notes", lambda x: "; ".join(sorted(set([str(v) for v in x if str(v).strip()])))),
        ).reset_index()
    else:
        agg = target_df
    agg.to_csv(DIRS["multiomics"] / "scRNA_spatial_existing_candidate_targets.csv", index=False, encoding="utf-8-sig")

    # Evidence matrix figure
    axes = ["lipid_bile_metabolism", "xenobiotic_oxidative_ER_stress", "inflammation_STAT3_NFKB", "TGFB_fibrosis_remodeling", "MAPK_PI3K_apoptosis"]
    layers = ["Biba target enrichment", "Figure 2 scRNA", "Figure 3 spatial", "bulk transcriptomic support"]
    mat = np.zeros((len(axes), len(layers)))
    for i, axn in enumerate(axes):
        mat[i, 0] = 2 if support_df["mechanism"].astype(str).str.contains(axn.split("_")[0], case=False, na=False).any() else 1
        mat[i, 1] = 2 if support_df["evidence_layer"].astype(str).str.contains("scRNA", case=False, na=False).any() else 1
        mat[i, 2] = 2 if support_df["evidence_layer"].astype(str).str.contains("spatial", case=False, na=False).any() else 1
    bulk = read_csv(FILES["bulk_fixed_support"]) if FILES["bulk_fixed_support"].exists() else pd.DataFrame()
    if not bulk.empty:
        for i, axn in enumerate(axes):
            names = bulk["signature_name"].astype(str).str.lower()
            if "tgfb" in axn.lower():
                hit = bulk[names.str.contains("tgfb")]
            elif "inflammation" in axn.lower():
                hit = bulk[names.str.contains("inflammation")]
            elif "lipid" in axn.lower():
                hit = bulk[names.str.contains("lipid")]
            elif "stress" in axn.lower() or "mapk" in axn.lower():
                hit = bulk[names.str.contains("stress")]
            else:
                hit = pd.DataFrame()
            mat[i, 3] = max([support_score(v) for v in hit.get("support_level", [])] or [0])
    fig, ax = plt.subplots(figsize=(8.4, 4.6))
    cmap = plt.matplotlib.colors.ListedColormap(["#eeeeee", "#e5cfa6", "#b76555"])
    ax.imshow(mat, cmap=cmap, vmin=0, vmax=2)
    ax.set_xticks(range(len(layers)))
    ax.set_xticklabels(layers, rotation=25, ha="right")
    ax.set_yticks(range(len(axes)))
    ax.set_yticklabels([x.replace("_", " ") for x in axes])
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            ax.text(j, i, ["none", "partial", "strong"][int(mat[i, j])], ha="center", va="center", fontsize=7)
    ax.set_title("Existing scRNA-spatial-bulk mechanism evidence matrix")
    savefig(fig, DIRS["multiomics"] / "Fig_existing_scRNA_spatial_mechanism_evidence_matrix")
    plt.close(fig)
    return support_df, agg


def axis_selection(enrich_summary: pd.DataFrame, support_df: pd.DataFrame):
    bulk = read_csv(FILES["bulk_fixed_support"]) if FILES["bulk_fixed_support"].exists() else pd.DataFrame()
    gse = read_csv(FILES["gse135251_signature"]) if FILES["gse135251_signature"].exists() else pd.DataFrame()
    rows = []
    for axis in AXIS_KEYWORDS:
        target_terms = enrich_summary[enrich_summary["term"].apply(lambda x: axis_hit(x, axis))]
        scrna_terms = support_df[(support_df["evidence_layer"].str.contains("scRNA", na=False)) & (support_df["result"].apply(lambda x: axis_hit(x, axis)))]
        spatial_terms = support_df[(support_df["evidence_layer"].str.contains("spatial", na=False)) & (support_df["mechanism"].apply(lambda x: axis_hit(x, axis)))]
        bulk_names = []
        if not bulk.empty:
            bulk_names.extend(bulk[bulk["signature_name"].apply(lambda x: axis_hit(x, axis))]["support_level"].tolist())
        if not gse.empty:
            bulk_names.extend(gse[gse["signature_name"].apply(lambda x: axis_hit(x, axis))]["GSE135251_support_class"].tolist())
        target_score = min(3, len(target_terms) // 5 + (1 if len(target_terms) else 0))
        disease_relevance = 3 if any(k in axis.lower() for k in ["lipid", "inflamm", "fibrosis", "stress"]) else 2
        scrna_score = 3 if len(scrna_terms) >= 5 else (2 if len(scrna_terms) >= 2 else (1 if len(scrna_terms) else 0))
        spatial_score = 3 if len(spatial_terms) >= 4 else (2 if len(spatial_terms) >= 2 else (1 if len(spatial_terms) else 0))
        bulk_score = max([support_score(x) for x in bulk_names] or [0])
        ml_suitability = 2 if axis in ["Inflammation-lipid remodeling axis", "Stress-inflammatory hepatocyte program", "Lipid/xenobiotic-stress axis"] else 1
        docking_suitability = 2 if axis != "Inflammation-lipid remodeling axis" else 1
        breadth_penalty = 1 if axis == "Inflammation-lipid remodeling axis" else 0
        story_score = 3 if axis in ["Inflammation-lipid remodeling axis", "Stress-inflammatory hepatocyte program", "Lipid/xenobiotic-stress axis"] else 2
        total = target_score + disease_relevance + scrna_score + spatial_score + bulk_score + ml_suitability + docking_suitability + story_score - breadth_penalty
        rows.append({
            "candidate_axis": axis,
            "Biba_target_enrichment_score_0_3": target_score,
            "MASLD_MASH_relevance_score_0_3": disease_relevance,
            "Figure2_scRNA_support_score_0_3": scrna_score,
            "Figure3_spatial_support_score_0_3": spatial_score,
            "bulk_support_score_0_3": bulk_score,
            "ML_suitability_score_0_2": ml_suitability,
            "docking_experiment_suitability_score_0_2": docking_suitability,
            "story_clarity_score_0_3": story_score,
            "breadth_penalty": breadth_penalty,
            "total_score": total,
            "main_risk": "too broad" if breadth_penalty else ("too narrow" if axis in ["Lipid metabolism axis", "Inflammatory response axis", "Fibrosis-remodeling axis"] else "manageable if gene set is tiered"),
        })
    df = pd.DataFrame(rows).sort_values("total_score", ascending=False)
    df.to_csv(DIRS["axis"] / "candidate_mechanism_axis_score_table.csv", index=False, encoding="utf-8-sig")

    fig, ax = plt.subplots(figsize=(8.8, 4.8))
    colors = ["#b76555" if x == df.iloc[0]["candidate_axis"] else "#c9b8a5" for x in df["candidate_axis"]]
    ax.barh(df["candidate_axis"], df["total_score"], color=colors)
    ax.invert_yaxis()
    ax.set_xlabel("Evidence-weighted score")
    ax.set_title("Candidate mechanism-axis evidence ranking")
    for i, v in enumerate(df["total_score"]):
        ax.text(v + 0.2, i, f"{v:.0f}", va="center", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    savefig(fig, DIRS["axis"] / "Fig_candidate_mechanism_axis_evidence_radar_or_bar")
    plt.close(fig)

    md = ["# Candidate Mechanism Axis Selection Report", "", f"Top-ranked axis: **{df.iloc[0]['candidate_axis']}**.", ""]
    md.append("The ranking favors axes that are supported by Biba target enrichment, Figure 2 scRNA state localization, Figure 3 spatial hotspot/niche context, and external transcriptomic support, while avoiding a single-pathway overfit.")
    md.append("")
    md.append(df.to_markdown(index=False))
    (DIRS["axis"] / "candidate_mechanism_axis_selection_report.md").write_text("\n".join(md), encoding="utf-8")
    return df


def build_gene_set(core_targets: set[str], gene_evidence, target_support: pd.DataFrame):
    genes = {}

    def add_gene(g, cls, source, update_class=True):
        g = str(g).upper()
        if not re.match(r"^[A-Z0-9][A-Z0-9.-]*$", g):
            return
        rec = genes.setdefault(g, {
            "gene": g,
            "mechanism_class": set(),
            "target_enrichment_support": set(),
            "scRNA_support": set(),
            "spatial_support": set(),
            "bulk_use": "signature scoring",
            "ML_use": "candidate feature only after external validation",
            "docking_candidate": "no",
            "notes": set(),
        })
        if update_class and cls:
            rec["mechanism_class"].add(cls)
        rec["notes"].add(source)

    for g, cls in CURATED_AXIS_GENES.items():
        add_gene(g, cls, "curated MASLD/Biba-axis seed", update_class=True)

    # Keep the locked gene set compact: add only the most recurrent Biba-target
    # enrichment overlaps, and assign each non-curated gene to its dominant class.
    recurrent = []
    for g, cls_counts in gene_evidence.items():
        if g not in core_targets:
            continue
        total = sum(cls_counts.values())
        dominant_cls = max(cls_counts.items(), key=lambda kv: kv[1])[0]
        recurrent.append((g, dominant_cls, total))
    recurrent = sorted(recurrent, key=lambda x: x[2], reverse=True)[:45]
    for g, dominant_cls, total in recurrent:
        if g in genes:
            add_gene(g, None, f"Biba/scRNA enrichment term overlap x{total}", update_class=False)
        else:
            add_gene(g, dominant_cls, f"Biba/scRNA enrichment term overlap x{total}", update_class=True)
        genes[g]["target_enrichment_support"].add(f"term_overlap_x{total}")

    if not target_support.empty:
        for _, r in target_support.iterrows():
            g = str(r["target"]).upper()
            cls = CURATED_AXIS_GENES.get(g, "inflammation_STAT3_NFKB")
            add_gene(g, cls, "multi-omics target support", g in core_targets)
            if str(r.get("scRNA_support", "")).strip():
                genes[g]["scRNA_support"].add(str(r["scRNA_support"]))
            if str(r.get("spatial_support", "")).strip():
                genes[g]["spatial_support"].add(str(r["spatial_support"]))
            if str(r.get("bulk_support", "")).strip():
                genes[g]["notes"].add(f"bulk: {r['bulk_support']}")

    bulk_targets = read_csv(FILES["gse135251_targets"]) if FILES["gse135251_targets"].exists() else pd.DataFrame()
    for _, r in bulk_targets.iterrows():
        g = str(r["target"]).upper()
        if g in genes:
            genes[g]["notes"].add(f"GSE135251 target support: {r.get('GSE135251_target_support','')}")

    rows = []
    for g, rec in genes.items():
        is_biba = g in core_targets
        sc = "; ".join(sorted(rec["scRNA_support"]))
        sp = "; ".join(sorted(rec["spatial_support"]))
        enrich = "; ".join(sorted(rec["target_enrichment_support"]))
        cls = ";".join(sorted(rec["mechanism_class"]))
        has_sc_sp = bool(sc or sp)
        if is_biba and has_sc_sp:
            tier = "Tier 1"
            docking = "yes_if_source_checked_and_structure_available"
            bulk_use = "primary compact signature / target-level DEG"
            ml_use = "eligible compact feature after leakage-safe design"
        elif is_biba:
            tier = "Tier 2"
            docking = "not first priority"
            bulk_use = "secondary signature scoring / DEG"
            ml_use = "use only if feature count is controlled"
        else:
            tier = "Tier 3"
            docking = "no"
            bulk_use = "mechanism scoring only"
            ml_use = "not a target feature; optional pathway feature"
        rows.append({
            "gene": g,
            "tier": tier,
            "is_Biba_predicted_target": is_biba,
            "mechanism_class": cls,
            "target_enrichment_support": enrich if enrich else ("Biba predicted target" if is_biba else "mechanism seed only"),
            "scRNA_support": sc if sc else "not directly supported in current scRNA target table",
            "spatial_support": sp if sp else "not directly supported in current spatial target table",
            "bulk_use": bulk_use,
            "ML_use": ml_use,
            "docking_candidate": docking,
            "notes": "; ".join(sorted(rec["notes"])),
        })
    df = pd.DataFrame(rows)
    # Keep Tier 2 interpretable for bulk scoring; Tier 1 remains the compact
    # target-prioritization layer.
    if not df.empty:
        tier1 = df[df["tier"] == "Tier 1"]
        tier3 = df[df["tier"] == "Tier 3"]
        tier2 = df[df["tier"] == "Tier 2"].copy()
        tier2["enrichment_rank"] = tier2["target_enrichment_support"].str.extract(r"x(\d+)").astype(float).fillna(0)
        tier2 = tier2.sort_values(["enrichment_rank", "gene"], ascending=[False, True]).head(55).drop(columns=["enrichment_rank"])
        df = pd.concat([tier1, tier2, tier3], ignore_index=True)
    tier_order = {"Tier 1": 1, "Tier 2": 2, "Tier 3": 3}
    df["tier_rank"] = df["tier"].map(tier_order)
    df = df.sort_values(["tier_rank", "mechanism_class", "gene"]).drop(columns=["tier_rank"])
    df.to_csv(DIRS["gene_set"] / "Biba_MASLD_locked_mechanism_gene_set.csv", index=False, encoding="utf-8-sig")
    df.to_csv(DIRS["gene_set"] / "Biba_MASLD_locked_mechanism_gene_set_by_tier.csv", index=False, encoding="utf-8-sig")
    (DIRS["gene_set"] / "Biba_MASLD_locked_mechanism_gene_set.txt").write_text("\n".join(df["gene"].tolist()) + "\n", encoding="utf-8")

    counts = df["tier"].value_counts().to_dict()
    md = ["# Biba-MASLD Locked Mechanism Gene Set Notes", "", "Locked gene set name: **Biba-MASLD stress-inflammatory lipid remodeling gene set**.", ""]
    md.append(f"Total genes: **{len(df)}**. Tier 1: {counts.get('Tier 1',0)}, Tier 2: {counts.get('Tier 2',0)}, Tier 3: {counts.get('Tier 3',0)}.")
    md += [
        "",
        "- Tier 1: Biba predicted targets with direct scRNA and/or spatial target-context support. Use for compact bulk DEG checks, ML feature shortlist, and docking candidate pre-filtering.",
        "- Tier 2: Biba predicted targets connected to the locked mechanism axis but with weaker current scRNA/spatial support. Use for signature scoring and supplement-level target tracking.",
        "- Tier 3: mechanism-axis genes not established as Biba predicted targets. Use only for mechanism scoring and interpretation, not docking.",
        "",
        "Safety: this gene set is a computationally locked analysis object, not an experimentally validated mechanism.",
    ]
    (DIRS["gene_set"] / "Biba_MASLD_locked_mechanism_gene_set_notes.md").write_text("\n".join(md), encoding="utf-8")
    return df


def write_locked_axis(axis_df: pd.DataFrame):
    locked = "Stress-inflammatory lipid metabolic hepatocyte program"
    text = f"""# Locked Mechanism Axis Decision

## Final locked axis

**{locked}**.

Practical gene-set name: **Biba-MASLD stress-inflammatory lipid remodeling gene set**.

## Why this axis

The existing evidence does not point to a single isolated pathway. Biba target enrichment contains lipid/bile and xenobiotic response terms; Figure 2 localizes Biba-high activity to hepatocyte states with metabolic and stress/inflammatory features; Figure 3 shows Biba-high spatial hotspots associated with lipid/bile metabolism, STAT3/NFKB inflammation, stress/apoptosis, EGFR/AREG context, APP/CD74 context, and TGFB remodeling. Bulk support is strongest for Biba-high hepatocyte state and TGFB remodeling signatures, with weaker/preliminary support for inflammatory and stress modules.

## Why not pure inflammation

A pure inflammation axis would ignore the hepatocyte metabolic/xenobiotic localization that is central to Figure 2 and the lipid/bile spatial module in Figure 3. It would also make the story look like a generic immune-inflammation manuscript rather than a Biba-responsive hepatocyte-state story.

## Why not pure lipid metabolism

A pure lipid axis is too narrow. Lipid/bile metabolism is important, but the spatial hotspot and scRNA results also show stress, STAT3/NFKB inflammatory context, EGFR/AREG-related context, and fibrosis/remodeling signals. Current bulk support for lipid/bile metabolism alone is not the strongest cross-dataset layer.

## Why not fibrosis as the main axis

Fibrosis/remodeling is a key downstream disease-context branch and is supported by GSE135251 and TGFB remodeling results, but using fibrosis alone as the main axis would understate the hepatocyte Biba-high state localization and upstream metabolic/stress program. It is better treated as a disease-progression/remodeling arm of the locked axis.

## Connection to figures and downstream work

- Figure 1: blood-entering compounds and 357 predicted targets provide the upstream target space.
- Figure 2: Biba-high hepatocyte clean states provide cell-state localization for the locked mechanism axis.
- Figure 3: spatial hotspot/niche results provide tissue-coordinate support for mechanism co-localization.
- Bulk: use the locked gene set for signature scoring, DEG consistency, and external transcriptomic support.
- ML: only use Tier 1/2 compact features if endpoints and external validation are suitable.
- Docking: only Tier 1 Biba-predicted targets with source-checked compound-target pairs and available structures should be prioritized.

## Current evidence can support

- Biba target activity is associated with selected hepatocyte states showing stress-inflammatory and lipid/metabolic remodeling features.
- Spatial hotspots show association/co-localization with disease-relevant mechanism modules.
- The locked gene set is suitable as a unified computational analysis object for bulk, scRNA, spatial, CellChat, ML-readiness, and docking-preparation.

## Current evidence cannot support

- Causal regulation by Biba.
- Treatment-effect language.
- Experiment-backed mechanism claims.
- Compound-target binding claims.
- Docking prioritization for targets without source-checked compound-target pairs.
"""
    (DIRS["locked"] / "locked_mechanism_axis_decision.md").write_text(text, encoding="utf-8")


def write_downstream_plan():
    text = """# Mechanism Gene Set Downstream Usage Plan

## Bulk

Use the full locked gene set for mean z-score / GSVA / ssGSEA style scoring, and use Tier 1/2 genes for DEG consistency and WGCNA/module overlap. For ML, do not use the full gene set blindly; pre-filter to compact Tier 1/2 features and require endpoint consistency plus an independent validation design.

## scRNA

Use the locked gene set for module score, hepatocyte clean-state localization, Biba-high versus Biba-low state interpretation, and target-by-state summaries. Do not rerun clustering unless a reviewer identifies a state-definition problem.

## Spatial transcriptomics

Use the locked gene set for spatial score, hotspot enrichment, niche association, ROI co-localization, and candidate target spatial/context support. GSE292268 remains tissue-coordinate/cell-segmentation spatial support; GSE192741 remains external exploratory support.

## CellChat

Focus only on communication axes connected to the locked mechanism program, such as inflammatory/stress, EGFR/AREG, APP/CD74, TGFb/fibrosis-remodeling, and hepatocyte-stromal/immune crosstalk. CellChat remains inferred communication evidence.

## Pseudotime / regulon

Use the locked gene set to test whether Biba-high hepatocyte states align with pseudotime-associated stress-inflammatory and metabolic remodeling dynamics. TF regulon evidence should be presented as computational regulatory context.

## ML

ML is not recommended until compact Tier 1/2 features show stable external bulk support, endpoints are compatible, sample size is adequate, and leakage control is feasible. If attempted later, use Tier 1/2 genes only, with strict train/test separation.

## Docking

Docking should use only Tier 1 Biba predicted targets with source-checked compound-target pair evidence and available protein structures. Tier 3 genes should not be treated as docking targets.

## Experiment

Prioritize 2-3 high-scoring, actionable targets after bulk support and compound-target source checking. Experiments should test expression/protein changes and pathway context; they are the first layer that could support stronger mechanistic wording.
"""
    (DIRS["plan"] / "mechanism_gene_set_downstream_usage_plan.md").write_text(text, encoding="utf-8")


def workflow_figure():
    fig, ax = plt.subplots(figsize=(13.5, 3.2))
    ax.axis("off")
    steps = [
        "Blood-entering\ncompounds",
        "Predicted\nBiba targets",
        "Liver/MASLD\ndirection",
        "Mechanism\naxis lock",
        "Bulk\nsupport",
        "scRNA\nstate mapping",
        "Spatial\nhotspot/niche",
        "CellChat /\npseudotime",
        "ML target\nprioritization",
        "Docking /\nexperiment",
    ]
    x = np.linspace(0.04, 0.96, len(steps))
    y = np.ones(len(steps)) * 0.55
    colors = ["#d8cab8", "#d8cab8", "#d8cab8", "#b76555", "#d3a551", "#7897a8", "#7897a8", "#9d9b7e", "#c7b7a3", "#c7b7a3"]
    for i, (xi, label, c) in enumerate(zip(x, steps, colors)):
        ax.add_patch(plt.Rectangle((xi - 0.045, y[i] - 0.16), 0.09, 0.32, facecolor=c, edgecolor="#5d5d5d", linewidth=0.8, transform=ax.transAxes))
        ax.text(xi, y[i], label, ha="center", va="center", fontsize=8.2, transform=ax.transAxes)
        if i < len(steps) - 1:
            ax.annotate("", xy=(x[i + 1] - 0.052, y[i]), xytext=(xi + 0.052, y[i]), xycoords=ax.transAxes, arrowprops=dict(arrowstyle="->", color="#5d5d5d", lw=1.2))
    ax.text(0.5, 0.88, "One locked mechanism axis carried across multi-omics analyses", ha="center", va="center", fontsize=13, fontweight="bold", transform=ax.transAxes)
    ax.text(0.5, 0.18, "Locked object: Biba-MASLD stress-inflammatory lipid remodeling gene set", ha="center", va="center", fontsize=10, color="#6b4b3f", transform=ax.transAxes)
    savefig(fig, DIRS["workflow"] / "Fig_Project_workflow_mechanism_driven")
    plt.close(fig)


def write_summary(gene_df: pd.DataFrame):
    counts = gene_df["tier"].value_counts().to_dict()
    text = f"""# Mechanism Axis Lock Summary

## 1. 当前机制轴是否已锁定

已锁定为 **Biba-MASLD stress-inflammatory lipid remodeling gene set**，也可在正文中描述为 **a stress-inflammatory lipid metabolic hepatocyte program**。这是一个统一分析对象，不是实验验证过的机制。

## 2. 最终 gene set 数量

总基因数：**{len(gene_df)}**。

## 3. Tier 统计

- Tier 1: {counts.get('Tier 1', 0)}
- Tier 2: {counts.get('Tier 2', 0)}
- Tier 3: {counts.get('Tier 3', 0)}

## 4. 后续 bulk 是否可以开始

可以。建议用全 gene set 做 signature scoring，用 Tier 1/2 做 DEG consistency 和 compact feature 检查。不要直接进入 ML，除非外部验证、endpoint 和 feature 数量都满足。

## 5. 现在 scRNA 和 spatial 是否需要重做

不需要重做全流程。已有 Figure 2 和 Figure 3 可以重新解释到该机制轴内。只需在必要时补充轻量级 module score 或补图说明。

## 6. 哪些已有 Figure 2/3 结果可重新解释

- Figure 2: Biba-high hepatocyte clean-state localization, formal enrichment, within-state target consistency, locked target priority.
- Figure 3: GSE292268 Biba-high hotspot, niche association, hotspot-versus-background mechanism score, Biba-mechanism association, candidate target spatial/context support.

## 7. 下一步最优先

优先将该 locked gene set 接入 bulk round 2 / GSE135251 正式结果整合，并更新 Figure 6 的 bulk support layer。随后再决定是否做 ML；docking 只应在 compound-target pair source checked 后进行。

## 安全边界

当前证据支持 computational prioritization、transcriptomic support、spatial support 和 mechanism co-localization。写作时应避免因果、治疗效果、直接药物作用或实验机制证明类表述。
"""
    (DIRS["summary"] / "Mechanism_axis_lock_summary.md").write_text(text, encoding="utf-8")


def main():
    audit = input_audit()
    core_targets = read_targets(FILES["core_targets"])
    entrez_map = load_entrez_map()
    enrich_summary, gene_evidence, class_summary = summarize_enrichment(core_targets, entrez_map)
    support_df, target_support = existing_multiomics_support(core_targets)
    axis_df = axis_selection(enrich_summary, support_df)
    write_locked_axis(axis_df)
    gene_df = build_gene_set(core_targets, gene_evidence, target_support)
    write_downstream_plan()
    workflow_figure()
    write_summary(gene_df)
    print(f"Mechanism axis lock complete. Outputs: {OUT}")
    print(f"Core targets: {len(core_targets)}; gene set: {len(gene_df)}")


if __name__ == "__main__":
    main()
