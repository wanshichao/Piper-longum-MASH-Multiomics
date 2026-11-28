from pathlib import Path
import os
import itertools
import textwrap

import numpy as np
import pandas as pd
import networkx as nx

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap


ROOT = Path(os.environ.get("BIBA_PROJECT_ROOT", "."))
OUT = ROOT / "results/_Final_STRING_PPI_target_lock"
DIRS = {
    "input": OUT / "01_STRING_input",
    "manual": OUT / "02_STRING_manual_result",
    "network": OUT / "03_network_score",
    "lock": OUT / "04_final_integrated_lock",
    "fig": OUT / "05_figures",
    "summary": OUT / "06_summary",
}
for d in DIRS.values():
    d.mkdir(parents=True, exist_ok=True)

CANDIDATES = [
    "MAPK14", "NR3C1", "ROCK2", "ALDH1A1", "PIK3R1", "PPARG", "PTK2", "AHR",
    "SMAD3", "EGFR", "JAK1", "MAPK8", "NR3C2", "PDE3B", "EPHX1", "NFE2L2"
]

EVIDENCE_FILE = ROOT / "results/_Final_target_convergence/01_evidence_matrix/final_target_evidence_matrix.csv"
SCORE_FILE = ROOT / "results/_Final_target_convergence/02_score/final_target_score_table.csv"

COLORS = {
    "brick": "#b96d5d",
    "ochre": "#d6a35d",
    "blue": "#6f8fa8",
    "green": "#8ea47b",
    "grey": "#d9d9d6",
    "dark": "#333333",
}


def savefig(fig, base, w=7, h=5):
    fig.set_size_inches(w, h)
    for ext in ["png", "pdf", "svg"]:
        fig.savefig(f"{base}.{ext}", dpi=320 if ext == "png" else None, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def clean_axis(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for s in ax.spines.values():
        s.set_linewidth(0.5)
    ax.tick_params(axis="both", labelsize=8, width=0.5)


def write_inputs():
    (DIRS["input"] / "STRING_candidate_targets_human.txt").write_text("\n".join(CANDIDATES) + "\n", encoding="utf-8")
    instruction = f"""# STRING manual upload instruction

If automated STRING retrieval is unavailable:

1. Open https://string-db.org/
2. Choose `Multiple proteins`.
3. Paste the content of `01_STRING_input/STRING_candidate_targets_human.txt`.
4. Set organism to `Homo sapiens`.
5. Export network edges twice:
   - medium confidence, minimum required interaction score = 0.400
   - high confidence, minimum required interaction score = 0.700
6. Save the exported TSV network edge files to:
   `{DIRS['manual']}`
7. Accepted file extensions: `.tsv` or `.txt`.

Recommended names:
- STRING_edges_score400.tsv
- STRING_edges_score700.tsv
"""
    (DIRS["input"] / "STRING_manual_upload_instruction.md").write_text(instruction, encoding="utf-8")


def try_string_api(score):
    import requests
    identifiers = "%0d".join(CANDIDATES)
    url = (
        "https://string-db.org/api/tsv/network"
        f"?identifiers={identifiers}&species=9606&required_score={score}"
    )
    r = requests.get(url, timeout=40)
    r.raise_for_status()
    txt = r.text.strip()
    if not txt or "Error" in txt[:120]:
        return pd.DataFrame()
    from io import StringIO
    df = pd.read_csv(StringIO(txt), sep="\t")
    return normalize_string_edges(df, score, source=f"STRING REST API required_score={score}")


def normalize_string_edges(df, score, source="manual STRING file"):
    if df.empty:
        return pd.DataFrame(columns=["source", "target", "string_score", "required_score", "evidence_source"])
    cols = {c.lower(): c for c in df.columns}
    if "preferredname_a" in cols and "preferredname_b" in cols:
        a = cols["preferredname_a"]
        b = cols["preferredname_b"]
    elif "node1" in cols and "node2" in cols:
        a = cols["node1"]
        b = cols["node2"]
    elif "protein1" in cols and "protein2" in cols:
        a = cols["protein1"]
        b = cols["protein2"]
    else:
        a, b = df.columns[:2]
    score_col = None
    for key in ["score", "combined_score", "string_score"]:
        if key in cols:
            score_col = cols[key]
            break
    out = pd.DataFrame({
        "source": df[a].astype(str).str.upper(),
        "target": df[b].astype(str).str.upper(),
        "string_score": pd.to_numeric(df[score_col], errors="coerce") if score_col else np.nan,
        "required_score": score,
        "evidence_source": source,
    })
    out = out[out["source"].isin(CANDIDATES) & out["target"].isin(CANDIDATES) & out["source"].ne(out["target"])]
    out["edge_key"] = out.apply(lambda r: "--".join(sorted([r["source"], r["target"]])), axis=1)
    out = out.sort_values("string_score", ascending=False).drop_duplicates("edge_key").drop(columns=["edge_key"])
    return out


def load_manual_edges():
    found = {}
    for path in list(DIRS["manual"].glob("*.tsv")) + list(DIRS["manual"].glob("*.txt")):
        try:
            df = pd.read_csv(path, sep="\t")
        except Exception:
            continue
        name = path.name.lower()
        score = 700 if "700" in name or "high" in name else 400
        norm = normalize_string_edges(df, score, source=f"manual STRING file: {path.name}")
        if not norm.empty:
            found[score] = pd.concat([found.get(score, pd.DataFrame()), norm], ignore_index=True)
    return found


def centrality(edges400, edges700):
    edges = edges400.copy()
    G = nx.Graph()
    G.add_nodes_from(CANDIDATES)
    for _, r in edges.iterrows():
        w = float(r["string_score"]) if pd.notna(r["string_score"]) else 0.4
        if w > 1:
            w = w / 1000.0
        G.add_edge(r["source"], r["target"], weight=w)
    degree = dict(G.degree())
    weighted_degree = {n: sum(d.get("weight", 1) for _, _, d in G.edges(n, data=True)) for n in G.nodes}
    bet = nx.betweenness_centrality(G, weight="weight", normalized=True) if G.number_of_edges() else {n: 0 for n in G.nodes}
    clo = nx.closeness_centrality(G) if G.number_of_edges() else {n: 0 for n in G.nodes}
    try:
        eig = nx.eigenvector_centrality_numpy(G, weight="weight") if G.number_of_edges() else {n: 0 for n in G.nodes}
    except Exception:
        eig = {n: 0 for n in G.nodes}
    pr = nx.pagerank(G, weight="weight") if G.number_of_edges() else {n: 1 / len(CANDIDATES) for n in G.nodes}
    tri = nx.triangles(G)

    rows = []
    for n in CANDIDATES:
        rows.append({
            "gene": n,
            "STRING_degree": degree.get(n, 0),
            "STRING_weighted_degree": weighted_degree.get(n, 0),
            "STRING_betweenness": bet.get(n, 0),
            "STRING_closeness": clo.get(n, 0),
            "STRING_eigenvector": eig.get(n, 0),
            "STRING_PageRank": pr.get(n, 0),
            "STRING_MCC_like": tri.get(n, 0) + degree.get(n, 0),
            "in_score700_network": bool(((edges700["source"].eq(n)) | (edges700["target"].eq(n))).any()) if not edges700.empty else False,
        })
    df = pd.DataFrame(rows)
    rank_cols = ["STRING_degree", "STRING_weighted_degree", "STRING_betweenness", "STRING_closeness", "STRING_eigenvector", "STRING_PageRank", "STRING_MCC_like"]
    for c in rank_cols:
        mx, mn = df[c].max(), df[c].min()
        df[c + "_scaled"] = (df[c] - mn) / (mx - mn + 1e-12)
    df["STRING_combined_network_score"] = df[[c + "_scaled" for c in rank_cols]].mean(axis=1)
    df["STRING_combined_network_rank"] = df["STRING_combined_network_score"].rank(ascending=False, method="min").astype(int)
    return df.sort_values("STRING_combined_network_rank"), G


def main():
    write_inputs()
    api_status = {"STRINGdb_R_package_available": False, "STRING_REST_success_score400": False, "STRING_REST_success_score700": False, "notes": []}

    edges_by_score = load_manual_edges()
    if not edges_by_score:
        for score in [400, 700]:
            try:
                e = try_string_api(score)
                if not e.empty:
                    edges_by_score[score] = e
                    api_status[f"STRING_REST_success_score{score}"] = True
                else:
                    api_status["notes"].append(f"STRING REST returned no candidate-candidate edges for score {score}.")
            except Exception as exc:
                api_status["notes"].append(f"STRING REST failed for score {score}: {type(exc).__name__}: {exc}")

    edges400 = edges_by_score.get(400, pd.DataFrame(columns=["source", "target", "string_score", "required_score", "evidence_source"]))
    edges700 = edges_by_score.get(700, pd.DataFrame(columns=["source", "target", "string_score", "required_score", "evidence_source"]))
    edges400.to_csv(DIRS["network"] / "STRING_PPI_edges_score400.csv", index=False)
    edges700.to_csv(DIRS["network"] / "STRING_PPI_edges_score700.csv", index=False)

    node, G = centrality(edges400, edges700)
    node.to_csv(DIRS["network"] / "STRING_PPI_node_centrality.csv", index=False)

    evidence = pd.read_csv(EVIDENCE_FILE)
    score = pd.read_csv(SCORE_FILE)
    evidence["gene"] = evidence["gene"].astype(str).str.upper()
    score["gene"] = score["gene"].astype(str).str.upper()

    merged = evidence.merge(score[["gene", "total_evidence_score", "ML_vote_count", "final_convergence_score"]], on="gene", how="left", suffixes=("", "_score_table"))
    merged = merged.merge(node, on="gene", how="left")
    for c in ["total_evidence_score_score_table", "ML_vote_count_score_table", "final_convergence_score_score_table"]:
        if c in merged.columns:
            base = c.replace("_score_table", "")
            merged[base] = merged[base].fillna(merged[c]) if base in merged.columns else merged[c]
    merged["STRING_network_score_binary"] = (merged["STRING_degree"].fillna(0) > 0).astype(int)
    merged["STRING_high_confidence_binary"] = merged["in_score700_network"].fillna(False).astype(int)
    merged["STRING_integrated_score"] = (
        merged["total_evidence_score"].fillna(0)
        + merged["ML_vote_count"].fillna(0) * 0.5
        + merged["STRING_combined_network_score"].fillna(0) * 2
        + merged["STRING_high_confidence_binary"] * 0.5
    )
    merged = merged.sort_values(["STRING_integrated_score", "total_evidence_score", "ML_vote_count"], ascending=False)
    merged.to_csv(DIRS["lock"] / "STRING_integrated_target_score_table.csv", index=False)

    top3 = merged.head(3)["gene"].tolist()
    top5 = merged.head(5)["gene"].tolist()
    top10 = merged.head(10)["gene"].tolist()
    (DIRS["lock"] / "final_STRING_Top3_core_targets.txt").write_text("\n".join(top3) + "\n", encoding="utf-8")
    (DIRS["lock"] / "final_STRING_Top5_docking_targets.txt").write_text("\n".join(top5) + "\n\nNote: docking requires compound-target pair source checking and docking calculations.\n", encoding="utf-8")
    (DIRS["lock"] / "final_STRING_Top10_backup_targets.txt").write_text("\n".join(top10) + "\n", encoding="utf-8")
    reason = merged.copy()
    reason["STRING_lock_tier"] = np.where(reason["gene"].isin(top3), "Top3 strict core",
                                  np.where(reason["gene"].isin(top5), "Top5 docking candidate",
                                  np.where(reason["gene"].isin(top10), "Top10 backup", "supporting candidate")))
    reason["STRING_lock_reason"] = reason.apply(
        lambda r: f"multiomics_score={r.get('total_evidence_score', np.nan)}; ML_votes={r.get('ML_vote_count', np.nan)}; STRING_degree={r.get('STRING_degree', np.nan)}; STRING_rank={r.get('STRING_combined_network_rank', np.nan)}; bulk={r.get('Bulk_support', '')}; spatial={r.get('spatial_hotspot_context_support', '')}",
        axis=1
    )
    reason.to_csv(DIRS["lock"] / "final_STRING_target_lock_reason_table.csv", index=False)

    # Figures
    pos = nx.spring_layout(G, seed=7, weight="weight") if G.number_of_edges() else nx.circular_layout(G)
    fig, ax = plt.subplots()
    widths = []
    for u, v in G.edges:
        w = G[u][v].get("weight", 0.4)
        widths.append(0.8 + 2.5 * w)
    nx.draw_networkx_edges(G, pos, ax=ax, width=widths, alpha=0.6, edge_color="#888888")
    node_lookup = node.set_index("gene")
    nx.draw_networkx_nodes(
        G, pos, ax=ax,
        node_size=[300 + 900 * node_lookup.loc[n, "STRING_combined_network_score"] for n in G.nodes],
        node_color=[node_lookup.loc[n, "STRING_combined_network_score"] for n in G.nodes],
        cmap=LinearSegmentedColormap.from_list("n", ["#9db7c7", "#d6a35d", "#b96d5d"]),
        edgecolors="#333333", linewidths=0.5
    )
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=8)
    ax.set_title("STRING-PPI candidate target network", fontsize=10, fontweight="bold")
    ax.axis("off")
    savefig(fig, DIRS["fig"] / "Fig_STRING_PPI_network", 6.2, 5.5)

    fig, ax = plt.subplots()
    bp = node.sort_values("STRING_combined_network_score", ascending=True)
    ax.barh(bp["gene"], bp["STRING_combined_network_score"], color=COLORS["brick"])
    ax.set_xlabel("STRING combined network score")
    ax.set_title("STRING PPI centrality", fontsize=10, fontweight="bold")
    clean_axis(ax)
    savefig(fig, DIRS["fig"] / "Fig_STRING_PPI_centrality_barplot", 6.0, 5.4)

    heat_cols = ["Biba_target_score", "bulk_score", "ML_score", "scRNA_score", "spatial_score", "CellChat_score", "pseudotime_state_score", "STRING_network_score_binary", "STRING_high_confidence_binary"]
    heat_cols = [c for c in heat_cols if c in merged.columns]
    hm = merged.set_index("gene")[heat_cols].astype(float)
    fig, ax = plt.subplots()
    ax.imshow(hm.values, aspect="auto", cmap=LinearSegmentedColormap.from_list("hm", ["#eeeeee", "#d6a35d", "#b96d5d"]), vmin=0, vmax=1)
    labels = [c.replace("_score", "").replace("_binary", "").replace("pseudotime_state", "State/PT").replace("STRING_network", "STRING").replace("STRING_high_confidence", "High-conf") for c in hm.columns]
    ax.set_xticks(range(len(labels)), labels, rotation=35, ha="right", fontsize=8)
    ax.set_yticks(range(len(hm.index)), hm.index, fontsize=8)
    ax.set_title("Integrated evidence + STRING heatmap", fontsize=10, fontweight="bold")
    for i in range(hm.shape[0]):
        for j in range(hm.shape[1]):
            ax.text(j, i, "●" if hm.values[i, j] > 0 else "", ha="center", va="center", fontsize=7)
    savefig(fig, DIRS["fig"] / "Fig_STRING_integrated_evidence_heatmap", 7.4, 6.0)

    fig = plt.figure(figsize=(11, 7.5))
    gs = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.35)
    axA = fig.add_subplot(gs[0, 0])
    nx.draw_networkx_edges(G, pos, ax=axA, width=widths, alpha=0.55, edge_color="#999999")
    nx.draw_networkx_nodes(G, pos, ax=axA,
                           node_size=[220 + 650 * node_lookup.loc[n, "STRING_combined_network_score"] for n in G.nodes],
                           node_color=[node_lookup.loc[n, "STRING_combined_network_score"] for n in G.nodes],
                           cmap=LinearSegmentedColormap.from_list("n2", ["#9db7c7", "#d6a35d", "#b96d5d"]),
                           edgecolors="#333333", linewidths=0.45)
    nx.draw_networkx_labels(G, pos, ax=axA, font_size=7)
    axA.set_title("A  STRING-PPI network", loc="left", fontsize=10, fontweight="bold")
    axA.axis("off")

    axB = fig.add_subplot(gs[0, 1])
    top_cent = node.sort_values("STRING_combined_network_score", ascending=True).tail(10)
    axB.barh(top_cent["gene"], top_cent["STRING_combined_network_score"], color=COLORS["ochre"])
    axB.set_title("B  PPI centrality", loc="left", fontsize=10, fontweight="bold")
    clean_axis(axB)

    axC = fig.add_subplot(gs[1, 0])
    axC.imshow(hm.head(10).values, aspect="auto", cmap=LinearSegmentedColormap.from_list("hm2", ["#eeeeee", "#d6a35d", "#b96d5d"]), vmin=0, vmax=1)
    axC.set_xticks(range(len(labels)), labels, rotation=35, ha="right", fontsize=7)
    axC.set_yticks(range(len(hm.head(10).index)), hm.head(10).index, fontsize=8)
    axC.set_title("C  Evidence + STRING", loc="left", fontsize=10, fontweight="bold")

    axD = fig.add_subplot(gs[1, 1])
    axD.axis("off")
    axD.set_title("D  Final target lock", loc="left", fontsize=10, fontweight="bold")
    axD.text(0.02, 0.74, "Top3 strict core", fontsize=10, fontweight="bold", color=COLORS["brick"])
    axD.text(0.36, 0.74, ", ".join(top3), fontsize=10)
    axD.text(0.02, 0.50, "Top5 docking candidates", fontsize=10, fontweight="bold", color=COLORS["ochre"])
    axD.text(0.36, 0.50, ", ".join(top5), fontsize=10)
    axD.text(0.02, 0.24, "Top10 backup", fontsize=10, fontweight="bold", color=COLORS["blue"])
    axD.text(0.36, 0.24, ", ".join(top10), fontsize=8.5, wrap=True)
    axD.text(0.02, 0.05, "PPI-informed target prioritization; no docking performed.", fontsize=8, color="#666666")
    savefig(fig, DIRS["fig"] / "Figure_final_STRING_target_lock_candidate", 11, 7.5)

    success = bool(api_status["STRING_REST_success_score400"] or api_status["STRING_REST_success_score700"] or not edges400.empty or not edges700.empty)
    hubs = node.sort_values("STRING_combined_network_score", ascending=False).head(5)["gene"].tolist()
    previous_top3 = []
    prev_file = ROOT / "results/_Final_target_convergence/04_final_lock/final_Top3_core_targets.txt"
    if prev_file.exists():
        previous_top3 = [x.strip() for x in prev_file.read_text(encoding="utf-8").splitlines() if x.strip()]
    changed = previous_top3 != top3
    notes = "; ".join(api_status["notes"]) if api_status["notes"] else "STRING REST/manual edges available."
    summary = [
        "# Final STRING-PPI target lock summary",
        "",
        "## Scope",
        "This analysis adds STRING-supported protein interaction network information to the existing multi-omics target convergence table. It does not re-run bulk, scRNA, spatial, CellChat, ML, or docking.",
        "",
        "## STRING retrieval",
        f"- STRING automated retrieval success: {success}.",
        "- R STRINGdb package availability: False in this environment.",
        f"- Retrieval notes: {notes}",
        "- Manual upload instruction and input file were generated regardless of automated status.",
        "",
        "## PPI hubs",
        f"- Top PPI hub candidates: {', '.join(hubs)}.",
        "",
        "## Updated target lock",
        f"- Previous Top3 changed: {changed}.",
        f"- Final Top3 strict core targets: {', '.join(top3)}.",
        f"- Final Top5 docking candidates: {', '.join(top5)}.",
        f"- Final Top10 backup targets: {', '.join(top10)}.",
        "",
        "## Interpretation",
        "The updated lock should be described as STRING-supported protein interaction network and PPI-informed target prioritization integrated with multi-omics evidence.",
        "",
        "## Boundaries",
        "- These are multi-omics and network-prioritized candidate targets.",
        "- Do not imply laboratory PPI proof, treatment-level proof, or one-direction disease-driver status.",
        "- Docking candidates still require compound-target pair source checking and actual docking calculations.",
    ]
    (DIRS["summary"] / "final_STRING_PPI_target_lock_summary.md").write_text("\n".join(summary), encoding="utf-8")


if __name__ == "__main__":
    main()
