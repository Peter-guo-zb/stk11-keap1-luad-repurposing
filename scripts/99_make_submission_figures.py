# -*- coding: utf-8 -*-
"""Generate submission Figures 1-4 from archived results (English labels)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import networkx as nx
import pandas as pd
from pathlib import Path

ROOT = Path(r"C:\Users\Admin\Doubao\chats\2026-12-05\new-chat\课题A_STK11_KEAP1免疫荒漠重定位")
RES = ROOT / "results"
OUT = ROOT / "submission" / "Figures"
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.spines.top": False, "axes.spines.right": False,
})

# ---------- Figure 2: GSEA Hallmark NES ----------
gsea = pd.read_csv(RES / "gsea_results.csv")
key = gsea[gsea["Term"].isin([
    "Oxidative Phosphorylation", "Myc Targets V1", "Fatty Acid Metabolism",
    "Reactive Oxygen Species Pathway", "mTORC1 Signaling", "Unfolded Protein Response",
    "Xenobiotic Metabolism", "Epithelial Mesenchymal Transition", "Inflammatory Response",
    "Interferon Gamma Response", "Interferon Alpha Response", "Allograft Rejection",
    "IL-6/JAK/STAT3 Signaling", "TNF-alpha Signaling via NF-kB"])].copy()
key = key.sort_values("NES")
fig, ax = plt.subplots(figsize=(7.2, 4.6))
colors = ["#3b7dd8" if v < 0 else "#d8603b" for v in key["NES"]]
ax.barh(key["Term"], key["NES"], color=colors, edgecolor="white")
ax.axvline(0, color="black", lw=0.8)
ax.set_xlabel("Normalized enrichment score (NES)")
ax.set_title("Figure 2. Hallmark pathway enrichment: Mut vs WT LUAD", fontsize=10, loc="left")
ax.grid(axis="x", ls=":", alpha=0.4)
fig.tight_layout()
fig.savefig(OUT / "Figure2_GSEA_NES.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------- Figure 4: Tier 1 priority ranking ----------
prio = pd.read_csv(RES / "drug_priority.csv")
prio = prio.sort_values("priority_score")
axis_map = {"GLS": "Glutamine–redox", "NFE2L2": "NRF2 detoxification", "NQO1": "NRF2 detoxification"}
labels = [f"{r.drug} → {r.target_symbol}" for r in prio.itertuples()]
fig, ax = plt.subplots(figsize=(7.2, 3.2))
bar_colors = ["#4c9f70" if r.target_symbol == "GLS" else "#8e6bbf" for r in prio.itertuples()]
ax.barh(labels, prio["priority_score"], color=bar_colors, edgecolor="white")
for i, r in enumerate(prio.itertuples()):
    ax.text(r.priority_score + 0.012, i, f"{r.priority_score:.4f}", va="center", fontsize=8)
ax.set_xlim(0, 0.85)
ax.set_xlabel("Weighted composite priority score")
ax.set_title("Figure 4. Tier 1 repurposing candidates and drug–target pairs", fontsize=10, loc="left")
ax.grid(axis="x", ls=":", alpha=0.4)
legend = [mpatches.Patch(color="#4c9f70", label="Glutamine–redox axis"),
          mpatches.Patch(color="#8e6bbf", label="NRF2 detoxification axis")]
ax.legend(handles=legend, frameon=False, loc="upper center", ncol=2,
          bbox_to_anchor=(0.5, -0.16), fontsize=8)
fig.tight_layout()
fig.savefig(OUT / "Figure4_priority_ranking.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------- Figure 3: STRING PPI network ----------
nodes = pd.read_csv(RES / "ppi_nodes.csv")
edges = pd.read_csv(RES / "ppi_edges.csv")
G = nx.Graph()
for r in nodes.itertuples():
    G.add_node(r.id, degree=r.degree)
for r in edges.itertuples():
    G.add_edge(r.source, r.target, score=r.combined_score)
highlight = {"GLS", "NFE2L2", "NQO1"}
pos = nx.spring_layout(G, seed=42, k=0.55, iterations=80)
deg = dict(nodes.set_index("id")["degree"])
fig, ax = plt.subplots(figsize=(7.4, 6.2))
nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.18, width=0.6)
others = [n for n in G.nodes if n not in highlight]
nx.draw_networkx_nodes(G, pos, ax=ax, nodelist=others, node_size=45,
                       node_color="#9db4c8", edgecolors="white", linewidths=0.4)
nx.draw_networkx_nodes(G, pos, ax=ax, nodelist=list(highlight), node_size=160,
                       node_color="#d8603b", edgecolors="black", linewidths=0.8)
labels = {n: n for n in highlight}
nx.draw_networkx_labels(G, pos, labels=labels, ax=ax, font_size=8, font_weight="bold")
ax.set_title("Figure 3. STRING PPI network of prioritized targets and anchor genes\n(combined score ≥400; 45 nodes, 430 edges)",
             fontsize=10, loc="left")
ax.axis("off")
fig.tight_layout()
fig.savefig(OUT / "Figure3_PPI_network.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------- Figure 1: workflow schematic ----------
fig, ax = plt.subplots(figsize=(7.6, 5.4))
ax.axis("off")
steps = [
    ("1. Cohort & grouping", "TCGA-LUAD n=501\nMut 130 vs WT 371\nSTK11/KEAP1/NFE2L2"),
    ("2. Transcriptomic phenotyping", "PyDESeq2 DE · Hallmark GSEA\nimmune/metabolic signatures\nadjusted Cox regression"),
    ("3. Target intersection & network", "drug–target ∩ disease–gene\nSTRING PPI (score ≥400)\ntopology + DE + enrichment"),
    ("4. Weighted ranking & tiers", "composite score\nfixed thresholds 0.45 / 0.60\nTier 1 shortlist"),
    ("5. Refinement & safety", "Vina docking\n27 ADMET-AI endpoints\nopenFDA FAERS reports"),
]
y = 0.92
for title, body in steps:
    box = mpatches.FancyBboxPatch((0.12, y - 0.13), 0.76, 0.13,
                                  boxstyle="round,pad=0.02", fc="#eef3f9", ec="#3b7dd8", lw=1)
    ax.add_patch(box)
    ax.text(0.15, y - 0.032, title, fontsize=9.5, fontweight="bold", va="center")
    ax.text(0.5, y - 0.092, body, fontsize=8, va="center", ha="center")
    if y > 0.2:
        ax.annotate("", xy=(0.5, y - 0.155), xytext=(0.5, y - 0.13),
                    arrowprops=dict(arrowstyle="-|>", color="#3b7dd8", lw=1.2))
    y -= 0.185
ax.set_title("Figure 1. Network-pharmacology computational repurposing workflow", fontsize=10, loc="left")
fig.tight_layout()
fig.savefig(OUT / "Figure1_workflow.png", dpi=300, bbox_inches="tight")
plt.close(fig)

print("Figures written to", OUT)
for f in sorted(OUT.iterdir()):
    print(" -", f.name)
