# -*- coding: utf-8 -*-
"""
S4 PPI 网络构建与拓扑排序 —— 课题A STK11/KEAP1 共突变 LUAD 免疫荒漠重定位

流程：
  1. 汇总候选节点：S2 差异靶点（de_mut_vs_wt.csv，padj<阈值）∪ 锚点基因清单；
  2. 经 STRING v12 API（species=9606）拉取节点间互作边表（combined score 阈值可配）；
  3. 用 networkx 计算拓扑指标：degree、betweenness、closeness、eigenvector、k-core；
  4. 输出可直接导入 Cytoscape 的节点表 / 边表，以及供 02 排序脚本复用的
     network_topology.csv。

输入（缺省时降级）：
  results/de_mut_vs_wt.csv   : 索引=基因 symbol，列含 padj, log2FC
  data/anchor_genes.csv       : 可选，单列 target_symbol 锚点基因
输出：
  results/ppi_edges.csv        STRING 边表（Cytoscape 导入：source,target,score,...）
  results/ppi_nodes.csv       节点表（含拓扑指标，Cytoscape 导入：id,degree,...）
  results/network_topology.csv 供 02_intersection_network_ranking.py 复用
  results/network_provenance.csv 数据库版本/检索日期/参数

依赖：pandas numpy networkx（标准库 urllib 访问 STRING，不强制 requests）。
说明：STRING 边为置信度共作证据，不等同于直接物理结合；拓扑分仅作排序先验，
最终候选仍需 S5 对接与湿实验验证。
"""

from pathlib import Path
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd
import networkx as nx

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RESULTS = BASE / "results"
for d in (DATA, RESULTS):
    d.mkdir(parents=True, exist_ok=True)

STRING_API = "https://string-db.org/api/tsv/network"
SPECIES = 9606
REQUIRED_SCORE = 400          # STRING combined score 阈值（0-1000）
DE_PADJ_CUTOFF = 0.05
DE_LFC_CUTOFF = 0.0
RETRIEVAL_DATE = time.strftime("%Y-%m-%d")

_OPENER = urllib.request.build_opener(urllib.request.ProxyHandler({}))


# ---------------------------------------------------------------------------
# 1. 候选节点集合
# ---------------------------------------------------------------------------
def load_anchor_genes() -> list[str]:
    """锚点基因（与 02 清单一致）；若存在 anchor_genes.csv 则以文件为准。"""
    anchor_path = DATA / "anchor_genes.csv"
    if anchor_path.exists():
        df = pd.read_csv(anchor_path)
        col = next((c for c in df.columns if "symbol" in c.lower() or "target" in c.lower()), df.columns[0])
        return df[col].dropna().astype(str).tolist()
    return [
        # 驱动/抑癌
        "STK11", "KEAP1", "NFE2L2", "KRAS", "TP53",
        # 先天免疫 / 干扰素
        "STING1", "IFIH1", "IRF3", "IRF7", "STAT1", "IFNG", "IFNA1",
        "HLA-A", "HLA-B", "HLA-C", "B2M", "JAK1", "JAK2",
        # 检查点 / 浸润
        "CD274", "PDCD1", "CTLA4", "LAG3", "TIGIT", "HAVCR2",
        "CD8A", "CD4", "FOXP3", "CD68", "CD163", "MSR1", "S100A8", "S100A9",
        # 代谢 / 氧化还原
        "GLS", "GLUD1", "SLC1A5", "SLC7A5", "SLC7A11", "GCLC", "GCLM",
        "NQO1", "HMOX1", "AKT1", "MTOR", "PRKAA1", "SREBF1",
    ]


def load_de_targets() -> tuple[list[str], pd.DataFrame]:
    de_path = RESULTS / "de_mut_vs_wt.csv"
    if not de_path.exists():
        print("[S4] 未发现 de_mut_vs_wt.csv，仅用锚点基因建网。")
        return [], pd.DataFrame()
    de = pd.read_csv(de_path, index_col=0)
    if "padj" not in de.columns:
        print("[S4] DE 表缺 padj 列，跳过差异节点筛选。")
        return [], de
    hits = de[(de["padj"] < DE_PADJ_CUTOFF) &
              (de["log2FC"].abs() > DE_LFC_CUTOFF)].index.astype(str).tolist()
    print(f"[S4] DE 命中节点 {len(hits)}（padj<{DE_PADJ_CUTOFF}）")
    return hits, de


def collect_nodes() -> tuple[list[str], pd.DataFrame]:
    anchors = load_anchor_genes()
    de_hits, de = load_de_targets()
    nodes = sorted(set(anchors + de_hits))
    print(f"[S4] 入网节点总数: {len(nodes)}（锚点 {len(anchors)} + DE {len(de_hits)}）")
    return nodes, de


# ---------------------------------------------------------------------------
# 2. STRING 边表
# ---------------------------------------------------------------------------
def fetch_string_edges(nodes: list[str]) -> pd.DataFrame:
    if not nodes:
        return pd.DataFrame(columns=["source", "target", "score"])
    # STRING 单次标识符有限制，分批 200 个
    edges = []
    for i in range(0, len(nodes), 200):
        batch = nodes[i:i + 200]
        params = {
            "identifiers": "\n".join(batch),
            "species": SPECIES,
            "required_score": REQUIRED_SCORE,
            "network_type": "functional",
        }
        url = STRING_API + "?" + urllib.parse.urlencode(params)
        last_err = None
        for attempt in range(4):
            try:
                with _OPENER.open(url, timeout=40) as r:
                    body = r.read().decode("utf-8", "ignore")
                break
            except Exception as e:  # noqa: BLE001
                last_err = e
                time.sleep(1.5 * (attempt + 1))
        else:
            print(f"[WARN] STRING 批次 {i} 失败: {last_err}")
            continue
        from io import StringIO
        tsv = pd.read_csv(StringIO(body), sep="\t")
        if tsv.empty:
            continue
        tsv = tsv.rename(columns={
            "preferredName_A": "source", "preferredName_B": "target",
            "score": "combined_score",
        })
        keep = ["source", "target", "combined_score"]
        keep = [c for c in keep if c in tsv.columns]
        edges.append(tsv[keep])
    if not edges:
        return pd.DataFrame(columns=["source", "target", "combined_score"])
    edges = pd.concat(edges, ignore_index=True)
    # 去重（无向）
    edges["_k"] = edges.apply(lambda r: tuple(sorted((r["source"], r["target"]))), axis=1)
    edges = edges.drop_duplicates("_k").drop(columns="_k")
    edges.to_csv(RESULTS / "ppi_edges.csv", index=False)
    print(f"[S4] STRING 边数: {len(edges)}")
    return edges


# ---------------------------------------------------------------------------
# 3. 拓扑指标
# ---------------------------------------------------------------------------
def compute_topology(nodes: list[str], edges: pd.DataFrame) -> pd.DataFrame:
    G = nx.Graph()
    G.add_nodes_from(nodes)
    if not edges.empty:
        for _, r in edges.iterrows():
            G.add_edge(r["source"], r["target"],
                       weight=float(r.get("combined_score", 400)) / 1000.0)

    # 连通分量内才计算介数/接近性；孤立节点置 0
    deg = dict(G.degree())
    try:
        bet = nx.betweenness_centrality(G, weight=None)
    except Exception:  # noqa: BLE001
        bet = {n: 0.0 for n in G.nodes}
    try:
        clo = nx.closeness_centrality(G)
    except Exception:  # noqa: BLE001
        clo = {n: 0.0 for n in G.nodes}
    try:
        eig = nx.eigenvector_centrality(G, max_iter=1000, weight="weight")
    except Exception:  # noqa: BLE001
        eig = {n: 0.0 for n in G.nodes}
    kcore = nx.core_number(G)

    topo = pd.DataFrame({
        "target_symbol": list(G.nodes),
        "degree": [deg[n] for n in G.nodes],
        "betweenness": [bet[n] for n in G.nodes],
        "closeness": [clo[n] for n in G.nodes],
        "eigenvector": [eig[n] for n in G.nodes],
        "kcore": [kcore[n] for n in G.nodes],
    })
    # 节点在网络中的状态
    topo["in_network"] = topo["degree"] > 0
    topo = topo.sort_values(["degree", "betweenness"], ascending=False).reset_index(drop=True)
    topo.to_csv(RESULTS / "network_topology.csv", index=False)

    # Cytoscape 节点表（id 列名对齐导入）
    nodes_cy = topo.rename(columns={"target_symbol": "id"})
    nodes_cy.to_csv(RESULTS / "ppi_nodes.csv", index=False)
    print(f"[S4] 拓扑表完成：连通节点 {int(topo['in_network'].sum())}/{len(topo)}")
    return topo


def write_provenance(n_nodes: int, n_edges: int):
    prov = pd.DataFrame([{
        "item": "ppi_network",
        "source": "STRING DB API (functional network, species=Homo sapiens 9606)",
        "required_score": REQUIRED_SCORE,
        "retrieved_date": RETRIEVAL_DATE,
        "n_nodes": n_nodes,
        "n_edges": n_edges,
        "note": "combined score 为证据置信度；拓扑指标仅作排序先验",
    }])
    prov.to_csv(RESULTS / "network_provenance.csv", index=False)


def main():
    nodes, de = collect_nodes()
    edges = fetch_string_edges(nodes)
    topo = compute_topology(nodes, edges)
    write_provenance(len(nodes), len(edges))
    print("[S4] 完成：ppi_edges.csv / ppi_nodes.csv / network_topology.csv")
    print("\nTop 10 枢纽节点：")
    print(topo.head(10)[["target_symbol", "degree", "betweenness", "kcore"]].to_string(index=False))


if __name__ == "__main__":
    main()
