# -*- coding: utf-8 -*-
"""
课题 A：S5 受体结构检索（RCSB PDB）。

按 UniProt accession 检索优先靶点的人源实验结构（X-ray/冷冻电镜），抓取
方法、分辨率、共晶配体、物种、实体描述等元数据，按"有共晶配体 + 低分辨率"
排序，落表 results/receptor_candidates.csv，供人工挑选后下载到
data/structures/<TARGET>.pdb 并在 03_docking_batch.py 配置 POCKET 口袋坐标。

注意：
  - RCSB 检索不支持 gene_name 属性，必须用 UniProt accession（已逐条核对）。
  - NFE2L2(NRF2) 仅有 KEAP1 结合的 ETGE/Neh2 肽段结构，无全长药物口袋型晶体。
  - MTOR 常为 mTORC1/2 复合物；PRKAA1 为 AMPK 催化亚基。
  - 本脚本只检索与记录元数据，不自动下载受体 PDB。

依赖：requests、pandas。
"""

from pathlib import Path
import time
import requests
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
RESULTS = BASE / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{pdb}"
ENTITY_URL = "https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{entity}"

# 靶点 -> UniProt accession（人源，2026-12-06 经 UniProt 核对）
ACC = {
    "NFE2L2": "Q16236",
    "GLS": "O94925",   # 肾小球型谷氨酰胺酶 KGA；GLS2 为 Q9UIJ7，不在本队列
    "NQO1": "P15559",
    "AKT1": "P31749",
    "MTOR": "P42345",
    "PRKAA1": "Q13131",
}

HEADERS = {"Accept": "application/json"}


def search_accession(acc: str, rows: int = 30) -> list:
    q = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers"
                             ".reference_sequence_identifiers.database_accession",
                "operator": "exact_match",
                "value": acc,
            },
        },
        "return_type": "polymer_entity",
        "request_options": {
            "results_content_type": ["experimental"],
            "sort": [{"sort_by": "score", "direction": "desc"}],
            "paginate": {"start": 0, "rows": rows},
        },
    }
    try:
        r = requests.post(SEARCH_URL, json=q, headers=HEADERS, timeout=20)
        if r.status_code != 200:
            return []
        return [x["identifier"] for x in r.json().get("result_set", [])]
    except Exception as e:  # noqa: BLE001
        print(f"[WARN] {acc} 检索失败: {e}")
        return []


def fetch_json(url: str) -> dict:
    try:
        r = requests.get(url, headers=HEADERS, timeout=20)
        return r.json() if r.status_code == 200 else {}
    except Exception:  # noqa: BLE001
        return {}


def main():
    rows = []
    for gene, acc in ACC.items():
        ids = search_accession(acc)
        print(f"[{gene}] {acc} 命中实体 {len(ids)}")
        for ident in ids:
            pdb, ent = ident.split("_")
            entry = fetch_json(ENTRY_URL.format(pdb=pdb))
            entity = fetch_json(ENTITY_URL.format(pdb=pdb, entity=ent))
            time.sleep(0.12)

            info = entry.get("rcsb_entry_info", {})
            exptl = entry.get("exptl", [{}])
            method = exptl[0].get("method", "") if exptl else ""
            res = info.get("resolution_combined", [None])
            res = res[0] if isinstance(res, list) and res else res
            ligands = info.get("nonpolymer_bound_components", []) or []
            desc = entity.get("rcsb_polymer_entity", {}).get("pdbx_description", "")
            src = entity.get("rcsb_entity_source_organism", [{}])
            organism = src[0].get("ncbi_scientific_name", "") if src else ""

            rows.append({
                "target": gene,
                "uniprot": acc,
                "pdb": pdb,
                "entity": ent,
                "method": method,
                "resolution_angstrom": res,
                "organism": organism,
                "description": desc,
                "ligand_count": len(ligands),
                "ligand_components": ";".join(ligands),
                "deposited": entry.get("rcsb_accession_info", {}).get("deposit_date", ""),
            })
        time.sleep(0.3)

    df = pd.DataFrame(rows)
    if not df.empty:
        df["has_ligand"] = df["ligand_count"] > 0
        df = df.sort_values(["target", "has_ligand", "resolution_angstrom"],
                            ascending=[True, False, True])
    df.to_csv(RESULTS / "receptor_candidates.csv", index=False)
    print(f"\n候选结构已写入 results/receptor_candidates.csv，共 {len(df)} 条")
    for gene in ACC:
        sub = df[df["target"] == gene] if len(df) else df
        if len(sub):
            lig = sub[sub["has_ligand"]]
            top = (lig.iloc[0] if len(lig) else sub.iloc[0])
            print(f"  {gene}: 最佳候选 {top['pdb']} ({top['method']}, "
                  f"res={top['resolution_angstrom']}, ligands={top['ligand_count']})")
        else:
            print(f"  {gene}: 无实验结构命中（需用 AlphaFold 模型）")


if __name__ == "__main__":
    main()
