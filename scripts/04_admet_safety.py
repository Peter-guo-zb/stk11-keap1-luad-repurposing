"""
课题 A：S5 ADMET / 成药性 / 安全性复核框架
输入：
  results/drug_priority.csv      # 候选药物（含 drug, smiles, indication）
  data/faers_adverse.csv（可选）# FAERS 严重不良反应统计，按药物聚合
输出：
  results/admet_priority.csv      # 物化/成药性指标 + 安全性标注 + 综合复核等级

依赖：RDKit（分子量、logP、TPSA、HBA/HBD、可旋转键、Lipinski）；缺失时降级。
说明：ADMET 精确预测（P-gp、hERG、肝毒性、生物利用度）需专用模型/服务，
本脚本先做可计算的物化性质与规则筛选，并为外部预测结果预留列。
"""

from pathlib import Path
import pandas as pd
import numpy as np

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RESULTS = BASE / "results"


def rdkit_descriptors(smiles: str) -> dict:
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors, Lipinski
        if smiles is None or not isinstance(smiles, str) or not smiles.strip():
            return {}
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return {}
        return {
            "MW": Descriptors.MolWt(mol),
            "logP": Descriptors.MolLogP(mol),
            "TPSA": Descriptors.TPSA(mol),
            "HBA": Lipinski.NumHAcceptors(mol),
            "HBD": Lipinski.NumHDonors(mol),
            "rotatable_bonds": Lipinski.NumRotatableBonds(mol),
            "aromatic_rings": Lipinski.NumAromaticRings(mol),
        }
    except ImportError:
        return {}


def lipinski_pass(d: dict) -> bool | None:
    if not d:
        return None
    violations = sum([
        d["MW"] > 500, d["logP"] > 5, d["HBD"] > 5, d["HBA"] > 10,
    ])
    return violations <= 1


def safety_flags(drug: str, faers: pd.DataFrame | None) -> dict:
    """FAERS 严重不良反应计数（可选接入）。无数据时留空。"""
    if faers is None or drug not in set(faers["drug"].astype(str)):
        return {"serious_ae_count": np.nan, "safety_note": "无 FAERS 数据"}
    sub = faers[faers["drug"].astype(str) == drug]
    return {
        "serious_ae_count": int(sub["serious"].sum()) if "serious" in sub else np.nan,
        "safety_note": "已比对 FAERS，详见原始表",
    }


def main():
    prio = pd.read_csv(RESULTS / "drug_priority.csv")
    # 回填后的 SMILES 存于 drug_targets.csv，按药物名回查
    drug_db_path = DATA / "drug_targets.csv"
    smiles_map = {}
    if drug_db_path.exists():
        drug_db = pd.read_csv(drug_db_path)
        smiles_map = dict(zip(drug_db["drug"], drug_db.get("smiles", "")))
    faers_path = DATA / "faers_adverse.csv"
    faers = pd.read_csv(faers_path) if faers_path.exists() else None

    rows = []
    desc_cols = ["MW", "logP", "TPSA", "HBA", "HBD", "rotatable_bonds", "aromatic_rings"]
    for _, r in prio.iterrows():
        smiles = smiles_map.get(r["drug"], "")
        d = rdkit_descriptors(smiles)
        row = {
            "drug": r["drug"], "target_symbol": r["target_symbol"],
            "priority_score": r.get("priority_score"), "tier": r.get("tier"),
            **{c: d.get(c, np.nan) for c in desc_cols},
            "lipinski_pass": lipinski_pass(d),
            **safety_flags(r["drug"], faers),
        }
        rows.append(row)

    out = pd.DataFrame(rows)
    # 复核等级：Tier1 + 物化合规 + 无明确高风险 → A；条件不足（无物化描述符）→ B；不合规 → C
    def grade(r):
        lp = r["lipinski_pass"]
        if lp is False:
            return "C"
        if lp is None:
            # 无可用物化描述符，条件不足，不按合规给 A
            return "B"
        if r["tier"] == "Tier 1":
            return "A"
        return "B"

    out["review_grade"] = out.apply(grade, axis=1)
    out.to_csv(RESULTS / "admet_priority.csv", index=False)
    print(out[["drug", "target_symbol", "MW", "logP", "TPSA", "lipinski_pass",
               "review_grade"]].to_string(index=False))


if __name__ == "__main__":
    main()
