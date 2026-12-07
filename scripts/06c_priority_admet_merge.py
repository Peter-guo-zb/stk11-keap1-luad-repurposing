# -*- coding: utf-8 -*-
"""
06c_priority_admet_merge.py
C-5 收尾：将 ADMET-AI 模型安全分与 DrugBank ID 并入主排序表 drug_priority.csv。

口径声明
--------
- 原 `safety_score=0.5` 为排序时的中性占位快照，**保留不动**；综合 `priority_score`
  与 `tier` 不重算，主排序结论保持可追溯。
- 新增 `admetai_*` 列为模型代理分（非实测毒性），仅作安全性旁证，未回代排序加权。
- DrugBank ID 从 data/drug_targets.csv 回填；brusatol 无 DB 条目，留空。

输入：results/drug_priority.csv, results/admet_safety_summary.csv, data/drug_targets.csv
输出：原地更新 results/drug_priority.csv（新增模型分附加列与 drugbank_id）。
"""
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
priority_path = RES / "drug_priority.csv"
summary_path = RES / "admet_safety_summary.csv"
target_path = ROOT / "data" / "drug_targets.csv"

# 模型分附加列：summary 列名 -> 主表新列名
SAFETY_COLS = {
    "safety_score": "admetai_safety_score",
    "risk_core": "risk_core",
    "risk_flags": "risk_flags",
    "hERG": "hERG",
    "DILI": "DILI",
    "AMES": "AMES",
    "Pgp_Broccatelli": "Pgp_substrate",
    "BBB_Martins": "BBB_penetration",
    "Bioavailability_Ma": "bioavailability",
    "QED": "qed",
    "serious_ae_count": "faers_serious",
    "death_count": "faers_death",
}


def main() -> None:
    pri = pd.read_csv(priority_path, dtype=str).fillna("")
    summary = pd.read_csv(summary_path, dtype=str).fillna("")
    targets = pd.read_csv(target_path, dtype=str).fillna("")

    sb = summary.set_index("drug")
    db_map = targets.drop_duplicates("drug").set_index("drug")["drugbank_id"].to_dict()

    for new_col in SAFETY_COLS.values():
        if new_col not in pri.columns:
            pri[new_col] = ""

    for i, row in pri.iterrows():
        drug = row["drug"].strip()
        # 回填 DrugBank ID
        if not row["drugbank_id"].strip() and drug in db_map:
            pri.at[i, "drugbank_id"] = db_map[drug]
        # 并入模型安全分
        if drug in sb.index:
            s = sb.loc[drug]
            for src, dst in SAFETY_COLS.items():
                pri.at[i, dst] = s[src]

    pri.to_csv(priority_path, index=False, encoding="utf-8")

    show = ["drug", "drugbank_id", "admetai_safety_score", "risk_core",
            "risk_flags", "priority_score", "tier"]
    print(pri[show].to_string(index=False))


if __name__ == "__main__":
    main()
