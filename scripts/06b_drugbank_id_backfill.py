# -*- coding: utf-8 -*-
"""
06b_drugbank_id_backfill.py
B-4：回填 drug_targets.csv 的 DrugBank ID。

来源与核对方式
--------------
- go.drugbank.com 站内搜索（https://go.drugbank.com/search?q=<通用名>），
  取 Best match 药物详情页 URL 中的 DB 编号；检索日期 2026-12-06。
- 9/10 药命中；brusatol 为苦木素类天然产物，DrugBank 未收录，留空标注。
- 本脚本仅做本地回填与注释同步；编号来自浏览器逐条人工核对，非批量开放 API。

输入：data/drug_targets.csv
输出：原地更新 drugbank_id、id_mapping_note 两列（其余列不动）。
"""
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DT = ROOT / "data" / "drug_targets.csv"

# drug -> DrugBank ID（空串表示未收录）
DB_MAP = {
    "metformin":               "DB00331",
    "canagliflozin":           "DB08907",
    "brusatol":                "",
    "simvastatin":             "DB00641",
    "atorvastatin":            "DB01076",
    "celecoxib":               "DB00482",
    "hydroxychloroquine":      "DB01611",
    "telaglenastat (CB-839)":  "DB15232",
    "sapanisertib (MLN0128)":  "DB11836",
    "dicoumarol":              "DB00266",
}


def main() -> None:
    df = pd.read_csv(DT, dtype=str).fillna("")

    for i, row in df.iterrows():
        drug = row["drug"].strip()
        if drug in DB_MAP:
            df.at[i, "drugbank_id"] = DB_MAP[drug]

        # 同步映射说明，消除“待回填”旧表述
        db_note = "DrugBank ID 经 go.drugbank.com 站内搜索 Best match 核对回填(2026-12-06)"
        ch_note = "molecule ChEMBL ID 见 molecule_chembl_id 列(未命中留空)"
        if row["chembl_target_id"].strip():
            df.at[i, "id_mapping_note"] = (
                f"靶点 ChEMBL ID 已核对(EBI, 按 UniProt)；{db_note}；{ch_note}"
            )
        else:
            df.at[i, "id_mapping_note"] = f"{db_note}；{ch_note}"

    df.to_csv(DT, index=False, encoding="utf-8")

    print(f"records: {len(df)}; drugbank_id 非空: {(df['drugbank_id'] != '').sum()}")
    for _, r in df[["drug", "drugbank_id"]].drop_duplicates("drug").iterrows():
        print(f"  {r['drug']:28s} -> {r['drugbank_id'] or '(未收录)'}")


if __name__ == "__main__":
    main()
