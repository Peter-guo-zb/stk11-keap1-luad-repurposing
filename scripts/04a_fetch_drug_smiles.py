# -*- coding: utf-8 -*-
"""
S5 前置：从 PubChem PUG-REST 按药物通用名回填 Canonical/Connectivity SMILES。

读取 data/drug_targets.csv，补齐 smiles 列；查不到的留空并在 _smiles_status 标注。
结果回写 data/drug_targets.csv；查询记录写入 results/smiles_provenance.csv。
"""

from pathlib import Path
import json
import re
import time
import urllib.parse
import urllib.request
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RESULTS = BASE / "results"

# 药物通用名 -> PubChem 检索名（括号内为代号，不作为检索词）。
# 显式 ALIAS 优先；未登记的含括号药名走下方 _search_name 兜底剥离括号。
ALIAS = {
    "telaglenastat (CB-839)": "telaglenastat",
    "sapanisertib (MLN0128)": "sapanisertib",
}


def _search_name(name: str) -> str:
    """确定 PubChem 检索词：ALIAS 显式覆盖优先；否则剥离尾部括号代号/商品名。"""
    if name in ALIAS:
        return ALIAS[name]
    return re.sub(r"\s*\(.*\)\s*$", "", str(name)).strip()


def fetch_smiles(name: str) -> tuple[str, str]:
    """返回 (smiles, status)；status: ok / not_found / error。"""
    q = _search_name(name)
    url = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
           f"{urllib.parse.quote(q)}/property/CanonicalSMILES,ConnectivitySMILES/JSON")
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    try:
        req = urllib.request.Request(url, headers={"Accept": "application/json"})
        with opener.open(req, timeout=20) as r:
            d = json.loads(r.read())
        props = d["PropertyTable"]["Properties"][0]
        smi = props.get("CanonicalSMILES") or props.get("ConnectivitySMILES") or ""
        return smi, "ok" if smi else "not_found"
    except Exception as e:  # noqa: BLE001
        return "", f"error: {str(e)[:80]}"


def main():
    drug_path = DATA / "drug_targets.csv"
    drug = pd.read_csv(drug_path)
    if "smiles" not in drug.columns:
        drug["smiles"] = ""
    if "_smiles_status" not in drug.columns:
        drug["_smiles_status"] = ""

    records = []
    for name in drug["drug"].unique():
        smi, status = fetch_smiles(name)
        drug.loc[drug["drug"] == name, "smiles"] = smi
        drug.loc[drug["drug"] == name, "_smiles_status"] = status
        records.append({"drug": name, "smiles": smi, "status": status,
                        "source": "PubChem PUG-REST", "fetched": time.strftime("%Y-%m-%d")})
        print(f"{name:28s} {status}")
        time.sleep(0.4)

    drug.to_csv(drug_path, index=False)
    pd.DataFrame(records).to_csv(RESULTS / "smiles_provenance.csv", index=False)
    print(f"[S5] SMILES 回填完成：{drug['smiles'].astype(bool).sum()}/{drug['drug'].nunique()} 命中")


if __name__ == "__main__":
    main()
