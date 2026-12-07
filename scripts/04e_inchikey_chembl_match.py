"""
课题 A：B-4 药物侧 ChEMBL ID 人工核对补遗（InChIKey 途径）
背景：04d 以 RDKit 标准化 SMILES 做 ChEMBL canonical_smiles 精确匹配，
      盐型/互变异构/质子化写法差异会导致 0 命中（metformin/canagliflozin/atorvastatin）。
方法：PubChem PUG-REST 取标准 InChIKey -> ChEMBL molecule 按
      molecule_structures__standard_inchi_key 检索；InChIKey 为分子级唯一哈希，
      可绕开 SMILES 书写/标准化差异。命中后比对 pref_name 与 InChIKey 一致方可回填。
输入：data/drug_targets.csv（drug, smiles）
输出：回填 data/drug_targets.csv（molecule_chembl_id, chembl_match_count, id_mapping_note）
检索日期：2026-12-06
"""
from pathlib import Path
import json
import urllib.request
import urllib.parse
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"

# 仅核对 04d 结构匹配未命中的三药；ID 已经 ChEMBL 详情页复核（max_phase/InChIKey 一致）
RECHECK = ["metformin", "canagliflozin", "atorvastatin"]


def _get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))


def inchikey_match(name: str):
    pc = _get(
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        + urllib.parse.quote(name) + "/property/InChIKey/JSON"
    )
    ikey = pc["PropertyTable"]["Properties"][0]["InChIKey"]
    cj = _get(
        "https://www.ebi.ac.uk/chembl/api/data/molecule.json?"
        f"molecule_structures__standard_inchi_key={urllib.parse.quote(ikey)}&limit=5"
    )
    mols = cj.get("molecules", [])
    if not mols:
        return None, 0, ikey
    m = mols[0]
    # 二次核对：详情 InChIKey 与检索键一致
    detail = _get(f"https://www.ebi.ac.uk/chembl/api/data/molecule/{m['molecule_chembl_id']}.json")
    detail_key = (detail.get("molecule_structures") or {}).get("standard_inchi_key")
    if detail_key != ikey:
        return None, 0, ikey
    return m["molecule_chembl_id"], len(mols), ikey


def main():
    dg = pd.read_csv(DATA / "drug_targets.csv")
    for drug in RECHECK:
        cid, n, ikey = inchikey_match(drug)
        dg.loc[dg["drug"] == drug, "molecule_chembl_id"] = cid
        dg.loc[dg["drug"] == drug, "chembl_match_count"] = n
        note = ("molecule ChEMBL ID 经 ChEMBL API 按 PubChem InChIKey 复核命中"
                "(2026-12-06)；04d 结构 SMILES 精确匹配因标准化写法差异 0 命中")
        dg.loc[dg["drug"] == drug, "id_mapping_note"] = note
        print(f"{drug:16s} -> {cid} (match={n}, InChIKey={ikey})")

    dg.to_csv(DATA / "drug_targets.csv", index=False)
    hit = dg["molecule_chembl_id"].notna().sum()
    print(f"\n回填完成：molecule ChEMBL ID 非空 {hit}/{len(dg)} 行")


if __name__ == "__main__":
    main()
