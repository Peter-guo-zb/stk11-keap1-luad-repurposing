"""
课题 A：B-4 药物侧 ChEMBL ID 回填（结构精确匹配）
方法：RDKit 标准化 SMILES -> ChEMBL molecule_structures__canonical_smiles 精确匹配，
      取首个命中 molecule_chembl_id；同时记录命中数 chembl_match_count 供人工核对。
说明：盐型/互变异构/立体化学标准化差异可能导致 0 命中（如 metformin/canagliflozin/atorvastatin），
      未命中留空，需人工按名称/同义词在 ChEMBL 核对，不编造 ID。
输入：data/drug_targets.csv（drug, smiles）
输出：回填 data/drug_targets.csv（molecule_chembl_id, chembl_match_count）
"""
from pathlib import Path
import urllib.request, urllib.parse, ssl, json
import pandas as pd
from rdkit import Chem

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"


def _match(op, smiles):
    std = Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
    url = ("https://www.ebi.ac.uk/chembl/api/data/molecule.json?molecule_structures__canonical_smiles="
           + urllib.parse.quote(std) + "&limit=5")
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with op.open(req, timeout=20) as r:
        m = json.loads(r.read()).get("molecules", [])
    return (m[0]["molecule_chembl_id"], len(m)) if m else (None, 0)


def main():
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    op = urllib.request.build_opener(
        urllib.request.ProxyHandler({}), urllib.request.HTTPSHandler(context=ctx))

    dg = pd.read_csv(DATA / "drug_targets.csv")
    mol_map, match_n = {}, {}
    for drug in dg["drug"].unique():
        smi = dg.loc[dg["drug"] == drug, "smiles"].iloc[0]
        cid, n = _match(op, smi)
        mol_map[drug], match_n[drug] = cid, n
        print(f"{drug:26s} -> {cid} (match={n})")

    dg["molecule_chembl_id"] = dg["drug"].map(mol_map)
    dg["chembl_match_count"] = dg["drug"].map(match_n)
    dg.to_csv(DATA / "drug_targets.csv", index=False)
    hit = sum(v is not None for v in mol_map.values())
    print(f"\n回填完成：{hit}/{len(mol_map)} 命中")


if __name__ == "__main__":
    main()
