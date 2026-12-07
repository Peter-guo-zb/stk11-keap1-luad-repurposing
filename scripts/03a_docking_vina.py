# -*- coding: utf-8 -*-
"""
S5 Vina 对接批处理（本地 Windows / Linux 通用；Vina 1.2.7 + RDKit/meeko）。

流程：
  1. 清洗受体 PDB：去水/altloc 保留 A/去非目标 HETATM（共晶配体/辅酶/离子）。
  2. meeko Polymer 生成刚性受体 PDBQT（纯 Python，免 ADFR/obabel）。
  3. RDKit + meeko 生成配体 3D 构象与 PDBQT。
  4. AutoDock Vina 1.2.7 对接，记录最佳结合能。

口袋中心取自共晶配体质心；盒子边长按配体延展 + 余量。
"""
from pathlib import Path
import subprocess, warnings, json
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
STRUCT = BASE / "data" / "structures"
OUT = BASE / "results" / "docking"
OUT.mkdir(parents=True, exist_ok=True)
# Vina 可执行：优先环境变量 VINA_BIN；缺省按 PATH 中的 `vina` 查找
import os
VINA = Path(os.environ.get("VINA_BIN", "vina"))

# (药物, 靶点, 受体PDB, 共晶配体, 链, SMILES, 口袋中心xyz, 盒子边长xyz)
PAIRS = [
    ("telaglenastat (CB-839)", "GLS", "4O7D", "ONL", None,
     "C1=CC=NC(=C1)CC(=O)NC2=NN=C(S2)CCCCC3=NN=C(C=C3)NC(=O)CC4=CC(=CC=C4)OC(F)(F)F",
     (18.91, -6.79, 64.08), (22, 22, 22)),
    ("dicoumarol", "NQO1", "8OK0", "PMS", "A",
     "C1=CC=C2C(=C1)C(=C(C(=O)O2)CC3=C(C4=CC=CC=C4OC3=O)O)O",
     (-12.50, -7.21, 45.76), (22, 22, 22)),
    ("canagliflozin", "AKT1", "3CQW", "CQW", None,
     "CC1=C(C=C(C=C1)C2C(C(C(C(O2)CO)O)O)O)CC3=CC=C(S3)C4=CC=C(C=C4)F",
     (5.99, 3.01, 17.34), (24, 24, 24)),
    ("sapanisertib (MLN0128)", "MTOR", "4DRI", "RAP", None,
     "CC(C)N1C2=NC=NC(=C2C(=N1)C3=CC4=C(C=C3)OC(=N4)N)N",
     (35.51, 49.95, 36.03), (26, 26, 26)),
]

# 保留在受体中的非标准残基（辅酶/辅因子）；其余 HETATM 删除
KEEP_HET = {"FAD", "FADH", "NAD", "NADP", "HEM", "MG", "MN", "ZN", "CL", "K", "NA"}
# 侧链被翻译后修饰、meeko 模板不识别的标准残基（磷酸化残基等），整残基剔除
DROP_RESNAME = {"TPO", "SEP", "PTR"}


def _residue_key(line: str) -> str:
    return f"{line[21].strip()}:{line[22:26].strip()}"


def clean_receptor(pdb_in: Path, pdb_out: Path, keep_chain: str = None):
    """去水、altloc 取 A、剔除目标口袋无关 HETATM；剔除主链不完整的截端残基。"""
    raw = []
    for line in pdb_in.read_text().splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        resname = line[17:20].strip()
        chain = line[21].strip()
        if resname in DROP_RESNAME:
            continue
        if resname == "HOH":
            continue
        altloc = line[16].strip()
        if altloc and altloc != "A":
            continue
        if keep_chain and chain != keep_chain:
            continue
        if line.startswith("HETATM") and resname not in KEEP_HET:
            continue
        raw.append(line)

    # 按残基统计主链必需原子（N/CA/C/O），缺失则整残基剔除
    backbone = {"N", "CA", "C", "O"}
    by_res = {}
    for line in raw:
        if line.startswith("ATOM"):
            atom = line[12:16].strip()
            by_res.setdefault(_residue_key(line), set()).add(atom)
    bad = {k for k, atoms in by_res.items() if not backbone.issubset(atoms)}

    lines = [ln for ln in raw if not (ln.startswith("ATOM") and _residue_key(ln) in bad)]
    pdb_out.write_text("\n".join(lines) + "\n")


def prepare_receptor(pdb_clean: Path, pdbqt_out: Path) -> bool:
    from meeko import Polymer, PDBQTWriterLegacy, MoleculePreparation
    mk = MoleculePreparation()
    poly = Polymer.from_pdb_file(str(pdb_clean), mk_prep=mk,
                                 allow_bad_res=True, default_altloc="A")
    out = PDBQTWriterLegacy.write_from_polymer(poly)
    if isinstance(out, tuple):
        out = out[0]
    # 过滤原子类型为 None 的行（meeko 容错删除残基后的残留原子）
    kept = [ln for ln in out.splitlines()
            if not ln.startswith(("ATOM", "HETATM")) or len(ln) > 77]
    out = "\n".join(kept)
    pdbqt_out.write_text(out)
    return out.count("ATOM") > 0


def prepare_ligand(smiles: str, pdbqt_out: Path) -> bool:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if mol is None:
        return False
    AllChem.EmbedMolecule(mol, randomSeed=42)
    AllChem.MMFFOptimizeMolecule(mol)
    prep = MoleculePreparation()
    setup = prep.prepare(mol)
    pdbqt, ok, err = PDBQTWriterLegacy.write_string(setup[0])
    if not ok:
        print("  [WARN] 配体 PDBQT 失败:", err)
        return False
    pdbqt_out.write_text(pdbqt)
    return True


def main():
    rows = []
    for drug, target, pdb, lig, chain, smiles, center, size in PAIRS:
        rec_pdb = OUT / f"{target}_clean.pdb"
        rec_pdbqt = OUT / f"{target}_receptor.pdbqt"
        lig_pdbqt = OUT / f"{drug}_{target}_ligand.pdbqt"
        dock_out = OUT / f"{drug}_{target}_dock.pdbqt"

        clean_receptor(STRUCT / f"{pdb}.pdb", rec_pdb, keep_chain=chain)
        if not prepare_receptor(rec_pdb, rec_pdbqt):
            rows.append(dict(drug=drug, target=target, receptor=pdb, status="SKIPPED",
                             note="受体 PDBQT 准备失败", binding_kcal_mol=np.nan))
            continue
        if not prepare_ligand(smiles, lig_pdbqt):
            rows.append(dict(drug=drug, target=target, receptor=pdb, status="SKIPPED",
                             note="配体准备失败", binding_kcal_mol=np.nan))
            continue

        cmd = [
            str(VINA), "--receptor", str(rec_pdbqt), "--ligand", str(lig_pdbqt),
            "--center_x", f"{center[0]:.2f}", "--center_y", f"{center[1]:.2f}",
            "--center_z", f"{center[2]:.2f}",
            "--size_x", str(size[0]), "--size_y", str(size[1]), "--size_z", str(size[2]),
            "--out", str(dock_out), "--seed", "42", "--exhaustiveness", "8",
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        kcal = np.nan
        status = "FAILED"
        note = ""
        if res.returncode == 0:
            for line in res.stdout.splitlines():
                parts = line.split()
                if len(parts) >= 2 and parts[0] == "1" and "kcal" in res.stdout:
                    try:
                        kcal = float(parts[1]); status = "DOCKED"
                    except ValueError:
                        pass
            if status != "DOCKED":
                note = "未解析到结合能"
        else:
            note = res.stderr.strip()[:160]
        print(f"[{status}] {drug} -> {target} ({pdb}) = {kcal}")
        rows.append(dict(drug=drug, target=target, receptor=pdb, status=status,
                         binding_kcal_mol=kcal, note=note,
                         center=";".join(f"{x:.2f}" for x in center),
                         box=";".join(str(x) for x in size)))

    df = pd.DataFrame(rows)
    # 列名与 03_docking_batch / 下游读取统一为 target_symbol（C-4）
    df = df.rename(columns={"target": "target_symbol"})
    df.to_csv(BASE / "results" / "docking_summary.csv", index=False)
    print("\n=== 汇总 ===")
    print(df[["drug", "target_symbol", "status", "binding_kcal_mol", "note"]].to_string(index=False))


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    main()
