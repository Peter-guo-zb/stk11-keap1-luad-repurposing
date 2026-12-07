# -*- coding: utf-8 -*-
"""
课题 A：S5 分子对接批处理（AutoDock Vina 1.2.7 + RDKit/meeko 配体准备）。

⚠️ 历史骨架（C-4）：本脚本保留作流程参考；正式对接产物由 `03a_docking_vina.py` 实跑。
   两脚本输出列名已统一为 `target_symbol`，请勿混用覆盖同一 `docking_summary.csv`。

输入：
  results/drug_priority.csv      S4 排序候选（drug, target_symbol, tier, priority_score）
  data/drug_targets.csv          回填后的 SMILES
  data/structures/<TARGET>.pdb   受体结构（PDB 晶体或 AlphaFold 模型，需自备/下载）
输出：
  results/docking_summary.csv     每个药物-靶点对的最佳结合能、状态与备注

工具状态（2026-12-06）：
  - Vina 1.2.7 可执行：通过环境变量 VINA_BIN 指定，或要求 `vina` 在 PATH 中
  - RDKit 2026.9.3、meeko 0.8.0 已装（配体 3D 生成 + PDBQT 准备）
  - Open Babel / ADFR 未装；受体预处理在无 obabel 时降级（仅做去水/加氢占位），
    正式对接前建议用 ADFR prepare_receptor 或 obabel 生成受体 PDBQT。

口袋坐标（center xyz, box size xyz）：无共晶配体/结构信息时留空，脚本跳过对接。
"""

from pathlib import Path
import subprocess
import pandas as pd
import numpy as np

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RESULTS = BASE / "results"
STRUCT = DATA / "structures"
STRUCT.mkdir(parents=True, exist_ok=True)

# Vina 可执行路径（优先环境变量 VINA_BIN；缺省按 PATH 中的 `vina` 查找）
VINA_BIN = Path(__import__("os").environ.get("VINA_BIN", "vina"))

# 靶点口袋坐标；无结构信息时留空，脚本跳过对接
POCKET = {
    # "AKT1":   {"center": (0, 0, 0), "size": (20, 20, 20)},
    # "NFE2L2": {"center": (0, 0, 0), "size": (20, 20, 20)},
}


def which(cmd: str) -> bool:
    from shutil import which
    return which(cmd) is not None


def prepare_ligand(smiles: str, ligand_pdbqt: Path) -> bool:
    """RDKit 生成 3D 构象 + meeko 导出配体 PDBQT。"""
    if not smiles or not isinstance(smiles, str) or not smiles.strip():
        return False
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from meeko import MoleculePreparation, PDBQTWriterLegacy

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return False
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(mol)
        prep = MoleculePreparation()
        mol_setup = prep.prepare(mol)
        pdbqt_str, ok, err = PDBQTWriterLegacy.write_string(mol_setup[0])
        if not ok:
            print(f"[WARN] PDBQT 导出失败: {err}")
            return False
        ligand_pdbqt.write_text(pdbqt_str)
        return True
    except Exception as e:  # noqa: BLE001
        print(f"[WARN] 配体准备失败: {e}")
        return False


def prepare_receptor(raw_pdb: Path, prepared_pdbqt: Path) -> bool:
    """受体预处理：优先 ADFR/obabel；缺失时返回 False（不伪造 PDBQT）。"""
    if which("prepare_receptor"):
        subprocess.run(["prepare_receptor", "-r", str(raw_pdb), "-o", str(prepared_pdbqt),
                        "-A", "checkhydrogens"], check=True)
        return True
    if which("obabel"):
        subprocess.run(["obabel", str(raw_pdb), "-O", str(prepared_pdbqt),
                        "-h", "--partialcharge", "gasteiger"], check=True)
        return True
    return False


def dock_one(target: str, drug: str, smiles: str, out_dir: Path) -> dict:
    row = {"drug": drug, "target_symbol": target, "binding_kcal_mol": np.nan,
           "status": "SKIPPED", "note": ""}
    raw_pdb = STRUCT / f"{target}.pdb"
    if not raw_pdb.exists():
        row["note"] = "受体结构缺失（待下载 PDB/AlphaFold）"
        return row
    if target not in POCKET:
        row["note"] = "口袋坐标未配置"
        return row
    if not VINA_BIN.exists():
        row["note"] = "未安装 AutoDock Vina"
        return row

    prep_r = out_dir / f"{target}_receptor.pdbqt"
    prep_l = out_dir / f"{drug}_{target}_ligand.pdbqt"
    if not prepare_receptor(raw_pdb, prep_r):
        row["note"] = "受体预处理工具缺失（ADFR/obabel）"
        return row
    if not prepare_ligand(smiles, prep_l):
        row["note"] = "配体预处理失败"
        return row

    pocket = POCKET[target]
    out_pdbqt = out_dir / f"{drug}_{target}_dock.pdbqt"
    cmd = [
        str(VINA_BIN), "--receptor", str(prep_r), "--ligand", str(prep_l),
        "--center_x", str(pocket["center"][0]), "--center_y", str(pocket["center"][1]),
        "--center_z", str(pocket["center"][2]),
        "--size_x", str(pocket["size"][0]), "--size_y", str(pocket["size"][1]),
        "--size_z", str(pocket["size"][2]),
        "--out", str(out_pdbqt), "--seed", "42", "--exhaustiveness", "8",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        row["note"] = res.stderr.strip()[:200]
        return row

    for line in res.stdout.splitlines():
        if line.strip().startswith("1") and "kcal/mol" in line:
            parts = line.split()
            row["binding_kcal_mol"] = float(parts[1])
            row["status"] = "DOCKED"
            break
    return row


def main():
    prio_path = RESULTS / "drug_priority.csv"
    if not prio_path.exists():
        raise FileNotFoundError("缺少 results/drug_priority.csv，请先运行 S4 排序。")
    prio = pd.read_csv(prio_path)

    # SMILES 回查
    smiles_map = {}
    drug_db_path = DATA / "drug_targets.csv"
    if drug_db_path.exists():
        drug_db = pd.read_csv(drug_db_path)
        smiles_map = dict(zip(drug_db["drug"], drug_db.get("smiles", "")))

    out_dir = RESULTS / "docking"
    out_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    for _, r in prio.iterrows():
        rows.append(dock_one(r["target_symbol"], r["drug"],
                             smiles_map.get(r["drug"], ""), out_dir))

    summary = pd.DataFrame(rows)
    summary = prio[["drug", "target_symbol", "priority_score", "tier"]].merge(
        summary, on=["drug", "target_symbol"], how="left"
    )
    summary = summary.sort_values(["status", "binding_kcal_mol"], na_position="last")
    summary.to_csv(RESULTS / "docking_summary.csv", index=False)
    print(summary[["drug", "target_symbol", "binding_kcal_mol", "status", "note"]].to_string(index=False))


if __name__ == "__main__":
    main()
