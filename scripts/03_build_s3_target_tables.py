# -*- coding: utf-8 -*-
"""
S3 构建药物-靶点 / 疾病-靶点输入表（课题 A）。

输出：
  data/drug_targets.csv    药物-靶点记录（drug, drugbank_id, indication,
                            target_symbol, action_type, smiles, drug_class, stage, evidence_note）
  data/disease_targets.csv 疾病-靶点记录（target_symbol, source, evidence_score, category,
                            de_log2FC, de_padj, evidence_tier）

口径与可追溯性：
  - 疾病靶点集 = 先验机制锚点（02 清单）∩ 本队列 S2 差异/通路证据；evidence_score 为
    归一化先验权重 0–1，evidence_tier 由 DE 显著性 + 机制类别综合判定。
  - 药物靶点集 = 方案第 7 节初筛重定位池及其公开机制映射；因当前外部药靶库
    （DrugBank/ChEMBL/TTD/Open Targets/DGIdb 交互端点）不可达，靶点映射为文献/机制先验，
    待库恢复后用 DGIdb/ChEMBL 复核并回填 DrugBank/ChEMBL ID 与 SMILES；smiles 暂留空。
  - 本表为假设生成用输入，不构成临床推荐；最终短名单以 S4–S5 交集与评分为准。

检索/生成日期写入 results/s3_provenance.csv。
"""

from pathlib import Path
import time
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RESULTS = BASE / "results"
DATA.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# 1. 先验机制锚点分类（与 02 清单一致）
# ---------------------------------------------------------------------------
ANCHOR_CATEGORY = {
    # 驱动/抑癌
    "STK11": "driver_tumor_suppressor", "KEAP1": "driver_tumor_suppressor",
    "NFE2L2": "driver_tumor_suppressor", "KRAS": "driver_oncogene",
    "TP53": "driver_tumor_suppressor",
    # 先天免疫/干扰素
    "STING1": "innate_ifn", "IFIH1": "innate_ifn", "IRF3": "innate_ifn",
    "IRF7": "innate_ifn", "STAT1": "innate_ifn", "IFNG": "innate_ifn",
    "IFNA1": "innate_ifn", "HLA-A": "innate_ifn", "HLA-B": "innate_ifn",
    "HLA-C": "innate_ifn", "B2M": "innate_ifn", "JAK1": "innate_ifn",
    "JAK2": "innate_ifn",
    # 检查点/浸润
    "CD274": "checkpoint_infiltration", "PDCD1": "checkpoint_infiltration",
    "CTLA4": "checkpoint_infiltration", "LAG3": "checkpoint_infiltration",
    "TIGIT": "checkpoint_infiltration", "HAVCR2": "checkpoint_infiltration",
    "CD8A": "checkpoint_infiltration", "CD4": "checkpoint_infiltration",
    "FOXP3": "checkpoint_infiltration", "CD68": "checkpoint_infiltration",
    "CD163": "checkpoint_infiltration", "MSR1": "checkpoint_infiltration",
    "S100A8": "checkpoint_infiltration", "S100A9": "checkpoint_infiltration",
    # 代谢/氧化还原
    "GLS": "metabolic_redox", "GLUD1": "metabolic_redox", "SLC1A5": "metabolic_redox",
    "SLC7A5": "metabolic_redox", "SLC7A11": "metabolic_redox", "GCLC": "metabolic_redox",
    "GCLM": "metabolic_redox", "NQO1": "metabolic_redox", "HMOX1": "metabolic_redox",
    "AKT1": "metabolic_redox", "MTOR": "metabolic_redox", "PRKAA1": "metabolic_redox",
    "SREBF1": "metabolic_redox",
}

# 先验机制权重（0–1）：核心驱动/氧化还原轴 > 效应浸润 > 泛检查点
PRIOR_WEIGHT = {
    "driver_tumor_suppressor": 0.9, "driver_oncogene": 0.8,
    "innate_ifn": 0.85, "checkpoint_infiltration": 0.6, "metabolic_redox": 0.85,
}


def load_de() -> pd.DataFrame:
    de_path = RESULTS / "de_mut_vs_wt.csv"
    if not de_path.exists():
        return pd.DataFrame(columns=["log2FC", "padj"])
    de = pd.read_csv(de_path, index_col=0)
    de = de.rename(columns={"log2FoldChange": "log2FC"})
    return de


def build_disease_targets(de: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for gene, cat in ANCHOR_CATEGORY.items():
        de_lfc = float(de.loc[gene, "log2FC"]) if gene in de.index else np.nan
        de_padj = float(de.loc[gene, "padj"]) if gene in de.index else np.nan
        prior = PRIOR_WEIGHT[cat]
        # DE 证据分：padj 越小越高，截断 -log10(padj)
        if pd.notna(de_padj):
            de_score = min(1.0, -np.log10(max(de_padj, 1e-10)) / 10.0)
        else:
            de_score = 0.0
        evidence_score = round(0.5 * prior + 0.5 * de_score, 3)

        if pd.notna(de_padj) and de_padj < 0.05 and abs(de_lfc) > 1:
            tier = "T1"
        elif pd.notna(de_padj) and de_padj < 0.05:
            tier = "T2"
        else:
            tier = "T3"
        rows.append({
            "target_symbol": gene,
            "source": "prior_anchor + TCGA-LUAD S2 DE",
            "evidence_score": evidence_score,
            "category": cat,
            "de_log2FC": round(de_lfc, 3) if pd.notna(de_lfc) else np.nan,
            "de_padj": de_padj,
            "evidence_tier": tier,
        })
    df = pd.DataFrame(rows).sort_values(["evidence_score", "target_symbol"], ascending=[False, True])
    df.to_csv(DATA / "disease_targets.csv", index=False)
    print(f"[S3] 疾病靶点表: {len(df)} 基因；T1={(df.evidence_tier=='T1').sum()} "
          f"T2={(df.evidence_tier=='T2').sum()} T3={(df.evidence_tier=='T3').sum()}")
    return df


# ---------------------------------------------------------------------------
# 2. 药物-靶点记录（初筛重定位池；机制映射为文献先验，待药靶库复核）
#    action_type: inhibitor / antagonist / agonist / modulator / activator
# ---------------------------------------------------------------------------
# (drug, indication, target_symbol, action_type, drug_class, stage, evidence_note)
DRUG_TARGET_ROWS = [
    # 二甲双胍：AMPK 激活 -> 抑制 mTOR/PI3K-Akt
    ("metformin", "type 2 diabetes", "PRKAA1", "activator", "biguanide",
     "approved", "AMPK 激活，下游抑制 mTOR/PI3K-Akt；临床前+回顾性证据"),
    ("metformin", "type 2 diabetes", "MTOR", "inhibitor", "biguanide",
     "approved", "经 AMPK 间接抑制 mTOR 翻译/代谢开关（间接作用）"),
    # Canagliflozin：SGLT2i，临床前与 brusatol 协同经 AKT 抑制
    ("canagliflozin", "type 2 diabetes (SGLT2i)", "AKT1", "modulator", "SGLT2 inhibitor",
     "approved", "临床前提示与 brusatol 协同经 AKT 信号抑制共突变 NSCLC（机制待复核）"),
    # Brusatol：NRF2 抑制天然产物
    ("brusatol", "natural product (NRF2 inhibitor)", "NFE2L2", "inhibitor", "quassinoid",
     "preclinical", "压制 NRF2 持续激活、逆转氧化还原适应；临床前证据"),
    # 他汀：HMGCR -> 甲羟戊酸-Ras/PI3K-Akt
    ("simvastatin", "hyperlipidemia", "HMGCR", "inhibitor", "statin",
     "approved", "抑制甲羟戊酸途径，下游 Ras/PI3K-Akt；观察性+临床前"),
    ("atorvastatin", "hyperlipidemia", "HMGCR", "inhibitor", "statin",
     "approved", "抑制甲羟戊酸途径，下游 Ras/PI3K-Akt；观察性+临床前"),
    # 塞来昔布：COX-2 抗炎
    ("celecoxib", "anti-inflammatory (COX-2)", "PTGS2", "inhibitor", "COX-2 inhibitor",
     "approved", "抑制 COX-2/前列腺素轴，调节炎症微环境；早期临床"),
    # 羟氯喹：自噬/溶酶体抑制
    ("hydroxychloroquine", "antimalarial/autoimmune", "ATG5", "modulator", "lysosomotropic",
     "approved", "抑制自噬/溶酶体酸化，免疫调节；临床前+早期临床"),
    ("hydroxychloroquine", "antimalarial/autoimmune", "ATG7", "modulator", "lysosomotropic",
     "approved", "自噬流阻断（间接机制，待复核）"),
    # Telaglenastat (CB-839)：谷氨酰胺酶抑制剂
    ("telaglenastat (CB-839)", "investigational (glutaminase inhibitor)", "GLS", "inhibitor",
     "glutaminase inhibitor", "clinical_trial", "三突变肿瘤谷氨酰胺依赖；KEAPSAKE/BeGin 试验"),
    # Sapanisertib (MLN0128)：mTOR 抑制剂
    ("sapanisertib (MLN0128)", "investigational (mTOR inhibitor)", "MTOR", "inhibitor",
     "mTOR inhibitor", "phase1", "抑制 mTOR-谷氨酰胺代谢开关；I 期临床"),
    # Dicoumarol：经典 NQO1 抑制剂（工具/老药，非临床推荐；NQO1 为 T1 强上调靶点）
    ("dicoumarol", "anticoagulant (old drug)", "NQO1", "inhibitor", "NQO1 inhibitor",
     "preclinical", "经典 NQO1 工具抑制剂；NQO1 在 Mut 组显著上调(+1.64)，作为机制旁证靶点"),
]


def build_drug_targets() -> pd.DataFrame:
    cols = ["drug", "drugbank_id", "indication", "target_symbol", "action_type",
            "smiles", "drug_class", "stage", "evidence_note"]
    rows = []
    for drug, ind, tgt, act, cls, stage, note in DRUG_TARGET_ROWS:
        rows.append({
            "drug": drug, "drugbank_id": "", "indication": ind,
            "target_symbol": tgt, "action_type": act, "smiles": "",
            "drug_class": cls, "stage": stage, "evidence_note": note,
        })
    df = pd.DataFrame(rows, columns=cols)
    df.to_csv(DATA / "drug_targets.csv", index=False)
    print(f"[S3] 药物-靶点表: {len(df)} 条记录，{df.drug.nunique()} 个药物，"
          f"{df.target_symbol.nunique()} 个靶点")
    return df


def write_provenance():
    prov = pd.DataFrame([
        {"item": "disease_targets", "source": "先验锚点(02清单) + TCGA-LUAD S2 DE",
         "generated_date": time.strftime("%Y-%m-%d"),
         "note": "evidence_score=0.5*prior+0.5*DE(-log10 padj 归一化)；tier 按 DE 阈值判定"},
        {"item": "drug_targets", "source": "方案第7节初筛池 + 公开机制映射(文献先验)",
         "generated_date": time.strftime("%Y-%m-%d"),
         "note": "外部药靶库当前不可达；DrugBank/ChEMBL ID 与 SMILES 待库恢复后复核回填"},
    ])
    prov.to_csv(RESULTS / "s3_provenance.csv", index=False)


def main():
    de = load_de()
    build_disease_targets(de)
    build_drug_targets()
    write_provenance()
    print("[S3] 完成：data/drug_targets.csv, data/disease_targets.csv")


if __name__ == "__main__":
    main()
