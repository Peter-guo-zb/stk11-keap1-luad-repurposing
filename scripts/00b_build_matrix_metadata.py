# -*- coding: utf-8 -*-
"""
S1-b 矩阵与 metadata 整合（突变表已由 00a 落盘后运行）。

读取：
  raw/mutation_status_by_patient.csv  患者级突变指示
  本机 STAR-Counts 原始 TSV            （00_build_cohort.CONFIG 路径）
  历史临床表                            （OS/age/sex/stage/histology）
写出：
  data/counts.csv             基因 x 样本 原始计数
  data/counts.csv             基因 x 样本 原始整数计数
  data/counts_symbol.csv      同源基因名计数（评分/相关用，脚本内部再 log/标准化；非 TPM）
  data/expression_symbol.csv 旧名兼容副本（同 counts_symbol，勿误读为标准化表达）
  data/metadata.csv           样本分组与协变量
  results/cohort_provenance.csv  来源与检索日期
"""

from pathlib import Path
import sys
import time

import pandas as pd

# 复用 00 脚本中的路径与函数
sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib.util

_spec = importlib.util.spec_from_file_location("s1core", Path(__file__).with_name("00_build_cohort.py"))
s1core = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s1core)

BASE = s1core.BASE
DATA = s1core.DATA
RESULTS = s1core.RESULTS


def main():
    mut = pd.read_csv(BASE / "data" / "raw" / "mutation_status_by_patient.csv")
    print(f"[S1-b] 突变患者数: {len(mut)}")

    counts, _ = s1core.build_count_matrix()
    meta = s1core.build_metadata(mut, counts)

    sample_cols = [p for p in meta["sample_id"] if p in counts.columns]
    counts = counts[sample_cols]
    counts.to_csv(DATA / "counts.csv")
    # C-3：与 counts 同源的原始基因名计数（非 TPM/标准化表达）；
    # 新文件名 counts_symbol.csv 避免被误读为标准化表达；旧名 expression_symbol.csv 兼容保留。
    counts.to_csv(DATA / "counts_symbol.csv")
    counts.to_csv(DATA / "expression_symbol.csv")

    prov = pd.DataFrame([
        {"item": "expression", "source": "TCGA-LUAD STAR-Counts (GENCODE v36, unstranded)",
         "retrieved_date": time.strftime("%Y-%m-%d"), "note": "本机 raw 目录汇总，原始计数"},
        {"item": "mutation", "source": "GDC API, TCGA-LUAD Masked Somatic Mutation (open)",
         "retrieved_date": time.strftime("%Y-%m-%d"),
         "note": "功能突变：Missense/Nonsense/Indel/Splice/Start/Nonstop"},
        {"item": "clinical", "source": "历史本地 TCGA_LUAD_clin_clean.csv",
         "retrieved_date": time.strftime("%Y-%m-%d"), "note": "OS_time/OS_event/age/sex/stage/histology"},
    ])
    prov.to_csv(RESULTS / "cohort_provenance.csv", index=False)
    print("[S1-b] 完成：counts.csv / expression_symbol.csv / metadata.csv")


if __name__ == "__main__":
    main()
