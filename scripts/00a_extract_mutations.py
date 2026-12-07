# -*- coding: utf-8 -*-
"""
S1-a 突变状态增量提取（小批次可多次补跑）

与 00_build_cohort.py 解耦：只负责把 GDC MAF 解析成患者级突变指示表，
增量落盘到 raw/mutation_rows.csv；已成功的 file_id 自动跳过。

用法：
  python 00a_extract_mutations.py --limit 40      # 本次最多处理 40 个（前台小批量）
  python 00a_extract_mutations.py --limit 618   # 一次跑完
  网络中断后重跑同一命令即可续传；失败 file_id 写入 raw/mutation_failed.csv。
"""

from pathlib import Path
import gzip
import json
import sys
import time
import urllib.request
from collections import defaultdict

import pandas as pd

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RAW = DATA / "raw"
RAW.mkdir(parents=True, exist_ok=True)

GDC_DATA = "https://api.gdc.cancer.gov/data/"
KEY_GENES = ["STK11", "KEAP1", "NFE2L2", "KRAS", "TP53"]
FUNCTIONAL_CLASS = {
    "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
    "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site",
    "Nonstop_Mutation",
}
_OPENER = urllib.request.build_opener(urllib.request.ProxyHandler({}))


def parse_maf(buf: bytes) -> dict:
    txt = gzip.decompress(buf).decode("utf-8", "ignore")
    lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 2:
        return {}
    header = lines[0].split("\t")
    idx = {n: i for i, n in enumerate(header)}
    g_i, vc_i, tb_i = idx["Hugo_Symbol"], idx["Variant_Classification"], idx["Tumor_Sample_Barcode"]
    out = defaultdict(set)
    for ln in lines[1:]:
        c = ln.split("\t")
        if len(c) <= max(g_i, vc_i, tb_i):
            continue
        if c[g_i] in KEY_GENES and c[vc_i] in FUNCTIONAL_CLASS:
            out[c[tb_i]].add(c[g_i])
    return {tb: {g: 1 for g in gs} for tb, gs in out.items()}


def main():
    limit = None
    if "--limit" in sys.argv:
        limit = int(sys.argv[sys.argv.index("--limit") + 1])

    flist = pd.read_csv(RAW / "gdc_luad_maf_filelist.csv")
    rows_path, fail_path = RAW / "mutation_rows.csv", RAW / "mutation_failed.csv"

    done_ids, mut_rows = set(), []
    if rows_path.exists():
        old = pd.read_csv(rows_path)
        mut_rows = old.to_dict("records")
        if "file_id" in old.columns:
            done_ids = set(old["file_id"].astype(str).unique())
        print(f"续传：已解析 {len(done_ids)} 个 MAF，明细 {len(mut_rows)} 行")

    failed, processed = [], 0
    for _, row in flist.iterrows():
        fid, fname = row["file_id"], row["file_name"]
        if fid in done_ids:
            continue
        if limit is not None and processed >= limit:
            break
        buf, last_err = None, None
        for attempt in range(2):
            try:
                with _OPENER.open(GDC_DATA + fid, timeout=15) as r:
                    buf = r.read()
                break
            except Exception as e:  # noqa: BLE001
                last_err = e
                time.sleep(0.5)
        if buf is None:
            failed.append({"file_id": fid, "file_name": fname, "error": str(last_err)[:120]})
            continue
        try:
            parsed = parse_maf(buf)
        except Exception as e:  # noqa: BLE001
            failed.append({"file_id": fid, "file_name": fname, "error": f"parse: {e}"[:120]})
            continue
        for tb, genes in parsed.items():
            rec = {"file_id": fid, "sample_barcode": tb, "patient": tb[:12]}
            for g in KEY_GENES:
                rec[g] = genes.get(g, 0)
            mut_rows.append(rec)
        processed += 1
        if processed % 20 == 0:
            print(f"进度 {processed}/{limit or len(flist)}；明细 {len(mut_rows)}；失败 {len(failed)}", flush=True)

    pd.DataFrame(mut_rows).to_csv(rows_path, index=False)
    pd.DataFrame(failed).to_csv(fail_path, index=False)

    # 汇总患者级突变表
    if mut_rows:
        mut = pd.DataFrame(mut_rows)
        agg = {g: "max" for g in KEY_GENES}
        mut_p = mut.groupby("patient", as_index=False).agg(agg)
        mut_p.to_csv(RAW / "mutation_status_by_patient.csv", index=False)
        print(f"完成：覆盖患者 {len(mut_p)}；本轮失败 {len(failed)}")
    else:
        print("本轮无成功记录。")


if __name__ == "__main__":
    main()
