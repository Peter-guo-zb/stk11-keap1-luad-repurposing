"""
课题 A：B-6 FAERS 不良事件计数（openFDA drug/event）
输入：data/drug_targets.csv 中的药物通用名映射（DRUGS）
输出：results/faers_event_safety.csv
  faers_total / serious_count / death_count / serious_rate

检索口径：search 用空格分隔 AND，字段值不加引号（带引号或 +AND+ 会 404）；
计数取响应 meta.results.total。FAERS 为自发报告库，报告量受上市时长/适应症/暴露量影响，
仅作安全性背景证据，不作毒性强弱排名。
"""
from pathlib import Path
import urllib.request, urllib.parse, ssl, json, time
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
RESULTS = BASE / "results"

# 显示名 -> openFDA 检索通用名
DRUGS = [
    ("metformin", "metformin"),
    ("canagliflozin", "canagliflozin"),
    ("brusatol", "brusatol"),
    ("simvastatin", "simvastatin"),
    ("atorvastatin", "atorvastatin"),
    ("celecoxib", "celecoxib"),
    ("hydroxychloroquine", "hydroxychloroquine"),
    ("telaglenastat (CB-839)", "telaglenastat"),
    ("sapanisertib (MLN0128)", "sapanisertib"),
    ("dicoumarol", "dicoumarol"),
]


def _count(op, q):
    url = "https://api.fda.gov/drug/event.json?search=" + urllib.parse.quote(q) + "&limit=1"
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with op.open(req, timeout=25) as r:
        return json.loads(r.read())["meta"]["results"]["total"]


def main():
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    op = urllib.request.build_opener(
        urllib.request.ProxyHandler({}), urllib.request.HTTPSHandler(context=ctx))

    rows = []
    for label, q in DRUGS:
        try:
            total = _count(op, f"patient.drug.openfda.generic_name:{q}")
            serious = _count(op, f"patient.drug.openfda.generic_name:{q} AND serious:1")
            death = _count(op, f"patient.drug.openfda.generic_name:{q} AND seriousnessdeath:1")
            rate = round(serious / total, 3) if total else None
        except Exception:
            total = serious = death = rate = None
        rows.append({"drug": label, "fda_generic": q, "faers_total": total,
                     "serious_count": serious, "death_count": death, "serious_rate": rate})
        print(f"{label:28s} total={total} serious={serious} death={death}")
        time.sleep(0.5)

    pd.DataFrame(rows).to_csv(RESULTS / "faers_event_safety.csv", index=False)
    print("已写 results/faers_event_safety.csv")


if __name__ == "__main__":
    main()
