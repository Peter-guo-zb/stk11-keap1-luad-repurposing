"""
课题 A：B-4 适应症证据分级补全
1) openFDA drug/label -> indications_and_usage（上市药适应症文本），更新 fda_label_safety.csv
2) ClinicalTrials.gov v2 -> 各药试验条数/最高分期/NCT/适应症，落 clinical_trials_evidence.csv
3) 综合分级：
   approved       = openFDA label 有适应症文本
   clinical_trial = label 无适应症，但 CT.gov 检索到在研/历史试验
   preclinical    = 两者均无，仅临床前证据
口径备注：CT.gov 计数为检索返回条数（pageSize=20 截断），非全部试验数；max_phase 聚合检索到的全部分期。
输入：data/drug_targets.csv 的药物通用名映射 DRUGS
输出：results/fda_label_safety.csv（补 indication 列）；results/clinical_trials_evidence.csv
"""
from pathlib import Path
import urllib.request, urllib.parse, ssl, json, time
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
RESULTS = BASE / "results"

DRUGS = [
    ("metformin", "metformin"), ("canagliflozin", "canagliflozin"), ("brusatol", "brusatol"),
    ("simvastatin", "simvastatin"), ("atorvastatin", "atorvastatin"), ("celecoxib", "celecoxib"),
    ("hydroxychloroquine", "hydroxychloroquine"), ("telaglenastat (CB-839)", "telaglenastat"),
    ("sapanisertib (MLN0128)", "sapanisertib"), ("dicoumarol", "dicoumarol"),
]


def _get_json(op, url):
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with op.open(req, timeout=25) as r:
        return json.loads(r.read())


def main():
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    op = urllib.request.build_opener(
        urllib.request.ProxyHandler({}), urllib.request.HTTPSHandler(context=ctx))

    # 1) openFDA 适应症
    label_path = RESULTS / "fda_label_safety.csv"
    label = pd.read_csv(label_path)
    ind_map = {}
    for label_name, q in DRUGS:
        try:
            j = _get_json(op, f"https://api.fda.gov/drug/label.json?search=openfda.generic_name:{urllib.parse.quote(q)}&limit=1")
            res = j.get("results", [])
            ind_map[label_name] = res[0].get("indications_and_usage", [""])[0] if res else ""
        except Exception:
            ind_map[label_name] = ""
        time.sleep(0.4)
    label["indication"] = label["drug"].map(ind_map)
    label.to_csv(label_path, index=False)

    # 2) CT.gov 试验证据
    rows = []
    for label_name, q in DRUGS:
        nct_ids, phases, conds = [], set(), set()
        try:
            j = _get_json(op, "https://clinicaltrials.gov/api/v2/studies?query.term="
                            + urllib.parse.quote(q) + "&pageSize=20")
            for s in j.get("studies", []):
                proto = s["protocolSection"]
                nct_ids.append(proto.get("identificationModule", {}).get("nctId"))
                ph = proto.get("designModule", {}).get("phases") or []
                phases.update(ph)
                for c in proto.get("conditionsModule", {}).get("conditions", []):
                    conds.add(c)
            n = len(j.get("studies", []))
        except Exception:
            n = 0
        rows.append({"drug": label_name, "ct_count": n, "max_phase": ";".join(sorted(phases)),
                     "nct_ids": ";".join(nct_ids), "conditions": ";".join(sorted(conds))[:300]})
        time.sleep(0.4)

    ct = pd.DataFrame(rows)

    def grade(row):
        if isinstance(ind_map.get(row["drug"]), str) and ind_map[row["drug"]].strip():
            return "approved"
        if row["ct_count"] and row["ct_count"] > 0:
            return "clinical_trial"
        return "preclinical"

    ct["indication_grade"] = ct.apply(grade, axis=1)
    ct.to_csv(RESULTS / "clinical_trials_evidence.csv", index=False)
    print(ct[["drug", "ct_count", "max_phase", "indication_grade"]].to_string(index=False))


if __name__ == "__main__":
    main()
