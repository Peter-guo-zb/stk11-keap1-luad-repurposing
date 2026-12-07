"""
课题 A：B-6 定量 ADMET 预测 + 安全汇总 + 回填 ADMET 复核表
输入：
  data/drug_targets.csv            # drug, smiles（去重后逐药预测）
  results/faers_event_safety.csv   # FAERS 总/严重/死亡计数（由 04c 拉取，可选）
输出：
  results/admetai_predictions.csv  # 10 药 27 项 ADMET 模型终点
  results/admet_safety_summary.csv # 安全汇总：risk_core / safety_score / 风险标签 / FAERS 状态
  results/admet_priority.csv       # 主排序候选并入模型分与风险备注（保留原有物化列）

数据源：ADMET-AI 公开 REST 服务（Chemprop-RDKit，TDC 41 终点）。
口径（透明、可调，写入方法学）：
  risk_core   = mean(hERG, DILI, AMES, Carcinogens_Lagunin)  核心安全终点阳性概率均值
  safety_score = 1 - risk_core  (0-1，越高越安全；模型概率代理，非实测毒性)
  risk_flags  : 任一终点概率 >0.5 记入对应风险标签
注意：分类终点为阳性概率（非标签），无适用域校正；DILI 等模型在小分子上概率整体偏高，
      需结合临床/文献证据，不能直接作为毒性定论。
"""
from pathlib import Path
import urllib.request, ssl, json, numpy as np, pandas as pd

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RESULTS = BASE / "results"
ADMETAI_URL = "https://admet-ai.serve.scilifelab.se/predict"

TOX = ["hERG", "DILI", "AMES", "Carcinogens_Lagunin", "Pgp_Broccatelli",
       "Skin_Reaction", "ClinTox", "LD50_Zhu"]
ADME = ["HIA_Hou", "Caco2_Wang", "BBB_Martins", "Bioavailability_Ma", "PAMPA_NCATS",
        "CYP1A2_Veith", "CYP2C19_Veith", "CYP2C9_Veith", "CYP2D6_Veith", "CYP3A4_Veith",
        "Half_Life_Obach", "VDss_Lombardo", "PPBR_AZ", "Solubility_AqSolDB"]
PHYS = ["QED", "Lipinski", "PAINS_alert", "BRENK_alert", "NIH_alert"]
PICK = TOX + ADME + PHYS

FLAG_LABEL = {
    "hERG": "hERG_cardiotoxic", "DILI": "DILI_hepatotoxic",
    "AMES": "AMES_mutagen", "Carcinogens_Lagunin": "carcinogen",
    "Pgp_Broccatelli": "Pgp_substrate",
}
THRESH = 0.5


def predict_admetai(smiles_list):
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    op = urllib.request.build_opener(
        urllib.request.ProxyHandler({}), urllib.request.HTTPSHandler(context=ctx))
    payload = json.dumps({"smiles": smiles_list}).encode()
    req = urllib.request.Request(ADMETAI_URL, data=payload,
                                 headers={"Content-Type": "application/json",
                                          "Accept": "application/json"})
    with op.open(req, timeout=60) as r:
        resp = json.loads(r.read())
    return resp["predictions"]


def risk_flags(row):
    out = []
    for col, lab in FLAG_LABEL.items():
        v = row.get(col)
        if pd.notna(v) and v > THRESH:
            out.append(lab)
    return ";".join(out)


def main():
    dg = pd.read_csv(DATA / "drug_targets.csv")
    uniq = dg[["drug", "smiles"]].drop_duplicates("drug").reset_index(drop=True)
    preds = predict_admetai(uniq["smiles"].tolist())
    assert len(preds) == len(uniq), f"返回 {len(preds)} != 输入 {len(uniq)}"

    rows = []
    for i, p in enumerate(preds):
        row = {"drug": uniq.loc[i, "drug"], "smiles": p.get("smiles")}
        for k in PICK:
            row[k] = p.get(k)
        rows.append(row)
    ai = pd.DataFrame(rows)
    ai["risk_core"] = ai[["hERG", "DILI", "AMES", "Carcinogens_Lagunin"]].mean(axis=1).round(3)
    ai["safety_score"] = (1 - ai["risk_core"]).round(3)
    ai["risk_flags"] = ai.apply(risk_flags, axis=1)
    ai.to_csv(RESULTS / "admetai_predictions.csv", index=False)

    # FAERS 合并（可选）
    fa_path = RESULTS / "faers_event_safety.csv"
    fa_map = {}
    if fa_path.exists():
        fa = pd.read_csv(fa_path).set_index("drug")
        fa_map = fa.to_dict("index")
    ai["faers_total"] = ai["drug"].map(lambda x: fa_map.get(x, {}).get("faers_total", np.nan))
    ai["serious_ae_count"] = ai["drug"].map(lambda x: fa_map.get(x, {}).get("serious_count", np.nan))
    ai["death_count"] = ai["drug"].map(lambda x: fa_map.get(x, {}).get("death_count", np.nan))
    ai["faers_status"] = np.where(ai["faers_total"].notna(),
                                  "FAERS 有公开报告", "无 FAERS 公开报告(在研/天然产物)")

    summary_cols = ["drug", "hERG", "DILI", "AMES", "Carcinogens_Lagunin", "Pgp_Broccatelli",
                    "BBB_Martins", "Bioavailability_Ma", "QED", "risk_core", "safety_score",
                    "risk_flags", "faers_total", "serious_ae_count", "death_count", "faers_status"]
    ai[summary_cols].sort_values("safety_score", ascending=False).reset_index(drop=True) \
        .to_csv(RESULTS / "admet_safety_summary.csv", index=False)

    # 回填主排序 ADMET 表
    ap_path = RESULTS / "admet_priority.csv"
    if ap_path.exists():
        ap = pd.read_csv(ap_path)
        ai_map = ai.set_index("drug")
        for c in ["hERG", "DILI", "AMES", "Pgp_Broccatelli", "BBB_Martins",
                  "Bioavailability_Ma", "QED", "risk_core", "safety_score", "risk_flags"]:
            ap[c] = ap["drug"].map(lambda x: ai_map.loc[x, c] if x in ai_map.index else np.nan)
        ap["serious_ae_count"] = ap["drug"].map(lambda x: fa_map.get(x, {}).get("serious_count", np.nan))
        ap["death_count"] = ap["drug"].map(lambda x: fa_map.get(x, {}).get("death_count", np.nan))

        def note(row):
            if pd.notna(row["serious_ae_count"]):
                return f"FAERS 严重事件 {int(row['serious_ae_count'])}；模型安全分 {row['safety_score']}"
            rf = row["risk_flags"] if isinstance(row["risk_flags"], str) and row["risk_flags"] else "无高风险终点(>0.5)"
            return f"无 FAERS 公开报告；ADMET-AI 模型安全分 {row['safety_score']}；风险: {rf}"
        ap["safety_note"] = ap.apply(note, axis=1)
        ap.to_csv(ap_path, index=False)

    print(f"ADMET-AI 预测完成：{len(ai)} 药；产物 admetai_predictions.csv / admet_safety_summary.csv")


if __name__ == "__main__":
    main()
